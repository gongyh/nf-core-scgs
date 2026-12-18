#!/usr/bin/env python3
import argparse
import glob
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urljoin
from uuid import uuid4

from jsonschema import Draft202012Validator
from referencing import Registry, Resource

import scgs_provenance as provenance

ROOT = Path(__file__).resolve().parents[1]
INPUT_PATHS = {
    "fasta": "file",
    "assemblies": "file",
    "eukcc_db": "directory",
    "gtdb": "directory",
    "metabuli_db": "directory",
}


class ContractError(Exception):
    def __init__(self, code, message, field=None):
        super().__init__(message)
        self.detail = {"code": code, "message": message}
        if field:
            self.detail["field"] = field


def read_json(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def write_status(path, result):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def pointer(parts):
    return "".join("/" + str(part).replace("~", "~0").replace("/", "~1") for part in parts)


def validate_schema(value, schema, registry=None):
    validator = Draft202012Validator(schema, registry=registry) if registry else Draft202012Validator(schema)
    error = next(validator.iter_errors(value), None)
    if error is None:
        return
    parts = list(error.absolute_path)
    if error.validator == "required" and isinstance(error.instance, dict):
        parts.append(next(key for key in error.validator_value if key not in error.instance))
    raise ContractError(error.schema.get("x-error-code", "INVALID_REQUEST"), error.message, pointer(parts))


def local_path(value, directory, field):
    if not value.strip() or "://" in value or "\0" in value:
        raise ContractError("INVALID_PATH", "Expected a local filesystem path", field)
    return Path(os.path.abspath(directory / value))


def validate_reads(pattern, single_end):
    field = "/params/reads"

    def matches(expression):
        return {path for path in glob.glob(expression) if Path(path).is_file() and os.access(path, os.R_OK)}

    if single_end:
        if any(character in pattern for character in "{}") or not matches(pattern):
            raise ContractError("READS_NOT_FOUND", "Expected a single-end glob matching readable files", field)
        return

    pair = re.fullmatch(r"([^{}]*\*[^{}]*)\{([^,{}]+),([^,{}]+)\}([^*?\[\]{}]*)", pattern)
    if not pair or any(re.search(r"[*?\[\]/]", token) for token in pair.groups()[1:3]):
        raise ContractError("INVALID_READS_PATTERN", "Expected a paired glob such as '*_R{1,2}.fastq.gz'", field)
    prefix, first, second, suffix = pair.groups()
    alternatives = (first, second)
    stems = [
        {path[: -(len(token) + len(suffix))] for path in matches(prefix + token + suffix)}
        for token in alternatives
    ]
    if not any(stems):
        raise ContractError("READS_NOT_FOUND", "The paired glob matched no readable files", field)
    if alternatives[0] == alternatives[1] or stems[0] != stems[1]:
        raise ContractError("READS_NOT_PAIRED", "The paired glob has missing or identical mates", field)


def validate_request(path, contract):
    try:
        request = read_json(path)
    except (OSError, ValueError) as error:
        raise ContractError("REQUEST_UNREADABLE", str(error)) from error
    return validate_request_data(request, path.parent, contract)


def validate_request_data(request, input_dir, contract):
    schema = read_json(ROOT / contract["request_schema"])
    parameter_schema = read_json(ROOT / contract["parameter_schema"])
    registry = Registry().with_resource(
        urljoin(schema["$id"], "nextflow_schema.json"), Resource.from_contents(parameter_schema)
    )
    validate_schema(request, schema, registry)

    params = request["params"].copy()
    if "checkm2_db" in params:
        field = "/params/checkm2_db"
        database = local_path(params["checkm2_db"], input_dir, field)
        if database.is_dir():
            database = database / "uniref100.KO.1.dmnd"
        if not database.name.endswith(".dmnd") or not database.is_file() or not os.access(database, os.R_OK):
            raise ContractError(
                "INPUT_UNREADABLE", "Expected a readable .dmnd file or a directory containing uniref100.KO.1.dmnd", field
            )
        params["checkm2_db"] = str(database)

    for key, kind in INPUT_PATHS.items():
        if key not in params:
            continue
        field = f"/params/{key}"
        input_path = local_path(params[key], input_dir, field)
        correct_kind = input_path.is_file() if kind == "file" else input_path.is_dir()
        if not correct_kind or not os.access(input_path, os.R_OK):
            raise ContractError("INPUT_UNREADABLE", f"Expected a readable {kind}", field)
        params[key] = str(input_path)

    if "reads" in params:
        reads = str(local_path(params["reads"], input_dir, "/params/reads"))
        validate_reads(reads, params.get("single_end", False))
        params["reads"] = reads

    if (
        request["entrypoint"] == "scgs.bulk"
        and "assemblies" not in params
        and params.get("ass", True)
        and params.get("bulk_ass_mode") == "meta"
        and params.get("single_end")
    ):
        raise ContractError(
            "PAIRED_READS_REQUIRED", "Bulk meta assembly requires paired-end reads", "/params/single_end"
        )

    revision, dirty = checkout_revision()
    if "pipeline_revision" in request and (request["pipeline_revision"] != revision or dirty is not False):
        raise ContractError(
            "REVISION_MISMATCH", "Expected a clean checkout at the requested commit", "/pipeline_revision"
        )
    return request, params, revision, dirty


def checkout_revision():
    try:
        revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, stderr=subprocess.DEVNULL, text=True)
        status = subprocess.check_output(
            ["git", "status", "--porcelain", "--untracked-files=normal"], cwd=ROOT, stderr=subprocess.DEVNULL, text=True
        )
    except (OSError, subprocess.CalledProcessError):
        return None, None
    return revision.strip(), bool(status.strip())


def artifact_condition(rules, params):
    if any(key not in params for key in rules.get("when_present", [])):
        return False
    if any(key in params for key in rules.get("when_absent", [])):
        return False
    for key, expected in rules.get("when", {}).items():
        if isinstance(expected, bool):
            if params.get(key, True) != expected:
                return False
        elif expected not in params[key]:
            return False
    return True


def collect_artifacts(contract, entrypoint, params, output):
    index_path = output / contract["published_index"]
    try:
        rows = read_json(index_path)
    except (OSError, ValueError) as error:
        raise ContractError("OUTPUT_INDEX_UNREADABLE", str(error)) from error
    if not isinstance(rows, list) or any(not isinstance(row, dict) for row in rows):
        raise ContractError("INVALID_OUTPUT_INDEX", "Expected a JSON array of published records")

    artifacts = {}
    for name, rules in contract["entrypoints"][entrypoint]["artifacts"].items():
        if not artifact_condition(rules, params):
            artifacts[name] = {"state": "skipped", "reason": "condition_not_met", "files": []}
            continue
        files = []
        kind = contract["artifacts"][name]["kind"]
        for row in rows:
            if row.get("artifact_id") != name:
                continue
            indexed_path = row.get("files")
            if not isinstance(indexed_path, str) or not indexed_path:
                raise ContractError("INVALID_OUTPUT_INDEX", f"Expected a published path for {name}")
            path = (output / indexed_path).resolve()
            try:
                relative = path.relative_to(output)
            except ValueError as error:
                raise ContractError(
                    "INVALID_OUTPUT_INDEX", f"Published path for {name} is outside the output directory"
                ) from error
            correct_kind = path.is_dir() if kind == "directory" else path.is_file()
            if not correct_kind or not os.access(path, os.R_OK):
                raise ContractError("ARTIFACT_UNREADABLE", f"Published artifact {name} is unreadable: {relative}")
            file = {"path": (Path("results") / relative).as_posix(), "kind": kind}
            if "sample_id" in row:
                sample_id = row["sample_id"]
                if not isinstance(sample_id, str) or not sample_id:
                    raise ContractError("INVALID_OUTPUT_INDEX", f"Invalid sample ID for {name}")
                file["sample_id"] = sample_id
            if "source_path" in row:
                source_path = row["source_path"]
                if not isinstance(source_path, str) or not source_path:
                    raise ContractError("INVALID_OUTPUT_INDEX", f"Invalid source path for {name}")
                file["source_path"] = source_path
            if file not in files:
                files.append(file)
        files.sort(key=lambda file: (file.get("sample_id", ""), file["path"]))
        if files:
            artifacts[name] = {"state": "available", "files": files}
        elif rules["required"]:
            artifacts[name] = {"state": "missing", "reason": "required_output_missing", "files": []}
        else:
            artifacts[name] = {"state": "skipped", "reason": "no_output_published", "files": []}
    return artifacts


def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def run_pipeline(run_dir, request, params, revision, dirty, contract, *, run_id=None):
    run_dir = run_dir.resolve()
    output = run_dir / "results"
    nextflow_params = params.copy()
    if "databases" in nextflow_params:
        nextflow_params["db_type"] = ",".join(nextflow_params.pop("databases"))
    entrypoint = request["entrypoint"]
    nextflow_params.update(contract["entrypoints"][entrypoint]["nextflow_params"], outdir=str(output))
    profile = request.get("profile", "base")
    status_path = run_dir / "run.json"
    parameter_path = run_dir / "params.json"
    try:
        run_dir.mkdir(parents=True, exist_ok=False)
        parameter_path.write_text(json.dumps(nextflow_params, indent=2) + "\n", encoding="utf-8")
    except OSError as error:
        raise ContractError("RUN_DIRECTORY_UNAVAILABLE", str(error)) from error

    result = {
        "contract_version": contract["contract_version"],
        "run_id": run_id or str(uuid4()),
        "entrypoint": entrypoint,
        "pipeline_revision": revision,
        "pipeline_dirty": dirty,
        "profile": profile,
        "state": "running",
        "started_at": timestamp(),
        "artifacts": {},
    }
    result_schema = read_json(ROOT / contract["run_schema"])
    write_status(status_path, result)
    return_code = 1
    capture = {
        "entrypoint": entrypoint, "run_id": result["run_id"], "profile": profile,
        "started_at": result["started_at"], "parameters": nextflow_params,
        "project_dir": str(ROOT), "launch_dir": str(run_dir), "revision": revision,
        "pipeline_dirty": dirty,
    }
    try:
        snapshot = provenance.initial_record(capture)
        provenance.write_json(run_dir / "provenance-start.json", snapshot)
        command = ["nextflow", "-log", "nextflow.log", "run", str(ROOT)]
        command.extend(["-profile", profile, "-params-file", str(parameter_path)])
        with (run_dir / "console.log").open("w", encoding="utf-8") as log:
            result["exit_code"] = subprocess.run(command, cwd=run_dir, stdout=log, stderr=subprocess.STDOUT).returncode
        if result["exit_code"]:
            raise ContractError("NEXTFLOW_FAILED", f"Nextflow exited with code {result['exit_code']}. See console.log.")
        result["artifacts"] = collect_artifacts(contract, entrypoint, params, output)
        missing = [name for name, artifact in result["artifacts"].items() if artifact["state"] == "missing"]
        if missing:
            raise ContractError("REQUIRED_ARTIFACT_MISSING", ", ".join(missing))
        if request.get("structured_output"):
            manifest = export_structured(output, contract, run=result)
            result["structured_manifest"] = manifest.relative_to(run_dir).as_posix()
        result["state"] = "succeeded"
        return_code = 0
    except ContractError as error:
        result["state"] = "failed"
        result["error"] = error.detail
    except OSError as error:
        result["state"] = "failed"
        result["error"] = {"code": "EXECUTION_ERROR", "message": str(error)}
    except KeyboardInterrupt:
        result["state"] = "interrupted"
        result["error"] = {"code": "INTERRUPTED", "message": "Interrupted while running Nextflow"}
        return_code = 130
    result["finished_at"] = timestamp()
    try:
        path = output / provenance.PROVENANCE
        if not path.is_file():
            if (run_dir / "provenance-start.json").is_file():
                provenance.write_json(path, provenance.read_json(run_dir / "provenance-start.json"))
            else:
                provenance.initial_record(capture, output)
        shutil.copyfile(provenance.SCHEMA, path.with_name("provenance.schema.json"))
        final = provenance.finish_record(output, {
            key: value for key, value in result.items()
            if key in {"run_id", "state", "finished_at", "exit_code", "error"}
        })
        validate_schema(final, read_json(ROOT / contract["provenance_schema"]))
        result["provenance"] = path.relative_to(run_dir).as_posix()
    except (OSError, ValueError, ContractError) as error:
        result["provenance_error"] = str(error)
    validate_schema(result, result_schema)
    write_status(status_path, result)
    return result, return_code


def export_structured(output, contract, run=None):
    from scgs_structured import ExportError, export_results

    try:
        return export_results(output, contract, ROOT, run)
    except ExportError as error:
        raise ContractError("STRUCTURED_OUTPUT_FAILED", str(error)) from error


def describe_contract(contract):
    schema_keys = (
        "request_schema",
        "run_schema",
        "parameter_schema",
        "structured_schema",
        "structured_tables",
        "provenance_schema",
    )
    return {**contract, "schemas": {key: read_json(ROOT / contract[key]) for key in schema_keys}}


def require_structured_dependencies(request):
    if request.get("structured_output"):
        from scgs_structured import check_dependencies

        if not check_dependencies():
            raise ContractError(
                "STRUCTURED_DEPENDENCY_MISSING",
                "Install assets/contracts/structured-requirements.txt to enable structured output",
            )


def main():
    parser = argparse.ArgumentParser(description="Discover, validate, and run the SCGS pipeline contract")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("describe", help="Print the contract and its schemas")
    commands.add_parser("validate", help="Validate a JSON request").add_argument("request", type=Path)
    run = commands.add_parser("run", help="Run a request in a new directory")
    run.add_argument("request", type=Path)
    run.add_argument("--run-dir", type=Path, required=True)
    commands.add_parser("status", help="Read run.json").add_argument("run_dir", type=Path)
    commands.add_parser("export", help="Export a completed Nextflow output directory").add_argument("outdir", type=Path)
    args = parser.parse_args()
    contract = read_json(ROOT / "pipeline.contract.json")
    try:
        if args.command == "describe":
            result, code = describe_contract(contract), 0
        elif args.command == "status":
            try:
                result = read_json(args.run_dir / "run.json")
            except (OSError, ValueError) as error:
                raise ContractError("RUN_STATUS_UNREADABLE", str(error)) from error
            code = 0
        elif args.command == "export":
            manifest = export_structured(args.outdir, contract)
            result, code = {"structured_manifest": str(manifest)}, 0
        else:
            request, params, revision, dirty = validate_request(args.request.resolve(), contract)
            if args.command == "validate":
                result, code = {"valid": True, "entrypoint": request["entrypoint"]}, 0
            else:
                require_structured_dependencies(request)
                result, code = run_pipeline(args.run_dir, request, params, revision, dirty, contract)
    except ContractError as error:
        result, code = {"error": error.detail}, 2
    print(json.dumps(result, indent=2))
    return code


if __name__ == "__main__":
    sys.exit(main())
