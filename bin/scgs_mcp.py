#!/usr/bin/env python3
"""Local MCP server for the SCGS pipeline contract."""

import argparse
import fcntl
import json
import subprocess
import sys
import threading
import traceback
from pathlib import Path
from typing import Any
from uuid import UUID, uuid4

import scgs_contract as cli
import scgs_provenance as provenance

ROOT = cli.ROOT
DEFAULT_RUNS = ROOT / "results" / "mcp-runs"


def submit(request, input_dir, runs_dir, contract):
    request, params, revision, dirty = cli.validate_request_data(request, input_dir, contract)
    cli.require_structured_dependencies(request)
    run_id = str(uuid4())
    job = runs_dir / run_id
    initial = {
        "contract_version": contract["contract_version"],
        "run_id": run_id,
        "entrypoint": request["entrypoint"],
        "pipeline_revision": revision,
        "pipeline_dirty": dirty,
        "profile": request.get("profile", "base"),
        "state": "submitted",
        "submitted_at": cli.timestamp(),
        "artifacts": {},
    }
    try:
        job.mkdir(parents=True, mode=0o700)
        cli.write_status(job / "request.json", {**request, "params": params})
        cli.write_status(job / "submission.json", initial)
        with (job / "worker.lock").open("wb") as lock, (job / "worker.log").open("wb") as log:
            # The detached worker inherits the lock, so its liveness can also be checked after a server restart.
            fcntl.flock(lock, fcntl.LOCK_EX)
            process = subprocess.Popen(
                [sys.executable, str(Path(__file__).resolve()), "--worker", str(job)],
                cwd=ROOT,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                pass_fds=(lock.fileno(),),
            )
        threading.Thread(target=process.wait, daemon=True).start()
    except OSError as error:
        raise cli.ContractError("SUBMISSION_FAILED", str(error)) from error
    return {**initial, "run_dir": str(job / "run")}


def worker(job):
    """Run independently of the MCP connection and persist startup failures."""
    contract = cli.read_json(ROOT / "pipeline.contract.json")
    try:
        request, params, revision, dirty = cli.validate_request(job / "request.json", contract)
        cli.require_structured_dependencies(request)
        _, code = cli.run_pipeline(job / "run", request, params, revision, dirty, contract, run_id=job.name)
        return code
    except cli.ContractError as error:
        detail = error.detail
    except Exception as error:
        traceback.print_exc()
        detail = {"code": "WORKER_FAILED", "message": str(error)}
    cli.write_status(job / "worker-error.json", {"error": detail, "finished_at": cli.timestamp()})
    return 1


def find_job(runs_dir, run_id):
    try:
        if str(UUID(run_id)) != run_id:
            raise ValueError(run_id)
    except ValueError as error:
        raise cli.ContractError("INVALID_RUN_ID", "Expected the UUID returned by submit_run") from error
    job = runs_dir / run_id
    if job.resolve() != job or not (job / "submission.json").is_file():
        raise cli.ContractError("RUN_NOT_FOUND", f"Unknown run {run_id}")
    return job


def read_job_status(job):
    run_dir = job / "run"
    status_path = run_dir / "run.json"
    try:
        with (job / "worker.lock").open("r+b") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                active = False
            except BlockingIOError:
                active = True
        status = cli.read_json(status_path if status_path.exists() else job / "submission.json")
        if status["state"] in {"submitted", "running"} and not active:
            error_path = job / "worker-error.json"
            failure = (
                cli.read_json(error_path)
                if error_path.exists()
                else {
                    "error": {"code": "WORKER_EXITED", "message": "Worker exited before recording a final status."},
                }
            )
            status = {**status, **failure, "state": "failed"}
    except (OSError, ValueError) as error:
        raise cli.ContractError("RUN_STATUS_UNREADABLE", str(error)) from error
    return {**status, "run_dir": str(run_dir)}


def read_manifest(job, status, contract):
    relative = status.get("structured_manifest")
    if not relative:
        raise cli.ContractError("STRUCTURED_OUTPUT_UNAVAILABLE", "This run has no completed structured export")
    run_dir = job / "run"
    if relative != "results/structured/manifest.json":
        raise cli.ContractError("INVALID_MANIFEST", "Unexpected structured manifest path")
    try:
        path = (run_dir / relative).resolve()
        if not path.is_relative_to(run_dir.resolve()):
            raise ValueError("Manifest path escapes the run directory")
        manifest = cli.read_json(path)
        cli.validate_schema(manifest, cli.read_json(ROOT / contract["structured_schema"]))
    except (OSError, ValueError) as error:
        raise cli.ContractError("MANIFEST_UNREADABLE", str(error)) from error
    return manifest


def query(job, status, contract, table, columns, offset, limit):
    import pyarrow.parquet as pq

    if offset < 0 or not 1 <= limit <= 1000:
        raise cli.ContractError("INVALID_PAGE", "offset must be non-negative and limit must be between 1 and 1000")
    manifest = read_manifest(job, status, contract)
    if table not in manifest["tables"]:
        raise cli.ContractError("UNKNOWN_TABLE", f"Unknown structured table {table}")
    entry = manifest["tables"][table]
    result = {"run_id": status["run_id"], "table": table, "state": entry["state"]}
    if entry["state"] == "skipped":
        return {**result, "reason": entry["reason"], "rows": [], "next_offset": None}

    output = (job / "run" / "results").resolve()
    path = (output / entry["path"]).resolve()
    if not path.is_relative_to(output):
        raise cli.ContractError("INVALID_TABLE_PATH", "Table path escapes the output directory")
    try:
        with pq.ParquetFile(path) as parquet:
            available = parquet.schema_arrow.names
            selected = available if columns is None else columns
            if not selected or len(set(selected)) != len(selected) or not set(selected).issubset(available):
                raise cli.ContractError("INVALID_COLUMNS", f"Select distinct columns from {available}")
            total = parquet.metadata.num_rows
            rows = []
            skip = offset
            for group in range(parquet.num_row_groups):
                group_size = parquet.metadata.row_group(group).num_rows
                if skip >= group_size:
                    skip -= group_size
                    continue
                for batch in parquet.iter_batches(row_groups=[group], columns=selected, batch_size=1024):
                    if skip >= batch.num_rows:
                        skip -= batch.num_rows
                        continue
                    rows.extend(batch.slice(skip, limit - len(rows)).to_pylist())
                    skip = 0
                    if len(rows) == limit:
                        break
                if len(rows) == limit:
                    break
    except (OSError, ValueError) as error:
        raise cli.ContractError("TABLE_UNREADABLE", str(error)) from error
    next_offset = offset + len(rows)
    return {
        **result,
        "columns": selected,
        "row_count": total,
        "offset": offset,
        "rows": rows,
        "next_offset": next_offset if next_offset < total else None,
    }


def create_server(runs_dir, input_dir):
    from mcp.server.fastmcp import FastMCP
    from mcp.server.fastmcp.exceptions import ToolError
    from mcp.types import ToolAnnotations

    runs_dir = runs_dir.resolve()
    input_dir = input_dir.resolve()
    contract = cli.read_json(ROOT / "pipeline.contract.json")
    server = FastMCP(
        "nf-core-scgs",
        instructions="Discover the SCGS contract, validate a request, submit a run, and poll its status. "
        "Use structured_output=true to enable Parquet queries. Input paths are local to the server.",
    )
    read_only = ToolAnnotations(readOnlyHint=True, openWorldHint=False)

    def invoke(function, *args):
        try:
            return function(*args)
        except cli.ContractError as error:
            raise ToolError(json.dumps(error.detail)) from error

    @server.tool(annotations=read_only)
    def describe_pipeline() -> dict[str, Any]:
        """Discover entry points, supported parameters, request and result schemas, and table definitions."""
        return {**cli.describe_contract(contract), "input_dir": str(input_dir)}

    @server.tool(annotations=read_only)
    def validate_request(request: dict[str, Any]) -> dict[str, Any]:
        """Validate a SCGS Contract JSON object against its schema and readable local inputs."""
        try:
            cli.validate_request_data(request, input_dir, contract)
        except cli.ContractError as error:
            return {"valid": False, "error": error.detail}
        return {"valid": True, "entrypoint": request["entrypoint"]}

    @server.tool(annotations=ToolAnnotations(readOnlyHint=False, destructiveHint=False, idempotentHint=False))
    def submit_run(request: dict[str, Any]) -> dict[str, Any]:
        """Start a new background Nextflow run from a validated Contract request and return its run_id."""
        return invoke(submit, request, input_dir, runs_dir, contract)

    @server.tool(annotations=read_only)
    def get_run_status(run_id: str) -> dict[str, Any]:
        """Check submitted, running, succeeded, failed, or interrupted state using the submitted run_id."""
        job = invoke(find_job, runs_dir, run_id)
        return invoke(read_job_status, job)

    @server.tool(annotations=read_only)
    def get_results(run_id: str) -> dict[str, Any]:
        """Locate artifacts and the optional structured manifest for a run."""
        job = invoke(find_job, runs_dir, run_id)
        status = invoke(read_job_status, job)
        result = {**status, "results_dir": str(job / "run" / "results")}
        if status.get("structured_manifest"):
            result["manifest"] = invoke(read_manifest, job, status, contract)
        return result

    @server.tool(annotations=read_only)
    def query_table(
        run_id: str, table: str, columns: list[str] | None = None, offset: int = 0, limit: int = 20
    ) -> dict[str, Any]:
        """Read a page of rows from a structured Parquet table, optionally selecting columns."""
        job = invoke(find_job, runs_dir, run_id)
        status = invoke(read_job_status, job)
        return invoke(query, job, status, contract, table, columns, offset, limit)

    def load_provenance(run_id):
        job = find_job(runs_dir, run_id)
        status = read_job_status(job)
        output = (job / "run" / "results").resolve()
        path = (output / provenance.PROVENANCE).resolve()
        if not path.is_relative_to(output) or not path.is_file():
            raise cli.ContractError("PROVENANCE_UNAVAILABLE", "This run has no recorded provenance")
        try:
            record = provenance.read_json(path)
            cli.validate_schema(record, cli.read_json(ROOT / contract["provenance_schema"]))
        except (OSError, ValueError) as error:
            raise cli.ContractError("PROVENANCE_UNREADABLE", str(error)) from error
        if record["execution"]["run_id"] != run_id and status["state"] not in {"submitted", "running"}:
            raise cli.ContractError("PROVENANCE_MISMATCH", "Provenance run ID does not match the requested run")
        return record, output

    @server.tool(annotations=read_only)
    def get_provenance(run_id: str) -> dict[str, Any]:
        """Read versioned provenance for a SCGS run, including data identities and execution metadata."""
        record, _ = invoke(load_provenance, run_id)
        return record

    @server.tool(annotations=read_only)
    def verify_provenance(run_id: str) -> dict[str, Any]:
        """Recalculate recorded input, output and reference database SHA-256 checksums."""
        record, output = invoke(load_provenance, run_id)
        return {"run_id": run_id, **provenance.verify(record, output)}

    return server


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-dir", type=Path, default=DEFAULT_RUNS, help="Directory for persistent MCP runs")
    parser.add_argument("--input-dir", type=Path, default=ROOT, help="Base directory for relative request input paths")
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker is not None:
        return worker(args.worker)
    create_server(args.runs_dir, args.input_dir).run(transport="stdio")
    return 0


if __name__ == "__main__":
    sys.exit(main())
