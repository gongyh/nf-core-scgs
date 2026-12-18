"""Export the Nextflow publication index and supported datasets as JSON and Parquet."""

import csv
import json
import math
import shutil
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory

from clean_fcs_adaptor import fasta_records
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

FASTA_SUFFIXES = {".fa", ".fasta", ".fna"}
BATCH_SIZE = 8192


class ExportError(ValueError):
    pass


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def indexed_paths(value, output):
    if isinstance(value, str) and value and "\0" not in value:
        path = Path(value)
        candidates = [path]
        if not path.is_absolute():
            if ".." in path.parts:
                return
            candidates = [output / path]
            candidates.extend(
                output.joinpath(*path.parts[index + 1 :])
                for index, part in enumerate(path.parts[:-1])
                if part == output.name
            )
        for candidate in candidates:
            resolved = candidate.resolve()
            if resolved.is_relative_to(output) and (resolved.is_file() or resolved.is_dir()):
                yield resolved.relative_to(output)
                break
    elif isinstance(value, dict):
        for member in value.values():
            yield from indexed_paths(member, output)
    elif isinstance(value, list):
        for member in value:
            yield from indexed_paths(member, output)


def normalize_index(rows, output):
    if not isinstance(rows, list):
        raise ExportError("Expected a JSON array of Nextflow publication records")
    entries, samples = {}, {}
    for row in rows:
        if not isinstance(row, dict) or not isinstance(row.get("destination"), str) or "files" not in row:
            raise ExportError("Invalid Nextflow publication record")
        dest = row["destination"]
        files = row["files"]
        meta = {}
        if dest in {"fastqc", "fastqc/zips"} and isinstance(files, list) and files and isinstance(files[0], dict):
            meta = files[0]
            files = files[1:]
        sample_id = row.get("sample_id", meta.get("id"))
        artifact_id = row.get("artifact_id")
        if dest in {"fastqc", "fastqc/zips"} and sample_id:
            single_end = row.get("single_end", meta.get("single_end"))
            if single_end is not None or sample_id not in samples:
                if samples.get(sample_id) not in (None, single_end):
                    raise ExportError(f"Conflicting sequencing layouts for sample {sample_id}")
                samples[sample_id] = single_end
        elif artifact_id == "cleaned_imported_assembly" and sample_id:
            samples.setdefault(sample_id, None)

        paths = set(indexed_paths(files, output))
        if artifact_id and not paths:
            raise ExportError(f"Indexed artifact {artifact_id} has no readable path under {output}")
        for path in paths:
            entry = {
                "path": path.as_posix(),
                "kind": "directory" if (output / path).is_dir() else "file",
                "destination": dest,
            }
            if sample_id:
                entry["sample_id"] = sample_id
            if artifact_id:
                entry["artifact_id"] = artifact_id
            # Keep the explicit metadata from a tagged publication when two branches publish the same path.
            previous = entries.get(path)
            if previous is None or ("artifact_id" in entry and "artifact_id" not in previous):
                entries[path] = entry
    return [entries[path] for path in sorted(entries)], samples


def number(value, nullable=False):
    if nullable and (value is None or value.strip().lower() in {"", "na", "nan", "n/a", "none", "null"}):
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ExportError(f"Expected a finite number, received {value!r}")
    return result


def delimited(path, delimiter, expected=None):
    with path.open(newline="", encoding="utf-8") as handle:
        rows = csv.reader(handle, delimiter=delimiter, strict=True)
        if expected is None:
            for row in rows:
                if len(row) != 2:
                    raise ExportError(f"{path.name} line {rows.line_num}: expected two columns")
                yield row
            return

        header = next(rows, None)
        if not header or len(set(header)) != len(header) or not set(expected).issubset(header):
            raise ExportError(f"{path.name}: missing or ambiguous columns, expected {', '.join(expected)}")
        indices = [header.index(column) for column in expected]
        for row in rows:
            if len(row) != len(header):
                raise ExportError(f"{path.name} line {rows.line_num}: expected {len(header)} columns")
            yield tuple(row[index] for index in indices)


def fasta_rows(path):
    with path.open(encoding="utf-8") as handle:
        for header, sequence in fasta_records(handle):
            yield header.split(maxsplit=1)[0], len(sequence)


def rows_from_source(table_id, source, output, columns):
    relative = source["path"]
    path = output / relative
    if table_id == "assembly_contigs":
        for contig, length in fasta_rows(path):
            yield relative, source.get("sample_id"), contig, length
    elif table_id == "bin_membership":
        for fasta in sorted(path.iterdir()):
            if fasta.suffix in FASTA_SUFFIXES and fasta.is_file() and fasta.resolve().is_relative_to(output):
                for contig, _ in fasta_rows(fasta):
                    yield fasta.relative_to(output).as_posix(), source.get("sample_id"), fasta.stem, contig
    elif table_id == "contig_coverage":
        for contig, depth in delimited(path, "\t"):
            yield relative, source.get("sample_id", path.stem), contig, number(depth)
    elif table_id == "contig_4mer_frequencies":
        labels = columns[-1]["labels"]
        for contig, *values in delimited(path, ",", ["contig_id", *labels]):
            yield relative, contig, [number(value) for value in values]
    elif table_id == "checkm2_quality":
        for genome, completeness, contamination in delimited(path, "\t", ["Name", "Completeness", "Contamination"]):
            yield relative, genome, number(completeness, True), number(contamination, True)
    elif table_id == "taxbin_quality":
        fields = ["sample", "bin", "estimator", "status", "contigs", "bases", "completeness", "contamination"]
        for row in delimited(path, "\t", fields):
            sample, bin_id, estimator, status, contigs, bases, completeness, contamination = row
            yield (
                relative, sample, bin_id, estimator, status, int(contigs), int(bases),
                number(completeness, True), number(contamination, True),
            )
    elif table_id == "software_versions":
        import yaml

        versions = yaml.load(path.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
        if not isinstance(versions, dict) or any(not isinstance(tools, dict) for tools in versions.values()):
            raise ExportError(f"{path.name}: expected a mapping of processes to software versions")
        for process, tools in sorted(versions.items()):
            for tool, version in sorted(tools.items()):
                if not isinstance(version, str):
                    raise ExportError(f"{path.name}: expected a scalar version for {process}/{tool}")
                yield relative, process, tool, version or None


def table_sources(artifacts):
    tagged_tables = {
        "cleaned_spades_assembly": "assembly_contigs",
        "cleaned_imported_assembly": "assembly_contigs",
        "cleaned_joint_assembly": "assembly_contigs",
        "cleaned_pasa_assembly": "assembly_contigs",
        "contig_depth": "contig_coverage",
        "contig_4mer": "contig_4mer_frequencies",
        "checkm2_report": "checkm2_quality",
        "taxbin_summary": "taxbin_quality",
        "software_versions": "software_versions",
    }
    sources = {table: [] for table in tagged_tables.values()}
    sources["bin_membership"] = []
    for artifact in artifacts:
        tag = artifact.get("artifact_id")
        path = Path(artifact["path"])
        dest = artifact["destination"]
        if tag == "consensus_bins" and artifact["kind"] == "directory":
            sources["bin_membership"].append(artifact)
        elif artifact["kind"] == "file":
            table = tagged_tables.get(tag)
            if not table and dest == "coverage_depth" and path.suffix == ".depth" and path.stem != "merged":
                table = "contig_coverage"
            elif not table and dest == "kmer" and path.name.endswith("_k4.csv"):
                table = "contig_4mer_frequencies"
            elif not table and path.as_posix() == "taxbin/bins.tsv":
                table = "taxbin_quality"
            elif not table and dest.startswith("fcs_adaptor/") and path.name.endswith(".pasa1000.fasta"):
                table = "assembly_contigs"
                artifact = {**artifact, "sample_id": path.parent.parent.name}
            if table:
                sources[table].append(artifact)
    return sources


def write_parquet(path, rows, columns, table_id, version):
    import pyarrow as pa
    import pyarrow.parquet as pq

    types = {"bool": pa.bool_(), "string": pa.string(), "int64": pa.int64(), "float64": pa.float64()}
    types["float64[256]"] = pa.list_(pa.field("element", pa.float64(), nullable=False), 256)
    schema = pa.schema(
        [pa.field(column["name"], types[column["type"]], nullable=column["nullable"]) for column in columns],
        metadata={"scgs.table": table_id, "scgs.schema_version": version},
    )
    batch, count = [], 0
    with pq.ParquetWriter(path, schema, compression="zstd") as writer:
        for row in rows:
            batch.append(row)
            if len(batch) == BATCH_SIZE:
                writer.write_batch(to_batch(batch, schema))
                count += len(batch)
                batch.clear()
        if batch:
            writer.write_batch(to_batch(batch, schema))
    return count + len(batch)


def to_batch(rows, schema):
    import pyarrow as pa

    arrays = [pa.array(values, type=field.type) for values, field in zip(zip(*rows), schema)]
    for array, field in zip(arrays, schema):
        if array.null_count and not field.nullable:
            raise ExportError(f"Missing value in required column {field.name}")
    return pa.RecordBatch.from_arrays(arrays, schema=schema)


def check_dependencies():
    return find_spec("pyarrow") is not None and find_spec("yaml") is not None


def export_results(output, contract, project, run=None):
    if not check_dependencies():
        raise ExportError("Install assets/contracts/structured-requirements.txt to enable structured output")
    import pyarrow as pa
    import yaml

    output = output.resolve()
    schema_path = project / contract["structured_schema"]
    catalog_path = project / contract["structured_tables"]
    catalog = read_json(catalog_path)
    schema = read_json(schema_path)
    source_index = contract["published_index"]
    target = output / "structured"
    if target.exists():
        raise ExportError(f"Structured output already exists at {target}")
    try:
        artifacts, samples = normalize_index(read_json(output / source_index), output)
        sources = table_sources(artifacts)
        sources["samples"] = [
            artifact
            for artifact in artifacts
            if artifact.get("sample_id") in samples
            and (
                artifact["destination"] in {"fastqc", "fastqc/zips"}
                or artifact.get("artifact_id") == "cleaned_imported_assembly"
            )
        ]
        manifest = {
            "schema_version": catalog["schema_version"],
            "source_index": source_index,
            "manifest_schema": "structured/manifest.schema.json",
            "table_schemas": "structured/structured-tables.json",
            "artifacts": artifacts,
            "tables": {},
        }
        if run is not None:
            manifest.update(run_id=run["run_id"], entrypoint=run["entrypoint"])

        with TemporaryDirectory(prefix=".structured-", dir=output) as temp:
            staging = Path(temp) / "structured"
            staging.mkdir()
            for table_id, spec in catalog["tables"].items():
                table_inputs = sources[table_id]
                if not table_inputs:
                    manifest["tables"][table_id] = {"state": "skipped", "reason": "not_published", "sources": []}
                    continue
                columns = spec["columns"]
                rows = (
                    sorted(samples.items())
                    if table_id == "samples"
                    else (row for source in table_inputs for row in rows_from_source(table_id, source, output, columns))
                )
                filename = f"{table_id}.parquet"
                row_count = write_parquet(staging / filename, rows, columns, table_id, catalog["schema_version"])
                manifest["tables"][table_id] = {
                    "state": "available", "path": f"structured/{filename}", "row_count": row_count,
                    "sources": sorted({source["path"] for source in table_inputs}),
                }
            Draft202012Validator(schema).validate(manifest)
            (staging / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
            shutil.copyfile(schema_path, staging / "manifest.schema.json")
            shutil.copyfile(catalog_path, staging / "structured-tables.json")
            staging.rename(target)
    except (OSError, ValueError, csv.Error, pa.ArrowException, yaml.YAMLError, ValidationError) as error:
        raise ExportError(str(error)) from error
    return target / "manifest.json"
