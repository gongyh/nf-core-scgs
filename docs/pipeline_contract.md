---
title: AI-ready pipeline contract
---

# AI-ready pipeline contract

The versioned contract lets agents and other programs discover supported inputs, run the pipeline, and consume results using JSON and typed Parquet. The five entry points are `scgs.sc`, `scgs.bulk`, `scgs.mc`, `minimeta`, and `prepare_databases`. The contract manifest maps each entry point to Nextflow parameters and lists its public artifacts. [Contract manifest](https://github.com/gongyh/nf-core-scgs/blob/HEAD/pipeline.contract.json) · [Request schema](https://github.com/gongyh/nf-core-scgs/blob/HEAD/assets/contracts/request.schema.json)

## Connect an MCP client

SCGS provides a local Model Context Protocol (MCP) server for Linux and macOS using Python 3.11+ and stdio. Install it from the repository root. Nextflow and any dependencies for the requested profile must be available on the server host.

```bash
python3 -m venv .tools/scgs-mcp
.tools/scgs-mcp/bin/python -m pip install -r assets/contracts/mcp-requirements.txt
```

For an MCP client that accepts JSON server configuration, register the server using absolute paths to the checkout and its virtual environment.

```json
{
  "mcpServers": {
    "scgs": {
      "command": "/path/to/nf-core-scgs/.tools/scgs-mcp/bin/python",
      "args": ["/path/to/nf-core-scgs/bin/scgs_mcp.py", "--runs-dir", "/path/to/nf-core-scgs/results/mcp-runs"]
    }
  }
}
```

The server uses the checkout directory as the default base for relative input paths. Set `--input-dir` to a different directory when your datasets are stored elsewhere. Absolute input paths are also supported. The server operates with the permissions of the local user who starts it, so use it with trusted local clients.

| Tool                | Arguments                                                | Purpose                                                                |
| ------------------- | -------------------------------------------------------- | ---------------------------------------------------------------------- |
| `describe_pipeline` | None                                                     | Discover entry points, schemas, and table definitions.                 |
| `validate_request`  | `request`                                                | Validate a Contract JSON object and the local input files.             |
| `submit_run`        | `request`                                                | Submit an asynchronous analysis and return a run ID.                   |
| `get_run_status`    | `run_id`                                                 | Poll for submitted, running, succeeded, failed, or interrupted status. |
| `get_results`       | `run_id`                                                 | Locate published artifacts and the optional structured manifest.       |
| `query_table`       | `run_id`, `table`, optional `columns`, `offset`, `limit` | Read selected Parquet columns in pages of up to 1,000 rows.            |
| `get_provenance`    | `run_id`                                                 | Read the run provenance document.                                      |
| `verify_provenance` | `run_id`                                                 | Recalculate recorded file and database checksums.                      |

Call `describe_pipeline` to obtain the complete request schema. Use the same request object as the CLI example below, with `structured_output: true` if you want to query Parquet tables. After `submit_run`, keep the returned `run_id` and poll `get_run_status` until it reaches a terminal state. Background analysis continues if the MCP client disconnects. Reconnect using the same `--runs-dir` to recover its status.

Each submission gets its own directory under `--runs-dir` (default `results/mcp-runs`). It contains the resolved request, a worker log and a `run/` directory with the standard Contract outputs and Nextflow logs. The response includes the absolute `run_dir`; resolve artifact paths against it. Use a run directory outside the checkout or under an ignored directory when using a clean pinned Git revision.

For an example Parquet query after a successful structured export, call `query_table` with these arguments.

```json
{
  "run_id": "<returned run ID>",
  "table": "assembly_contigs",
  "columns": ["contig_id", "length_bp"],
  "offset": 0,
  "limit": 20
}
```

Pass the returned `next_offset` to fetch the next page. A null value means the table has no more rows. A skipped table returns its reason.

## Run provenance

Local Nextflow runs automatically create `pipeline_info/provenance.json` and its versioned JSON Schema. The Contract CLI and MCP also record provenance for failed or interrupted runs, and include the relative `provenance` path in the run status when available.

The document identifies the pipeline revision and effective parameters, the Nextflow session and execution profile, input files (including assemblies referenced in a CSV), reference databases, software environments, and published output files. Local regular files are hashed using SHA-256. The structured export is included when generated during a Contract run. Inputs that cannot be read from the launch host have a null checksum and a reason.

The database preparation workflow writes `database.manifest.json` inside each published database directory. The manifest records known upstream release and source information, evidence from version files, and the SHA-256 of each database file. Later runs reuse these manifests, including when the selected database is a subdirectory of a prepared database. Files for an external database without a manifest are hashed at launch. A missing upstream release is represented by null.

Nextflow data lineage is enabled and stored under `pipeline_info/lineage/`. The pinned `nf-prov@1.7.0` plugin generates a Workflow Run RO-Crate document at the output root (`ro-crate-metadata.json`). The output root is important because the crate references its published data. The plugin must be available in the Nextflow plugin cache for offline runs.

The task trace includes container references and resource requests. For pinned container references the digest is recorded directly. For Docker and Podman, locally inspectable image IDs and repository digests are recorded with their evidence type. Conda packages are collected from locally accessible environments identified by Nextflow lineage. Environment details that are unavailable on the launch host remain unknown.

For local provenance collection, Python 3.9 or newer must be available as `python3` on the Nextflow launch host. The collector uses the Python standard library. With remote-only output storage, the native Nextflow reports and lineage provide the available provenance. The SCGS checksum collector operates on a locally accessible output directory.

Use the MCP tools `get_provenance` and `verify_provenance` with the returned run ID. Verification reads the local files and databases again, so large datasets may take time. The response counts matching, mismatched, unavailable, and unexpected files. A missing checksum or unavailable file prevents a fully verified result.

## Discover and validate a request

Run these commands from the repository root with Nextflow on your `PATH` and the dependencies for the selected Nextflow profile available on the launch host. Install `requirements.txt` if you only need the JSON CLI. The structured requirements also include the Parquet dependencies.

```bash
python3 -m pip install -r assets/contracts/structured-requirements.txt
python3 bin/scgs_contract.py describe
```

Save this MINIMETA request as `request.json` in the repository root. It uses the bundled reads and a preassembled FASTA. Set the top-level `structured_output` field to `true` to generate the Parquet export. The field defaults to `false`.

```json
{
  "contract_version": "1.0.0",
  "entrypoint": "minimeta",
  "profile": "base,docker",
  "structured_output": true,
  "params": {
    "reads": "test-datasets/M*_R{1,2}.fastq.gz",
    "ass": false,
    "fasta": "test-datasets/ATCC25922.fa"
  }
}
```

```bash
python3 bin/scgs_contract.py validate request.json
```

The CLI resolves local input paths relative to the request file. A paired-end glob has a wildcard before the two mate alternatives, followed by a literal suffix. A single-end request uses `single_end: true` and a glob without braces. For database preparation, set `params.databases` to an explicit list such as `["checkm2", "eukcc"]`. To require a particular code revision, supply its full Git commit SHA in `pipeline_revision` and use a clean checkout of that commit.

For `scgs.bulk` with existing genome assemblies, set `params.assemblies` to
the assembly CSV. The cleaned FASTAs appear as `cleaned_imported_assembly`
with `sample_id` and `source_path`. The CSV format is documented in the
[SCGS usage guide](usage.md#existing-bulk-assemblies).

The `describe` response includes the request and run schemas, the structured manifest schema, and the Parquet table definitions. For external request validation, register the `parameter_schema` document under `nextflow_schema.json`, relative to the request schema's `$id`. Use `contract_version` for requests and run responses, `schema_version` for the structured manifest and tables, and `pipeline_revision` for the Git commit recorded by the run.

## Run and read results

```bash
python3 bin/scgs_contract.py run request.json --run-dir runs/minimeta-001
python3 bin/scgs_contract.py status runs/minimeta-001
```

`run` runs synchronously and requires a fresh local run directory. A second process can use `status` to read `run.json` while Nextflow runs. The directory also contains the resolved `params.json`, `console.log`, `nextflow.log`, and the published `results/` tree.

Read `state` and `artifacts.<id>.files` in `run.json` to locate results. Paths are relative to the run directory. Per-sample entries include `sample_id`. An artifact can be `available`, `skipped`, or `missing`. A missing required artifact marks the run as failed even when Nextflow exits successfully. A completed structured export adds `structured_manifest` to the run response. [Run response schema](https://github.com/gongyh/nf-core-scgs/blob/HEAD/assets/contracts/run.schema.json)

The CLI uses exit code 0 for success, 1 for run failure, 2 for request or CLI errors, and 130 for an interrupted run. Errors include a code, a message, and a JSON pointer when the failure identifies a request field. A successful `status` call means the response was read. Use the returned `state` to determine whether the analysis is `running`, `succeeded`, `failed`, or `interrupted`.

## Export an existing run

Pass the completed local Nextflow output directory containing `pipeline_info/published.json` to `export`. The publication index must still point to files in that output directory. Use the directory selected by `--outdir` for a direct Nextflow run or `<run-dir>/results` for a contract run.

```bash
python3 bin/scgs_contract.py export results
```

The standalone command returns the path to `structured/manifest.json`. It can also retry an export after an analysis has completed. A standalone export writes its own manifest and leaves the original run status available for diagnostics. The manifest includes `run_id` and `entrypoint` when generated during a contract run.

## Read the structured manifest and Parquet

`structured/manifest.json` lists published files and directories, artifact IDs when provided, and the state, path, row count, and sources of each typed table. The linked schema files travel with the export. The table definitions specify column types, units, nullability, primary keys, and the order of the 4-mer vector. [Structured manifest schema](https://github.com/gongyh/nf-core-scgs/blob/HEAD/assets/contracts/structured.schema.json) · [Parquet table definitions](https://github.com/gongyh/nf-core-scgs/blob/HEAD/assets/contracts/structured-tables.json)

Resolve `structured_manifest` and artifact paths from `run.json` against the run directory. Resolve all paths **inside the structured manifest**, including `sources` and schema paths, against the Nextflow output directory, which is `<run-dir>/results` for a contract run.

The following Python example validates the manifest and reads only the requested Parquet columns from the contract run above.

```python
import json
from pathlib import Path

import pyarrow.parquet as pq
from jsonschema import Draft202012Validator

run_dir = Path("runs/minimeta-001")
run = json.loads((run_dir / "run.json").read_text())
if run["state"] != "succeeded":
    raise SystemExit(run.get("error", {}).get("message", run["state"]))

outdir = run_dir / "results"
manifest = json.loads((run_dir / run["structured_manifest"]).read_text())
schema = json.loads((outdir / manifest["manifest_schema"]).read_text())
Draft202012Validator(schema).validate(manifest)

samples = manifest["tables"]["samples"]
if samples["state"] == "available":
    table = pq.read_table(outdir / samples["path"], columns=["sample_id", "single_end"])
    print(table.to_pylist())
else:
    print(samples["reason"])
```

For a standalone export, use the directory passed to `export` as `outdir` and open `outdir / "structured/manifest.json"` directly.

## Table availability and identifiers

| Parquet table             | Published source                                         | Key within a run                 |
| ------------------------- | -------------------------------------------------------- | -------------------------------- |
| `samples`                 | FastQC sample metadata from SCGS or MINIMETA             | `sample_id`                      |
| `assembly_contigs`        | Adapter-screened SCGS or MINIMETA assembly FASTAs        | `source_path`, `contig_id`       |
| `bin_membership`          | DAS Tool consensus bin FASTAs from SCGS `mc` or MINIMETA | `source_path`, `contig_id`       |
| `contig_coverage`         | Per-sample MINIMETA depth files                          | `sample_id`, `contig_id`         |
| `contig_4mer_frequencies` | MINIMETA 4-mer frequency CSV                             | `source_path`, `contig_id`       |
| `checkm2_quality`         | CheckM2 results when published                           | `source_path`, `genome_id`       |
| `taxbin_quality`          | TaxBin bin summary when published by SCGS `mc`           | `sample_id`, `bin_id`            |
| `software_versions`       | Collated software versions from any entry point          | `source_path`, `process`, `tool` |

A table with no published source has state `skipped` and reason `not_published`. A published source with zero rows produces an `available` Parquet table with `row_count: 0`. Blank or unavailable quality estimates are null, and numeric zeros remain numeric. Database preparation can expose database directories in `artifacts` with only `software_versions` available as a table.

`contig_id` comes from the upstream assembly or FASTA header. Include the assembly context when joining across samples or runs, since different assemblies can reuse identifiers. In MINIMETA, join coverage and 4-mer measurements to the joint assembly on `contig_id` within the same run. Coverage has one row per observed sample and contig pair. `depth_sum` carries the published mean depth multiplied by the span in bases. A contig absent from a sample's source depth file has no row. The 4-mer vector has 256 positions whose labels are listed in `structured-tables.json`.

## Diagnose export and run failures

| Error code or symptom           | Where to look                                                                                              |
| ------------------------------- | ---------------------------------------------------------------------------------------------------------- |
| `STRUCTURED_DEPENDENCY_MISSING` | Install the structured requirements into the Python environment used to call the CLI.                      |
| `NEXTFLOW_FAILED`               | Read `console.log` and `nextflow.log` in the run directory.                                                |
| `REQUIRED_ARTIFACT_MISSING`     | Inspect `run.json` for the missing artifact ID and check the Nextflow publication index.                   |
| `STRUCTURED_OUTPUT_FAILED`      | Read the error message for a missing index, unreadable source, invalid data, or existing export directory. |

The exporter publishes the completed directory after validating the manifest. Analysis files remain available after an export failure. To retry after correcting the reported issue, use `export` on the existing output directory. If it already contains `structured/`, move that export to a separate location before creating another.
