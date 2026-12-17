# Pipeline contract

The versioned contract covers `scgs.sc`, `scgs.bulk`, `scgs.mc`, `minimeta`, and `prepare_databases`. The [contract manifest](../pipeline.contract.json) maps each entry point to Nextflow parameters and lists its public artifacts. The [request schema](../assets/contracts/request.schema.json) defines the supported parameters for each entry point.

## Discover and validate a request

Run these commands from the repository root with Nextflow on your PATH and the dependencies for the Nextflow profile available on the launch host.

```bash
python3 -m pip install -r assets/contracts/requirements.txt
python3 bin/scgs_contract.py describe
```

Save the following example as `request.json` in the repository root.

```json
{
  "contract_version": "1.0.0",
  "entrypoint": "minimeta",
  "profile": "base,docker",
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

For external JSON Schema validation, register the `parameter_schema` document returned by `describe` under `nextflow_schema.json`, relative to the request schema's `$id`.

## Run and read results

```bash
python3 bin/scgs_contract.py run request.json --run-dir runs/minimeta-001
python3 bin/scgs_contract.py status runs/minimeta-001
```

`run` runs synchronously and requires a fresh local run directory. A second process can use `status` to read `run.json` while Nextflow runs. The directory also contains the resolved `params.json`, `console.log`, `nextflow.log`, and the published `results/` tree.

Read `artifacts.<id>.files` in [run.json](../assets/contracts/run.schema.json) to locate results. Paths are relative to the run directory. Per-sample entries include `sample_id`. An artifact can be `available`, `skipped`, or `missing`. A missing required artifact marks the run as failed even when Nextflow exited successfully.

The CLI uses exit code 0 for success, 1 for run failure, 2 for request or CLI errors, and 130 for an interrupted run. Errors include a code, a message, and a JSON pointer when the failure identifies a request field. To get the outcome of an existing run, inspect `state` in the JSON returned by `status`.

The pipeline publishes the underlying file index as `results/pipeline_info/published.json`. The stable interface for automated consumers is the contract manifest and its request and run schemas.

## Structured output for automated consumers

Install the export dependencies with `python3 -m pip install -r assets/contracts/structured-requirements.txt`. For a new contract run, add `"structured_output": true` at the top level of the request. After a successful export, `run.json` contains `structured_manifest`. To export an existing local Nextflow output directory that has its publication index, run:

```bash
python3 bin/scgs_contract.py export results
```

Read `results/structured/manifest.json` first. It lists published files and directories, stable artifact IDs where available, and the availability, path, row count, and upstream sources of each typed table. Paths in the manifest are relative to the Nextflow output directory. The export includes `manifest.schema.json` and `structured-tables.json`. The latter defines the Parquet columns, types, nullability, units, and the order of the 4-mer vector. Both schemas are also available through `describe`.

| Parquet table                       | Source                                                               |
| ----------------------------------- | -------------------------------------------------------------------- |
| `samples`                           | Input sample metadata recorded by FastQC                             |
| `assembly_contigs`                  | Contig identifiers and lengths from adapter-screened assembly FASTAs |
| `bin_membership`                    | Contig identifiers in published DAS Tool consensus bin FASTAs        |
| `contig_coverage`                   | Per-sample MINIMETA depth files                                      |
| `contig_4mer_frequencies`           | MINIMETA 4-mer frequency CSV                                         |
| `checkm2_quality`, `taxbin_quality` | CheckM2 and TaxBin quality reports                                   |
| `software_versions`                 | Collated software versions                                           |

A table with no published source has state `skipped`. A published source with zero rows produces an empty Parquet table. Blank or unavailable quality estimates are null, and numeric zeros remain numeric. Coverage uses the summed depth values as published per sample, so contigs absent from a sample's depth file are absent from the table. FASTA, BAM, plots, reports, and database directories remain accessible through the source inventory.

Exports are published as a unit after validation. If export fails, the analysis files remain available and a contract run reports `STRUCTURED_OUTPUT_FAILED`. An existing `structured/` directory is protected from overwrite.
