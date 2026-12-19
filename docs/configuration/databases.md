---
title: Database configuration
---

# Database Configuration

`gongyh/nf-core-scgs` can download the databases used by its SCGS and
MINIMETA workflows. Run the dedicated database workflow once in a persistent
location, then reuse the downloaded directories across analyses.

Database downloads require network access and can consume substantial storage.
Run the preparation workflow on storage that is accessible to the compute
environment used for the analysis workflow.

## Prepare Databases

Use `--prepare_databases` to select the database workflow:

```bash
nextflow run gongyh/nf-core-scgs \
    --prepare_databases \
    --db_type checkm2,metabuli,kofam,eggnog \
    -profile docker
```

The workflow writes prepared resources to `./databases` by default and records
the software versions used in `pipeline_info/`.

To prepare the default set of databases, omit `--db_type` or set it to `all`:

```bash
nextflow run gongyh/nf-core-scgs \
    --prepare_databases \
    --db_type all \
    -profile docker
```

`--db_type` accepts a comma-separated, case-insensitive list. Valid values
are:

```text
checkm2, kofam, eggnog, kraken2, kraken1, krona, gtdb, blob, metabuli, genomad, nt, core_nt, bakta, pgap, dnaberts, eukcc, mdmcleaner, fcs_gx, all
```

Do not use this workflow for every analysis by default. Prepare only the
resources needed for the options you intend to enable.

## Database Map

The table below maps each preparation selector to its output and the pipeline
parameter that consumes it. Paths are shown relative to the database output
directory.

| `--db_type` value | Prepared resource                           | Use it with                                                         | Workflow                           |
| ----------------- | ------------------------------------------- | ------------------------------------------------------------------- | ---------------------------------- |
| `checkm2`         | `checkm2_db/`                               | `--checkm2_db /path/to/checkm2_db`                                  | SCGS and MINIMETA                  |
| `kofam`           | `kofam_db/profiles/` and `kofam_db/ko_list` | `--kofam_profile /path/to/profiles --kofam_kolist /path/to/ko_list` | SCGS and MINIMETA                  |
| `eggnog`          | `eggnog_db/`                                | `--eggnog_db /path/to/eggnog_db`                                    | SCGS and MINIMETA                  |
| `kraken2`         | `kraken2_db/`                               | `--kraken2_db /path/to/kraken2_db`                                  | SCGS                               |
| `kraken1`         | `kraken1_db/`                               | `--kraken1_db /path/to/kraken1_db`                                  | SCGS                               |
| `krona`           | `krona_db/taxonomy.tab`                     | `--krona_db /path/to/krona_db/taxonomy.tab`                         | SCGS                               |
| `gtdb`            | `gtdb_db/`                                  | `--gtdb /path/to/gtdb_db`                                           | SCGS and MINIMETA                  |
| `blob`            | `blob_db/nodesDB.txt`                       | `--blob_db /path/to/blob_db/nodesDB.txt`                            | SCGS                               |
| `metabuli`        | `metabuli_db/`                              | `--metabuli_db /path/to/metabuli_db`                                | SCGS `mc` and MINIMETA             |
| `genomad`         | `db/`                                       | `--genomad_db /path/to/db`                                          | SCGS                               |
| `nt`              | `nt_db/`                                    | `--nt_db /path/to/nt_db`                                            | SCGS                               |
| `core_nt`         | `core_nt_db/`                               | `--nt_db /path/to/core_nt_db`                                       | SCGS                               |
| `bakta`           | `bakta_db/`                                 | `--bakta_db /path/to/bakta_db`                                      | SCGS and MINIMETA                  |
| `pgap`            | `pgap_db/`                                  | `--pgap_dir /path/to/pgap_db`                                       | SCGS and MINIMETA                  |
| `dnaberts`        | `dnaberts_db/`                              | `--DNABERTS_dir /path/to/dnaberts_db`                               | SCGS `mc` and MINIMETA             |
| `eukcc`           | `eukcc_db/`                                 | `--eukcc_db /path/to/eukcc_db`                                      | SCGS                               |
| `mdmcleaner`      | `mdmcleaner_db/gtdb/`                       | `--mdmcleaner --mdmcleaner_db /path/to/mdmcleaner_db`               | SCGS (prokaryotic SAG)             |
| `fcs_gx`          | `fcs_gx_db/`                                | `--fcs_gx --fcs_gx_db /path/to/fcs_gx_db`                           | SCGS (bulk DNA and eukaryotic SAG) |

`checkm2` enables CheckM2 quality assessment. Pass a `.dmnd` database file or a
directory containing `uniref100.KO.1.dmnd` directly to `--checkm2_db`. In MINIMETA,
`--run_cooccurrence_checkm` additionally runs CheckM2 on co-occurrence bins.

`gtdb` enables GTDB-Tk classification when `--gtdbtk` is true (the default).
In MINIMETA, classification runs on the final DAS Tool consensus bins.

`all` prepares both `nt` and `core_nt` for BLAST. Use `--db_type nt` or
`--db_type core_nt` to prepare one of them, or `--db_type nt,core_nt` to
prepare both BLAST databases. Pass `nt_db/` to SCGS with `--nt_db` to use `nt`,
or pass `core_nt_db/` to use `core_nt`. SCGS uses `nt` when both database
prefixes are present in the specified directory.
NCBI's `core_nt` omits some large eukaryotic chromosome assemblies, so contig
taxonomy can differ between the two databases. [NCBI BLAST database documentation](https://blast.ncbi.nlm.nih.gov/doc/blast-help/blastdatabases.html)

To prepare the MDMcleaner publication database, run:

```bash
nextflow run gongyh/nf-core-scgs --prepare_databases --db_type mdmcleaner -profile docker
```

The workflow verifies the archive checksum and publishes `./databases/mdmcleaner_db/`
by default. Pass that directory as `--mdmcleaner_db` when enabling MDMcleaner
in SCGS. The task work directory needs space for both the archive and its
extracted files. [MDMcleaner publication database](https://doi.org/10.5281/zenodo.5698995)

To prepare the full FCS-GX database, run
`nextflow run gongyh/nf-core-scgs --prepare_databases --db_type fcs_gx -profile docker`.
The workflow uses the NCBI manifest to download and verify the database, then
publishes `./databases/fcs_gx_db/` by default. The task work directory needs
approximately 470 GiB of free space, and publishing by copy requires space for
the output copy as well. Use `--fcs_gx_db` to pass that directory to SCGS.
The `all` database selection also prepares FCS-GX.
[NCBI FCS-GX database documentation](https://github.com/ncbi/fcs/wiki/FCS-GX-input#fcs-gx-database-location)

`pgap` downloads the annotation and TaxCheck data for the pinned NCBI PGAP image.
To prepare just these files, run
`nextflow run gongyh/nf-core-scgs --prepare_databases --db_type pgap -profile docker`
and pass the resulting `./databases/pgap_db` as `--pgap_dir`. Nextflow runs
TaxCheck and annotation in the matching PGAP container. [NCBI PGAP installation](https://github.com/ncbi/pgap/wiki/Installation)

`metabuli` enables TaxVAMB in SCGS `mc` mode and MINIMETA. In MINIMETA, it
also provides contig taxonomy for SemiBin2 semi-supervised training. Without
this database, MINIMETA runs SemiBin2 in self-supervised mode.

KOfam annotation requires both `--kofam_profile` and `--kofam_kolist`.
EggNOG annotation requires `--eggnog_db`. In both cases, the corresponding
workflow flag (`--kofam` or `--eggnog`) must remain enabled.

## Reuse Databases With A Config File

For repeatable runs, place absolute paths in a project or site config file:

```nextflow
params {
    checkm2_db    = '/shared/scgs-databases/checkm2_db'
    metabuli_db   = '/shared/scgs-databases/metabuli_db'
    kraken2_db    = '/shared/scgs-databases/kraken2_db'
    kraken1_db    = '/shared/scgs-databases/kraken1_db'
    krona_db      = '/shared/scgs-databases/krona_db/taxonomy.tab'
    gtdb          = '/shared/scgs-databases/gtdb_db'
    blob_db       = '/shared/scgs-databases/blob_db/nodesDB.txt'
    genomad_db    = '/shared/scgs-databases/db'
    nt_db         = '/shared/scgs-databases/nt_db'
    bakta_db      = '/shared/scgs-databases/bakta_db'
    pgap_dir      = '/shared/scgs-databases/pgap_db'
    DNABERTS_dir  = '/shared/scgs-databases/dnaberts_db'
    eukcc_db      = '/shared/scgs-databases/eukcc_db'
    mdmcleaner_db = '/shared/scgs-databases/mdmcleaner_db'
    fcs_gx_db     = '/shared/scgs-databases/fcs_gx_db'
    kofam_profile = '/shared/scgs-databases/kofam_db/profiles'
    kofam_kolist  = '/shared/scgs-databases/kofam_db/ko_list'
    eggnog_db     = '/shared/scgs-databases/eggnog_db'
}
```

Load the configuration when starting an analysis:

```bash
nextflow run gongyh/nf-core-scgs \
    --minimeta \
    --reads 'reads/*_R{1,2}.fastq.gz' \
    -c databases.config \
    -profile docker
```

The same configuration can be used with SCGS runs. A resource is used only
when the related analysis option is enabled; unused database paths do not
trigger their associated analysis steps.

## Resources Not Prepared Here

The preparation workflow does not download every optional SCGS resource. You
must obtain and configure the following independently when needed:

| Resource                                      | Parameter                          | Used for                                            |
| --------------------------------------------- | ---------------------------------- | --------------------------------------------------- |
| UniProt protein database and taxonomy mapping | `--uniprot_db`, `--uniprot_taxids` | DIAMOND and BlobTools annotation                    |
| Helixer model file                            | `--helixer_modle_file`             | Highest-priority eukaryotic gene prediction in SCGS |
| MetaEuk protein database                      | `--metaeuk_db`                     | Eukaryotic gene prediction in SCGS                  |
| Trusted protein FASTA                         | `--prokka_proteins`                | Prokka or Bakta annotation                          |
| MGPG database                                 | `--mgpg_db`                        | Pangenome analysis                                  |

See the [SCGS usage guide](../usage.md) and the
[MINIMETA workflow guide](../minimeta.md) for the analysis options that
activate these resources.

## Operational Notes

- Keep databases outside Nextflow `work/` directories. The workflow output is
  the reusable copy; task work directories can be cleaned safely after a
  successful run.
- Use absolute paths in shared configuration files so that compute nodes and
  container runtimes resolve the same resources.
- With Docker, Podman, Singularity, or Apptainer, ensure the database parent
  directory is mounted or otherwise visible to task containers.
- Re-run a specific `--db_type` value when you intentionally need to refresh
  that resource.
