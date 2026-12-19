---
title: MINIMETA workflow
---

# MINIMETA Workflow

MINIMETA is the metagenomic single-cell workflow in `gongyh/nf-core-scgs`. It
combines read processing, optional per-cell read correction and joint assembly, coverage
estimation, complementary binning methods, bin consolidation, quality
assessment, and optional functional annotation.

![Schematic image of minimeta pipeline](diagrams/minimeta.svg)

For installation and executor configuration, see the main
[project README](https://github.com/gongyh/nf-core-scgs#readme) and [installation guide](installation.md).

## Quick Start

Run MINIMETA by adding `--minimeta`:

```bash
nextflow run gongyh/nf-core-scgs \
    --minimeta \
    --reads 'data/*_R{1,2}.fastq.gz' \
    --pgap_dir /shared/pgap \
    --gtdb /shared/gtdb \
    --outdir results/minimeta \
    -profile docker
```

The workflow requires Nextflow 26.04.0 or later. Substitute `docker` with an
appropriate supported execution profile, such as `singularity`, `apptainer`,
or `conda`.

MINIMETA uses the GTDB-Tk genus as the starting name for PGAP. PGAP TaxCheck
uses ANI to identify a high-confidence species match. Bins without a usable
genus or a high-confidence match go to Bakta if `--bakta_db` is available and
to Prokka otherwise. [Genome annotation options](usage.md#genome-annotation)

To run the bundled MINIMETA test dataset from a local checkout:

```bash
nextflow run . --minimeta -profile test_minimeta,docker
```

### GPU Support

Add `gpu` to the execution profiles to enable GPU support for the SemiBin2,
TaxVAMB, and DCVBIN binners:

```bash
nextflow run gongyh/nf-core-scgs \
    --minimeta \
    --reads 'data/*_R{1,2}.fastq.gz' \
    --outdir results/minimeta \
    -profile docker,gpu
```

The `gpu` profile requests one GPU for GPU-labeled processes. It passes
`--gpus all --shm-size 8g` to Docker or Podman, or `--nv` to Singularity or
Apptainer, so the host must provide a compatible GPU and container runtime.
TaxVAMB still requires `--metabuli_db`, and DCVBIN still requires
`--DNABERTS_dir`; the GPU profile does not enable optional binners without
their required resources.

## Inputs

MINIMETA accepts paired-end reads by default. `--reads` must be a quoted glob
with `{1,2}` marking each pair:

```bash
--reads 'reads/*_R{1,2}.fastq.gz'
```

Use `--single_end` for single-end data. Do not combine paired-end and
single-end samples in one run.

For input layouts that cannot be represented with one glob, supply
`readPaths` from a Nextflow config file:

```nextflow
params {
    readPaths = [
        ['cell_01', ['/data/cell_01_R1.fastq.gz', '/data/cell_01_R2.fastq.gz']],
        ['cell_02', ['/data/cell_02_R1.fastq.gz', '/data/cell_02_R2.fastq.gz']]
    ]
}
```

Launch with the config file using `-c samples.config`.

By default, MINIMETA normalizes reads with BBNORM and creates joint SPAdes
contigs (`--ass true`). Only assembled contigs of at least 1,000 bp are used
for remapping and binning. To use preassembled metagenome contigs instead,
disable assembly and supply `--fasta`:

```bash
nextflow run gongyh/nf-core-scgs \
    --minimeta \
    --ass false \
    --reads 'data/*_R{1,2}.fastq.gz' \
    --fasta /path/to/merged.contigs.fasta \
    --outdir results/minimeta \
    -profile docker
```

The supplied FASTA replaces the joint SPAdes contigs; read correction,
merging, and joint assembly are skipped. The reads are still trimmed and
remapped to the cleaned contigs for coverage and binning.
`--fasta` is required when `--ass false` is set. When both are
supplied, assembly runs and the FASTA is not used as the MINIMETA contig input.

Boolean options accept `true` or `false` explicitly. For example,
`--run_cooccurrence_checkm false` keeps co-occurrence CheckM2 disabled.

MINIMETA automatically runs FCS-adaptor on the original SPAdes or imported
FASTA before remapping. Use a container profile such as `docker`. The workflow trims terminal hits, splits at
internal hits, excludes contigs flagged for removal, and keeps cleaned fragments
at least `--fcs_adaptor_min_length` bp long. Remapping and binning use this
cleaned FASTA. The `fcs_adaptor/` results directory contains the cleaned FASTA,
the original screening report, and NCBI's screening logs, including the
internal hits skipped by the scanner's built-in cleanup.

## What The Workflow Does

1. Runs FastQC and, unless `--notrim` is set, Trim Galore.
2. By default, normalizes reads with BBNORM, corrects each sample, merges corrected reads, and performs joint SPAdes assembly.
3. With `--ass false`, imports the `--fasta` contigs instead. Screens and cleans the contigs with FCS-adaptor, length-filters the fragments, and remaps trimmed reads.
4. Builds single-sample and multi-sample coverage features.
5. Produces bins with co-occurrence binning and SemiBin2. TaxVAMB and DCVBIN are enabled when their respective resources are provided.
6. Consolidates available bin sets with DAS Tool.
7. Annotates final DAS Tool bins with PGAP, Prokka, or Bakta. Runs CheckM2, GTDB-Tk, KOfam, and EggNOG when their databases are configured.
8. Generates a MultiQC report and software-version report.

## MINIMETA Parameters

| Parameter                                 | Default     | Purpose                                                          |
| ----------------------------------------- | ----------- | ---------------------------------------------------------------- |
| `--minimeta`                              | `false`     | Select the MINIMETA workflow.                                    |
| `--ass [true\|false]`                     | `true`      | Run BBNORM normalization, correction, and joint SPAdes assembly. |
| `--fasta <path>`                          | unset       | Preassembled contigs; required with `--ass false`.               |
| `--fcs_adaptor_mode <prok\|euk>`          | `prok`      | Select the FCS-adaptor screening mode.                           |
| `--fcs_adaptor_min_length <int>`          | `1000`      | Minimum contig or fragment length after FCS-adaptor cleaning.    |
| `--outdir <path>`                         | `./results` | Directory for published results.                                 |
| `--notrim`                                | `false`     | Skip adapter and quality trimming.                               |
| `--saveTrimmed`                           | `false`     | Publish trimmed reads.                                           |
| `--allow_multi_align`                     | `false`     | Retain secondary and unmapped remapping alignments.              |
| `--min_length <int>`                      | `10000`     | Minimum contig length for co-occurrence binning.                 |
| `--cooccurrence_eps <number>`             | `0.05`      | Distance threshold for co-occurrence binning.                    |
| `--run_cooccurrence_checkm [true\|false]` | `false`     | Run CheckM2 on co-occurrence bins when `--checkm2_db` is set.    |
| `--checkm2_db <path>`                     | unset       | CheckM2 database for bin quality assessment.                     |
| `--gtdb <path>`                           | unset       | GTDB-Tk reference database for final DAS Tool bins.              |
| `--gtdbtk [true\|false]`                  | `true`      | Classify final bins when `--gtdb` is supplied.                   |
| `--bulk_abundance <path>`                 | unset       | Compare final bin species with a Sylph relative-abundance TSV.   |
| `--bulk_top_n <int>`                      | `10`        | Maximum species rank for bulk dominance.                         |
| `--bulk_min_abundance_pct <number>`       | `1.0`       | Minimum relative abundance percentage for bulk dominance.        |
| `--metabuli_db <path>`                    | unset       | Metabuli taxonomy for SemiBin2 and TaxVAMB.                      |
| `--DNABERTS_dir <path>`                   | unset       | Enable the DCVBIN integration.                                   |
| `--kofam`                                 | `true`      | Enable KOfam annotation when both KOfam resources are supplied.  |
| `--pgap_dir`                              | unset       | Installed PGAP release with TaxCheck data.                       |
| `--pgap_organisms`                        | unset       | TSV mapping final bin IDs to NCBI organism names for PGAP.       |
| `--pgap_organism`                         | unset       | Shared NCBI organism name for bins without a TSV entry.          |
| `--bakta_db`                              | unset       | Bakta database for bins without PGAP resources.                  |
| `--kofam_profile <path>`                  | unset       | KOfam profile database.                                          |
| `--kofam_kolist <path>`                   | unset       | KOfam KO-list file.                                              |
| `--eggnog`                                | `true`      | Enable EggNOG annotation when `--eggnog_db` is supplied.         |
| `--eggnog_db <path>`                      | unset       | EggNOG database.                                                 |

Use `nextflow run gongyh/nf-core-scgs --minimeta --help` to display the
workflow-specific help text.

## Optional Resource Configuration

Database-dependent steps are skipped when their required resource is not
provided. A practical full-featured configuration looks like this:

```bash
nextflow run gongyh/nf-core-scgs \
    --minimeta \
    --reads 'data/*_R{1,2}.fastq.gz' \
    --checkm2_db /path/to/checkm2_db \
    --gtdb /path/to/gtdb_db \
    --metabuli_db /path/to/metabuli_db \
    --DNABERTS_dir /path/to/dnaberts_model \
    --kofam_profile /path/to/profiles \
    --kofam_kolist /path/to/ko_list \
    --eggnog_db /path/to/eggnog_db \
    -profile docker
```

The database preparation workflow can create several supported resources:

```bash
nextflow run gongyh/nf-core-scgs \
    --prepare_databases \
    --db_type checkm2,gtdb,kofam,eggnog,metabuli \
    -profile docker
```

See [database configuration](configuration/databases.md) for general
database guidance.

With `--metabuli_db`, contigs are classified once and the annotations are
converted for TaxVAMB and SemiBin2 semi-supervised training. Without it,
SemiBin2 uses self-supervised training and TaxVAMB is skipped.

## Results

GTDB-Tk classification of final consensus bins is published under `gtdb/`,
including its full output directory, `taxa.txt`, and the MultiQC taxonomy table.
It is skipped when no final bins are produced, `--gtdb` is unset, or
`--gtdbtk false` is supplied.

With `--bulk_abundance`, the classified species are compared with one or more
bulk samples. See [bulk species dominance](bulk_species_dominance.md) for
the input format and thresholds.

MINIMETA publishes its results below `--outdir`. Key directories include:

| Directory                                  | Contents                                                                                                |
| ------------------------------------------ | ------------------------------------------------------------------------------------------------------- |
| `fastqc/`                                  | Raw-read FastQC reports and archives.                                                                   |
| `trim_galore/`                             | Trimming logs, post-trimming FastQC output, and optionally trimmed reads.                               |
| `spades/`                                  | Per-sample correction and joint assembly results when `--ass` is set.                                   |
| `merged/` and `merged_bam/`                | Merged corrected reads (with `--ass`) and combined alignment files.                                     |
| `cooccurrence_bins/` and `extracted_bins/` | Co-occurrence clustering, coverage and p-value heatmaps, t-SNE plot (when enabled), and extracted bins. |
| `semibin2_bins/`                           | SemiBin2 binning results.                                                                               |
| `binning/das_tool/`                        | Consolidated bin set produced by DAS Tool.                                                              |
| `CheckM2/`                                 | CheckM2 quality-assessment output, when configured.                                                     |
| `bulk_species_dominance/`                  | Per-bulk-sample dominance and cross-sample species summaries, when configured.                          |
| `pgap/`, `bakta/`, and `prokka/`           | Results from the annotators used for each bin.                                                          |
| `kofam/` and `eggnog/`                     | Functional annotation results when enabled.                                                             |
| `MultiQC/`                                 | MultiQC report, parsed data, plots, and version information.                                            |
| `pipeline_info/`                           | Collated software versions.                                                                             |

Optional TaxVAMB and DCVBIN outputs are also published when those branches are
enabled. See the shared [output documentation](output.md) for details on
FastQC and MultiQC files.

For automated analysis, enable the structured export in a contract request or
export an existing MINIMETA output directory. The JSON manifest links to
Parquet tables for the joint assembly contigs, per-sample coverage, 4-mer
frequencies, and DAS Tool bin membership when their sources are available.
See the [AI-ready pipeline contract](pipeline_contract.md).

The `cooccurrence_bins/` directory includes `coverage_heatmap.png` (samples as
rows, filtered contigs as columns, `log2(coverage + 1)`, both axes clustered
using average linkage and Euclidean distance with dendrograms), `pvalue_heatmap.png`
(the contig-contig p-value matrix on a 0-1 scale), and `tsne_embedding.png`
when t-SNE is enabled and at least one contig remains. Embedding points are
coloured by bin; unbinned contigs are grey.
