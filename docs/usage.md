---
title: SCGS usage
---

# gongyh/nf-core-scgs: Usage

## Table of contents

<!-- Install Atom plugin markdown-toc-auto for this ToC to auto-update on save -->
<!-- TOC START min:2 max:3 link:true asterisk:true update:true -->

- [Table of contents](#table-of-contents)
- [Introduction](#introduction)
- [Running the pipeline](#running-the-pipeline)
  - [Updating the pipeline](#updating-the-pipeline)
  - [Reproducibility](#reproducibility)
- [Main arguments](#main-arguments)
  - [`-profile`](#-profile)
  - [`--reads`](#--reads)
  - [`--singleEnd`](#--singleend)
  - [`--bulk_abundance`](#--bulk_abundance)
- [Genome annotation](#genome-annotation)
- [Reference genomes](#reference-genomes)
  - [`--genome` (using iGenomes)](#--genome-using-igenomes)
  - [`--fasta`](#--fasta)
  - [`--igenomesIgnore`](#--igenomesignore)
- [Job resources](#job-resources)
  - [Automatic resubmission](#automatic-resubmission)
  - [Custom resource requests](#custom-resource-requests)
- [AWS Batch specific parameters](#aws-batch-specific-parameters)
  - [`--awsqueue`](#--awsqueue)
  - [`--awsregion`](#--awsregion)
- [Other command line parameters](#other-command-line-parameters)
  - [`--outdir`](#--outdir)
  - [`--email`](#--email)
  - [`-name`](#-name)
  - [`-resume`](#-resume)
  - [`-c`](#-c)
  - [`--custom_config_version`](#--custom_config_version)
  - [`--custom_config_base`](#--custom_config_base)
  - [`--max_memory`](#--max_memory)
  - [`--max_time`](#--max_time)
  - [`--max_cpus`](#--max_cpus)
  - [`--plaintext_email`](#--plaintext_email)
  - [`--monochrome_logs`](#--monochrome_logs)
  - [`--multiqc_config`](#--multiqc_config)
  <!-- TOC END -->

## Introduction

Nextflow handles job submissions on SLURM or other environments, and supervises running the jobs. Thus the Nextflow process must run until the pipeline is finished. We recommend that you put the process running in the background through `screen` / `tmux` or similar tool. Alternatively you can run nextflow within a cluster job submitted your job scheduler.

It is recommended to limit the Nextflow Java virtual machines memory. We recommend adding the following line to your environment (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```

<!-- nf-core: Document required command line parameters to run the pipeline-->

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run gongyh/nf-core-scgs --reads '*_R{1,2}.fastq.gz' -profile base,docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

SCGS assembles reads with SPAdes by default (`--ass true`). To skip assembly,
set `--ass false`; reference-based analyses can still use `--fasta` or a
configured `--genome`. The MINIMETA workflow also assembles by default; see the
[MINIMETA guide](minimeta.md) for using `--ass false` with a preassembled
metagenome FASTA.

SCGS automatically cleans SPAdes contigs and final PASA scaffolds with
FCS-adaptor. MINIMETA cleans both its joint assembly and imported contigs.
Use a container profile such as `docker`. After trimming or splitting the
contigs, the workflow retains fragments of at least 1,000 bp by default.
Set `--fcs_adaptor_min_length` to change the cutoff. SCGS uses prokaryotic
screening by default and eukaryotic screening with `--euk` or `--fungus`.
Set `--fcs_adaptor_mode prok` or `--fcs_adaptor_mode euk` to override it.

### SCGS modes

| Mode                  | Input                                                         |
| --------------------- | ------------------------------------------------------------- |
| `--mode bulk`         | Pure-culture reads or existing assemblies.                    |
| `--mode sc` (default) | Single-cell reads for single amplified genome (SAG) analysis. |
| `--mode mc`           | Multi-cell reads for single-sample mini-metagenome analysis.  |

In `sc` mode, provide `--refs_fna` to run PASA or both `--fasta` and `--vcf`
to run VG. ACDC uses `--acdc` and `--kraken1_db` with BlobTools taxonomy.
`--graphbin` uses BlobTools assignments for cleaned contigs that retain their
original SPAdes graph paths on assemblies without PASA scaffolding. MonoVar,
copy-number variant calling and doublet detection are also specific to `sc`.

In `mc` mode, SCGS assembles each sample independently. Multiple samples
can be supplied in one run. Keep assembly enabled and configure at least one
binning method. SCGS runs every available method, logs missing or invalid
resources for skipped methods, and stops at startup if none are available.

| Method   | How to enable                                                         |
| -------- | --------------------------------------------------------------------- |
| TaxBin   | Supply `--nt_db` and `--blob_db` with `--blastn` and `--blob` enabled |
| DCVBin   | Supply `--DNABERTS_dir`                                               |
| TaxVAMB  | Supply `--metabuli_db`                                                |
| QuickBin | Set `--quickbin`                                                      |

TaxBin groups contigs by BlobTools taxonomy and estimates prokaryotic bin
quality with CheckM. Supply `--eukcc_db` to estimate eukaryotic bin quality
with EukCC. Without a usable EukCC database, TaxBin retains the eukaryotic
bins and reports `no_estimate`. The binning rank defaults to genus and can
be set with `--split_bac_level` and `--split_euk_level`.
[TaxBin outputs](output.md#taxbin)

After the available `mc` binners finish, SCGS applies the `--sag_auto_decontam`
domain rule to every bin. Eukaryotic bins are dereplicated across binners with
skANI at 95% ANI, while all remaining bins are integrated with DAS Tool. The
DAS Tool consensus bins are used for downstream prokaryotic annotation and
GTDB-Tk classification.

```bash
nextflow run . -profile base,docker --reads '*_R{1,2}.fastq.gz' \
    --mode mc --nt_db /path/to/nt_db --blob_db /path/to/nodesDB.txt \
    --eukcc_db /path/to/eukcc_db
```

Use the [MINIMETA workflow](minimeta.md) to assemble multiple input
samples jointly.

#### TaxVAMB in mc mode

Provide `--metabuli_db /path/to/metabuli_db` with `--mode mc` to run TaxVAMB
independently on each sample. The model uses tetranucleotide frequencies and
Metabuli taxonomy for cleaned contigs of at least 2,000 bp. It uses Metabuli
labels directly and requires neither BAM nor abundance input.
[Database setup](configuration/databases.md) · [TaxVAMB outputs](output.md#taxvamb)

#### DCVBin in mc mode

Pass `--DNABERTS_dir /path/to/dnaberts_db` in `--mode mc` to run DCVBin
independently on each sample's cleaned contigs of at least 2,000 bp.
DCVBin fuses DNABERT-S embeddings and tetranucleotide frequencies in a VAE
and uses marker genes to guide clustering. SCGS uses sequence features only.
The `gpu` profile enables GPU acceleration where available. See the
[database setup](configuration/databases.md) and [DCVBin outputs](output.md#dcvbin).

#### QuickBin in mc mode

Set `--quickbin` to run QuickBin independently on each sample's cleaned
assembly in `flat` mode. The assembly FASTA is the only input to QuickBin.
QuickBin can satisfy the `mc` binning requirement on its own.
[QuickBin documentation](https://bbmap.org/tools/quickbin) · [QuickBin outputs](output.md#quickbin)

```bash
nextflow run . -profile base,docker --reads '*_R{1,2}.fastq.gz' \
    --mode mc --quickbin
```

#### Bulk assembly

For `--mode bulk`, choose the SPAdes strategy with `--bulk_ass_mode`.

| Value               | SPAdes options                |
| ------------------- | ----------------------------- |
| `careful` (default) | `--cov-cutoff auto --careful` |
| `isolate`           | `--isolate` for isolate reads |
| `meta`              | `--meta` for paired-end reads |

Replace `--mg` in bulk assembly commands with `--bulk_ass_mode meta`.
[SPAdes 3.15.5 options](https://github.com/ablab/spades/blob/v3.15.5/README.md#basicopt)

#### Existing bulk assemblies

Use `--mode bulk --assemblies assemblies.csv` to start from existing
genome assemblies. Give each sample one FASTA or gzip-compressed FASTA.
Sample IDs must be unique and use letters, digits, periods, underscores,
or hyphens, starting with a letter or digit. Resolve relative FASTA paths
from the directory containing the CSV.

```csv
sample,assembly
isolate_01,assemblies/isolate_01.fna
isolate_02,assemblies/isolate_02.fasta.gz
```

```bash
nextflow run . -profile base,docker --mode bulk --assemblies assemblies.csv \
    --outdir results/bulk
```

The imported assemblies run through FCS-adaptor, QUAST without a reference,
and the configured genome quality and annotation tools. Optional FCS-GX
uses the CSV sample IDs to match the TaxID table. The default minimum
contig length after adapter screening is 1,000 bp. Set
`--fcs_adaptor_min_length` to retain shorter contigs. Use `--assemblies`
on its own for input. FASTQ inputs (`--reads` and `--readPaths`) select the
read-processing path.

#### Bulk DNA decontamination

In `bulk` mode, enable `--fcs_gx` to screen each assembly for biological
contamination after FCS-adaptor. FCS-GX is the only optional biological
decontamination tool in bulk mode. Supply the FCS-GX database directory and
a TSV with the columns `sample` and `taxid` for every sample screened.
[Database configuration](configuration/databases.md)

```bash
nextflow run . -profile base,docker --reads '*_R{1,2}.fastq.gz' \
    --mode bulk --fcs_gx --fcs_gx_db /path/to/fcs_gx_db --fcs_gx_taxids bulk_taxids.tsv
```

#### Automatic SAG decontamination

Use `--sag_auto_decontam` on SCGS assemblies in `sc` mode.
After FCS-adaptor, each assembly is classified by Whokaryote's Tiara-integrated
model (`--model T`). A domain is assigned when at least 70% of the assembly's
bases belong to contigs classified in that domain. Contigs below 5,000 bp and
contigs without a prediction count as unclassified. If neither domain reaches
the threshold, the sample is reported as undetermined and continues with its
FCS-adaptor assembly for domain-independent analyses. The automatic mode
selects the domain per sample. Omit `--euk` and `--fungus`.

```bash
nextflow run . -profile base,docker --reads '*_R{1,2}.fastq.gz' \
    --sag_auto_decontam --mdmcleaner --mdmcleaner_db /path/to/mdmcleaner_db \
    --fcs_gx --fcs_gx_db /path/to/fcs_gx_db --fcs_gx_taxids sag_taxids.tsv
```

Both cleaners are off by default. With `--sag_auto_decontam`, enable
`--mdmcleaner` for prokaryotic assemblies, `--fcs_gx` for eukaryotic assemblies,
or both. Samples in a domain with its cleaner disabled continue with their
FCS-adaptor assemblies. Prepare the reference databases with
`--prepare_databases --db_type mdmcleaner,fcs_gx`.
[Database configuration](configuration/databases.md)

When FCS-GX is enabled, supply each eukaryotic SAG's target NCBI TaxID
in a two-column TSV with the header `sample` and `taxid`. The sample ID must
match the SCGS sample ID derived from the reads. Point `--fcs_gx_db` at the
prepared directory containing `all.gxi` and the other FCS-GX database files.
FCS-GX applies the recommended `EXCLUDE`, `TRIM`, and `FIX` actions and
preserves review calls in the report. Classification and decontamination
reports are published per sample under `sag_domain/`, `mdmcleaner/`, and
`fcs_gx/`, with summary tables in MultiQC.
[Whokaryote documentation](https://github.com/LottePronk/whokaryote#using-whokaryote) · [NCBI FCS-GX inputs and database](https://github.com/ncbi/fcs/wiki/FCS-GX-input)

#### MDMcleaner with a known prokaryotic SAG

Enable MDMcleaner for SCGS prokaryotic assemblies in `sc` mode.
Prepare the reference database using
`--prepare_databases --db_type mdmcleaner` and pass the resulting
`mdmcleaner_db/` directory. [Database configuration](configuration/databases.md)

```bash
nextflow run . -profile base,docker --reads '*_R{1,2}.fastq.gz' \
    --mdmcleaner --mdmcleaner_db /path/to/mdmcleaner_db
```

MDMcleaner screens each SAG after FCS-adaptor. SCGS removes contigs flagged
as `delete`, retains contigs flagged for evaluation, and uses the resulting
assembly for downstream QC and annotation. The FASTA files and per-contig
reports are published under `mdmcleaner/<sample_id>/`.

#### Manual review with a known eukaryotic SAG

In `--euk` and `--fungus` mode, FCS-adaptor screens for synthetic sequence.
For biological contaminants, run FCS-GX on the assembly with a reliable target
NCBI TaxID and review its report before applying the proposed changes. For
SAGs with uncertain target taxonomy, review SCGS BlobTools results
(`--nt_db` and `--blob_db`, with optional UniProt evidence) together with GC
content, read coverage, and marker genes. Review organellar sequences and
ambiguous contigs before filtering. Use EukCC with `--eukcc_db` to assess
assembly quality before and after filtering.
[FCS-GX documentation](https://github.com/ncbi/fcs/wiki/FCS-GX-quickstart)
[BlobToolKit paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7144090/)
[EukCC paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7488429/)

Boolean options accept `true` or `false` explicitly (for example,
`--notrim false` or `--run_cooccurrence_checkm false`). A bare flag enables
it; invalid values are rejected.

Note that the pipeline will create the following files in your working directory:

```bash
work            # Directory containing the nextflow working files
results         # Finished results (configurable, see below)
.nextflow_log   # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull gongyh/nf-core-scgs
```

### Reproducibility

It's a good idea to specify a pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [gongyh/nf-core-scgs releases page](https://github.com/gongyh/nf-core-scgs/releases) and find the latest version number - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future.

## Main arguments

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments. Note that multiple profiles can be loaded, for example: `-profile docker` - the order of arguments is important!

If `-profile` is not specified at all the pipeline will be run locally and expects all software to be installed and available on the `PATH`.

- `awsbatch`
  - A generic configuration profile to be used with AWS Batch.
- `conda`
  - A generic configuration profile to be used with [conda](https://conda.io/docs/)
  - Pulls most software from [Bioconda](https://bioconda.github.io/)
- `docker`
  - A generic configuration profile to be used with [Docker](http://docker.com/)
  - Pulls software from dockerhub: [`nfcore/scgs`](http://hub.docker.com/r/nfcore/scgs/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](http://singularity.lbl.gov/)
  - Pulls software from DockerHub
- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters

<!-- nf-core: Document required command line parameters -->

### `--reads`

Use this to specify the location of your input FastQ files. For example:

```bash
--reads 'path/to/data/sample_*_{1,2}.fastq'
```

Please note the following requirements:

1. The path must be enclosed in quotes
2. The path must have at least one `*` wildcard character
3. When using the pipeline with paired end data, the path must use `{1,2}` notation to specify read pairs.

If left unspecified, a default pattern is used: `data/*{1,2}.fastq.gz`

### `--singleEnd`

By default, the pipeline expects paired-end data. If you have single-end data, you need to specify `--singleEnd` on the command line when you launch the pipeline. A normal glob pattern, enclosed in quotation marks, can then be used for `--reads`. For example:

```bash
--singleEnd --reads '*.fastq'
```

It is not possible to run a mixture of single-end and paired-end files in one run.

### `--bulk_abundance`

Supply a merged Sylph `relative_abundance` TSV to report whether the species
recovered by SCGS or MINIMETA are dominant in each bulk sample. This step is
disabled by default. See [bulk species dominance](bulk_species_dominance.md)
for the required taxonomy inputs, thresholds, and examples for both workflows.

## Genome annotation

Both workflows pick the first available annotator for each prokaryotic genome
in the order PGAP, Bakta, Prokka. SCGS annotates the cleaned assembly, or the
bacterial bins that pass the quality filters in `mc` mode. SCGS uses Helixer
when `--helixer_modle_file` is supplied, then MetaEuk when `--metaeuk_db` is
supplied, and otherwise Augustus. Configure the Augustus species model with
`--augustus_species`. MINIMETA annotates the final DAS Tool bins.
KOfam and EggNOG use the selected annotator's proteins when configured.

- **PGAP** requires its annotation and TaxCheck reference data. Prepare both
  with `--prepare_databases --db_type pgap` and pass the resulting `pgap_db/`
  directory as `--pgap_dir`. An existing installation can also be used by
  passing the directory containing `VERSION` and `input-<version>/`.
  Use a container profile to run PGAP. Nextflow uses
  `quay.io/scgs/pgap:2026-06-18.build8602` with reference data from the
  same release. The workflow
  requests draft annotations and writes them under `pgap/<id>/`. [Database preparation](configuration/databases.md#prepare-databases) · [NCBI PGAP installation](https://github.com/ncbi/pgap/wiki/Installation)
- **Bakta** uses the compatible database supplied via `--bakta_db` and writes
  to `bakta/`. The parameter accepts the database directory itself or the
  directory containing the downloaded `db/` or `db-light/`.
- **Prokka** requires no additional database and writes to `prokka/`. Both
  Prokka and Bakta accept a trusted protein FASTA via `--prokka_proteins`.

With `--gtdb` and GTDB-Tk enabled, the workflows use the reported genus as
the starting name for PGAP. The container runs TaxCheck and uses the
high-confidence species name found by ANI for annotation. Genomes without a usable
genus or a high-confidence ANI match go to Bakta when its database is
available and to Prokka otherwise. [NCBI PGAP inputs](https://github.com/ncbi/pgap/wiki/Input-Files)

For explicit starting names, supply `--pgap_organism` for the run or
`--pgap_organisms` for individual genomes. The tab-separated file has the
header `id<TAB>organism`. Use the SCGS sample ID for an unsplit assembly and
the FASTA basename without its extension for a final bin. The lookup order is
the per-ID name, the shared name, and then the GTDB-Tk genus.

## Reference genomes

The pipeline config files come bundled with paths to the illumina iGenomes reference index files. If running with docker or AWS, the configuration is set up to use the [AWS-iGenomes](https://ewels.github.io/AWS-iGenomes/) resource.

### `--genome` (using iGenomes)

There are 31 different species supported in the iGenomes references. To run the pipeline, you must specify which to use with the `--genome` flag.

You can find the keys to specify the genomes in the [iGenomes config file](https://github.com/gongyh/nf-core-scgs/blob/HEAD/conf/igenomes.config). Common genomes that are supported are:

- Human
  - `--genome GRCh37`
- Mouse
  - `--genome GRCm38`
- _Drosophila_
  - `--genome BDGP6`
- _S. cerevisiae_
  - `--genome 'R64-1-1'`

> There are numerous others - check the config file for more.

Note that you can use the same configuration setup to save sets of reference files for your own use, even if they are not part of the iGenomes resource. See the [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for instructions on where to save such a file.

The syntax for this reference configuration is as follows:

<!-- nf-core: Update reference genome example according to what is needed -->

```nextflow
params {
  genomes {
    'GRCh37' {
      fasta   = '<path to the genome fasta file>' // Used if no star index given
    }
    // Any number of additional genomes, key is used with --genome
  }
}
```

<!-- nf-core: Describe reference path flags -->

### `--fasta`

If you prefer, you can specify the full path to your reference genome when you run the pipeline:

```bash
--fasta '[path to Fasta reference]'
```

### `--igenomesIgnore`

Do not load `igenomes.config` when running the pipeline. You may choose this option if you observe clashes between custom parameters and those supplied in `igenomes.config`.

## Job resources

### Automatic resubmission

Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the steps in the pipeline, if the job exits with an error code of `143` (exceeded requested resources) it will automatically resubmit with higher requests (2 x original, then 3 x original). If it still fails after three times then the pipeline is stopped.

### Custom resource requests

Wherever process-specific requirements are set in the pipeline, the default value can be changed by creating a custom config file. See the files hosted at [`nf-core/configs`](https://github.com/nf-core/configs/tree/master/conf) for examples.

If you are likely to be running `nf-core` pipelines regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter (see definition below). You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

If you have any questions or issues please send us a message on [`Slack`](https://nf-core-invite.herokuapp.com/).

## AWS Batch specific parameters

Running the pipeline on AWS Batch requires a couple of specific parameters to be set according to your AWS Batch configuration. Please use the `-awsbatch` profile and then specify all of the following parameters.

### `--awsqueue`

The JobQueue that you intend to use on AWS Batch.

### `--awsregion`

The AWS region to run your job in. Default is set to `eu-west-1` but can be adjusted to your needs.

Please make sure to also set the `-w/--work-dir` and `--outdir` parameters to a S3 storage bucket of your choice - you'll get an error message notifying you if you didn't.

## Other command line parameters

<!-- nf-core: Describe any other command line flags here -->

### `--outdir`

The output directory where the results will be saved.

### `--email`

Set this parameter to your e-mail address to get a summary e-mail with details of the run sent to you when the workflow exits. If set in your user config file (`~/.nextflow/config`) then you don't need to specify this on the command line for every run.

### `-name`

Name for the pipeline run. If not specified, Nextflow will automatically generate a random mnemonic.

This is used in the MultiQC report (if not default) and in the summary HTML / e-mail (always).

**NB:** Single hyphen (core Nextflow option)

### `-resume`

Specify this when restarting a pipeline. Nextflow will used cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously.

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

**NB:** Single hyphen (core Nextflow option)

### `-c`

Specify the path to a specific config file (this is a core NextFlow command).

**NB:** Single hyphen (core Nextflow option)

Note - you can use this to override pipeline defaults.

### `--custom_config_version`

Provide git commit id for custom Institutional configs hosted at `nf-core/configs`. This was implemented for reproducibility purposes. Default is set to `master`.

```bash
## Download and use config file with following git commid id
--custom_config_version d52db660777c4bf36546ddb188ec530c3ada1b96
```

### `--custom_config_base`

If you're running offline, nextflow will not be able to fetch the institutional config files
from the internet. If you don't need them, then this is not a problem. If you do need them,
you should download the files from the repo and tell nextflow where to find them with the
`custom_config_base` option. For example:

```bash
## Download and unzip the config files
cd /path/to/my/configs
wget https://github.com/nf-core/configs/archive/master.zip
unzip master.zip

## Run the pipeline
cd /path/to/my/data
nextflow run /path/to/pipeline/ --custom_config_base /path/to/my/configs/configs-master/
```

> Note that the nf-core/tools helper package has a `download` command to download all required pipeline
> files + singularity containers + institutional configs in one go for you, to make this process easier.

### `--max_memory`

Use to set a top-limit for the default memory requirement for each process.
Should be a string in the format integer-unit. eg. `--max_memory '8.GB'`

### `--max_time`

Use to set a top-limit for the default time requirement for each process.
Should be a string in the format integer-unit. eg. `--max_time '2.h'`

### `--max_cpus`

Use to set a top-limit for the default CPU requirement for each process.
Should be a string in the format integer-unit. eg. `--max_cpus 1`

### `--plaintext_email`

Set to receive plain-text e-mails instead of HTML formatted.

### `--monochrome_logs`

Set to disable colourful command line output and live life in monochrome.

### `--multiqc_config`

Specify a path to a custom MultiQC configuration file.
