---
title: Output and results
---

# gongyh/nf-core-scgs: Output

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

<!-- nf-core: Write this documentation describing your workflow's output -->

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/)
and processes data using the following steps:

- [FastQC](#fastqc) - read quality control
- [FCS-adaptor](#fcs-adaptor) - assembly adaptor and vector removal
- [TaxBin](#taxbin) - taxonomic binning and per-bin quality in SCGS `mc` mode
- [TaxVAMB](#taxvamb) - optional binning using sequence and taxonomy in SCGS `mc` mode
- [DCVBin](#dcvbin) - optional sequence-based binning in SCGS `mc` mode
- [QuickBin](#quickbin) - optional flat-mode binning in SCGS `mc` mode
- [SCGS mc domain split and integration](#scgs-mc-domain-split-and-integration) - domain-aware eukaryotic dereplication and prokaryotic consensus bins
- [MultiQC](#multiqc) - aggregate report, describing results of the whole pipeline
- [AI-ready structured output](#ai-ready-structured-output) - JSON manifest and typed Parquet tables

## AI-ready structured output

The optional `structured/` export sits under the Nextflow output directory. Start with `structured/manifest.json` to locate published artifacts and available Parquet tables. The export includes the manifest schema and the Parquet column definitions. For setup, table availability, and a Python reader example, see the [AI-ready pipeline contract](pipeline_contract.md).

## TaxBin

When TaxBin runs in SCGS `mc` mode, `taxbin/bins.tsv` contains one row per bin across all
samples, including its domain, taxonomy, contig count, total bases, estimator,
completeness and contamination. Bins without an estimate have blank quality
values and the status `no_estimate`. Contigs with an unassigned binning rank or
a superkingdom outside Bacteria, Archaea and Eukaryota are left unbinned.

- `taxbin/samples/<sample>/` contains bin FASTAs, the sample manifest and
  contig-to-bin assignments. The bin ID appears in both the manifest and the FASTA filename.
- `taxbin/checkm/` and `taxbin/eukcc/` contain the original quality reports
  when available. EukCC estimates require `--eukcc_db`.
- The TaxBin Quality table in MultiQC summarizes the estimates. Prokaryotic
  bins with completeness ≥40% and contamination ≤10% feed the downstream
  prokaryotic annotation and GTDB-Tk steps.

## TaxVAMB

With `--mode mc --metabuli_db`, SCGS writes TaxVAMB bin FASTAs, contig-to-bin
assignments and clustering statistics to `binning/taxvamb/<sample>/`. The
sample status is reported in `status.tsv` and MultiQC. TaxVAMB skips samples
with fewer than two eligible contigs or without any assigned taxonomy among
eligible contigs.

## DCVBin

With `--mode mc --DNABERTS_dir`, SCGS writes each sample's DCVBin FASTAs
and contig-to-bin assignments under `dcvbin/<sample>/`. DCVBin and TaxBin
publish separate bin sets. The DCVBin table in MultiQC reports each sample's
bin and assigned-contig counts. Samples without contigs at least 2,000 bp
are skipped by DCVBin.

## QuickBin

With `--mode mc --quickbin`, SCGS writes each sample's results under
`binning/quickbin/<sample>/`. The `bins/` directory contains the bin FASTAs,
and `scaffolds2bin.tsv` maps each binned contig ID to its bin ID. The
QuickBin Binning table in MultiQC reports bin and binned-contig counts
for each sample, including samples with zero bins.

## SCGS mc domain split and integration

When SCGS runs in `mc` mode, bins from each available binner are classified
with the same Whokaryote and Tiara-integrated rule used by
`--sag_auto_decontam`. A bin is eukaryotic when eukaryotic predictions cover
at least 70% of its bases. Bins in every other category are treated as
prokaryotic for integration.

- `binning/mc_domain/<sample>/` contains `domains.tsv`, the split eukaryotic
  bins, and the prokaryotic assignment tables.
- `binning/mc_eukaryotic/<sample>/` contains skANI results and one
  representative per 95% ANI cluster.
- `binning/mc_das_tool/<sample>/` contains the DAS Tool consensus bins built
  from the prokaryotic assignments of the available binners.

The consensus prokaryotic bins feed the downstream GTDB-Tk and prokaryotic
annotation steps in `mc` mode.

## Bulk species dominance

When `--bulk_abundance` is supplied, `bulk_species_dominance/` contains
`species_by_bulk.tsv` (per-sample abundance, rank and status) and
`species_summary.tsv` (counts across bulk samples). See the
[dominance guide](bulk_species_dominance.md) for how zeros and unreported
species are interpreted.

## FastQC

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your reads. It provides information about the quality score distribution across your reads, the per base sequence content (%T/A/G/C). You get information about adapter contamination and other overrepresented sequences.

For further reading and documentation see the [FastQC help](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

> **NB:** The FastQC plots displayed in the MultiQC report shows _untrimmed_ reads. They may contain adapter sequence and potentially regions with low quality. To see how your reads look after trimming, look at the FastQC reports in the `trim_galore` directory.

**Output directory: `results/fastqc`**

- `sample_fastqc.html`
  - FastQC report, containing quality metrics for your untrimmed raw fastq files
- `zips/sample_fastqc.zip`
  - zip file containing the FastQC report, tab-delimited data file and plot images

## FCS-adaptor

`results/fcs_adaptor/` contains the cleaned FASTA, the original adaptor
report and the screening logs. SCGS groups results by sample and by assembly
stage (`spades`, `pasa`, or `imported`). The publication index records the
sample ID and original FASTA URI for each imported assembly. MINIMETA writes
its joint or imported assembly results directly to `fcs_adaptor/`.

## MultiQC

[MultiQC](http://multiqc.info) is a visualisation tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in within the report data directory.

The pipeline has special steps which allow the software versions used to be reported in the MultiQC output for future traceability.
Analysis modules produce the MultiQC inputs alongside their analysis results.

When the corresponding analyses run, the report includes FCS-adaptor screening,
bulk species dominance, and genome annotation counts. SCGS also reports
MDMcleaner removals and review categories, EukCC estimates, TaxBin quality,
GraphBin assignments, and summaries of optional analyses. MINIMETA includes
DAS Tool consensus bin sizes, post-binning reassembly statistics, and the
dimensions of its contig feature matrix.

In the FCS-adaptor table, flagged bases are the union of reported adaptor
intervals. Retained fragments and bases reflect the minimum contig length.
In the MDMcleaner table, the removed fraction uses the assembly after
FCS-adaptor screening as its denominator.

**Output directory `results/MultiQC`**

- `Project_multiqc_report.html`
  - MultiQC report - a standalone HTML file that can be viewed in your web browser
- `Project_multiqc_data/`
  - Directory containing parsed statistics from the different tools used in the pipeline

For more information about how to use MultiQC reports, see <http://multiqc.info>
