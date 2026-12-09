# Bulk Species Dominance Module

SCGS and MINIMETA can compare candidate MAG species from GTDB-Tk with a
precomputed bulk shotgun metagenome species abundance table. The optional step
does not take bulk reads or perform taxonomic profiling.

Pass the wide TSV from `sylph-tax merge` directly. The first column is
`clade_name`, followed by one column per bulk sample. A single sample column
is also supported. Generate the matrix using taxonomic relative abundance:

```bash
sylph-tax merge *.sylphmpa --column relative_abundance -o bulk_merged.tsv
```

Include the complete reported profile, not just species recovered from
mini-meta. Only lineages ending in a named `s__` rank contribute to ranking;
higher ranks, strain rows, and unnamed species ranks are ignored. Use the same
GTDB release on both sides. The module does not translate taxonomies.

Values must be relative abundance percentages from 0 to 100 (`1.5` means
1.5%). The first line is the TSV header; no unit declaration is needed.
Do not pass absolute counts or 0-1 fractions. Percentages are not rescaled
or renormalized, even when the named species in a sample sum to less than 100%.

## Enable the comparison

Both workflows require `--gtdb` and enabled GTDB-Tk (`--gtdbtk true`, the
default). SCGS also requires `--mode mc` and its contig taxonomy inputs
(`--blastn`, `--nt_db`, `--blob`, and `--blob_db`). Supply `--eukcc_db` if
TaxBin detects eukaryotic bins. SCGS uses the prokaryotic bins that pass
CheckM quality filtering. MINIMETA uses the final DAS Tool bins.

```bash
# SCGS: mini-meta reads for one sample
nextflow run . -profile docker --reads '/path/to/mini_R{1,2}.fastq.gz' \
    --mode mc --nt_db /path/to/nt_db --blob_db /path/to/nodesDB.txt \
    --gtdb /path/to/gtdb --bulk_abundance /path/to/bulk_merged.tsv

# MINIMETA: mini-meta reads for joint assembly and binning
nextflow run . -profile docker --minimeta --reads '/path/to/mini/*_R{1,2}.fastq.gz' \
    --gtdb /path/to/gtdb --bulk_abundance /path/to/bulk_merged.tsv
```

Omit `--bulk_abundance` to skip the step. A species must rank within the first
`--bulk_top_n` positions (default 10) and meet `--bulk_min_abundance_pct` (default
1.0%). Ties share the best rank (`1, 2, 2, 4`), and zeros are not ranked.

## Results and resources

Reports are published under `bulk_species_dominance/` in `--outdir`. If
MINIMETA produces no final bins, the comparison does not run.

- `species_by_bulk.tsv`: MAG IDs, abundance, rank, status and reason for each
  candidate species and bulk sample. An explicit zero is reported as 0% and
  `not_detected`; a species with no row in the matrix or a MAG not assigned to
  species is `not_evaluable`.
- `species_summary.tsv`: counts of total, evaluable, detected, and dominant
  bulk samples. Each species is counted once per sample regardless of the
  number of MAGs assigned to it. Unassigned MAGs present in the GTDB-Tk
  summaries are listed separately.

The task requests 1 CPU, 2 GB of memory, and 1 hour by default. It uses pinned
Python 3.11.5 via the Conda or container profiles and adds its Python version
to the pipeline software versions. Without an environment profile, `python3`
must be on `PATH`. To adjust resources for a large matrix, use the Nextflow
process selector `withName: BULK_SPECIES_DOMINANCE`.

Dominance refers to a species within the supplied profile, not to a particular
strain or to measured activity. Use comparable, quality-controlled bulk
profiles because the module cannot recover taxa omitted during profiling.
