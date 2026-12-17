# gongyh/nf-core-scgs: Changelog

## v2.2.2

### Upgrade from v2.2.1

- Replace `--bulk` with `--mode bulk` and `--split` with `--mode mc`. Single-cell analysis defaults to `--mode sc`.
- Replace `--mg` with `--mode bulk --bulk_ass_mode meta` to use metaSPAdes for bulk assembly.
- Configure at least one binning method for `--mode mc`. The workflow assembles and bins each sample independently. [SCGS modes](docs/usage.md#scgs-modes)
- Assembly is now enabled by default. Pass `--ass false` to skip it. For MINIMETA, also pass `--fasta` with the preassembled contigs. [MINIMETA guide](MINIMETA.md)

### Highlights

- SCGS multi-cell mode adds TaxBin, DCVBin, TaxVAMB, and QuickBin, with separate processing of prokaryotic and eukaryotic bins.
- SCGS and MINIMETA use FCS-adaptor to clean assemblies. They also add genome annotation options and report more module outputs in MultiQC. [Output documentation](docs/output.md)
- MINIMETA adds GTDB-Tk classification for final consensus bins, post-binning reassembly, and coverage and p-value heatmaps for co-occurrence binning.

## v2.0.0 - [July 3, 2023]

DSL2 only version.

## v1.3.0 - [July 3, 2023]

Add a DSL2 implementation.

## v1.2 - [May 22, 2023]

An implementation in Nextflow DSL1 format.

## v1.0 - [Nov 13, 2020]

Initial release of gongyh/nf-core-scgs, created with the [nf-core](http://nf-co.re/) template.
