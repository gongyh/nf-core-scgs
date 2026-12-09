#!/usr/bin/env python3
"""Bin contigs by BlobTools taxonomy and summarize domain-specific quality estimates."""

import argparse
import csv
import re
from collections import defaultdict
from math import isfinite
from pathlib import Path
from urllib.parse import quote

from clean_fcs_adaptor import fasta_records


BIN_COLUMNS = ("sample", "bin", "domain", "superkingdom", "rank", "taxon", "contigs", "bases")
RANKS = ("superkingdom", "phylum", "order", "family", "genus", "species")
DOMAINS = {"Bacteria": "prokaryote", "Archaea": "prokaryote", "Eukaryota": "eukaryote"}


def read_taxonomy(path, ranks):
    with path.open() as table:
        for line in table:
            if line.startswith("# name\t"):
                header = line.rstrip("\n").split("\t")
                break
        else:
            raise ValueError(f"{path}: BlobTools taxonomy header is missing")
        columns = {}
        for rank in ranks:
            for index, column in enumerate(header):
                if column == rank or re.fullmatch(rf"{rank}\.t\.\d+%?s?", column):
                    columns[rank] = index
                    break
            else:
                raise ValueError(f"{path}: BlobTools taxonomy is missing the {rank} column")
        for line in table:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= max(columns.values()):
                raise ValueError(f"{path}: incomplete taxonomy row for {fields[0]}")
            yield fields[0], {rank: fields[index].strip() for rank, index in columns.items()}


def read_genes(path):
    genes = defaultdict(list)
    if path:
        with path.open() as gff:
            for line in gff:
                if line.startswith("##FASTA"):
                    break
                fields = line.rstrip("\n").split("\t")
                if not line.startswith("#") and len(fields) == 9 and fields[2] == "gene":
                    match = re.search(r"(?:^|;)ID=([^;]+)_gene(?:;|$)", fields[8])
                    if match:
                        genes[fields[0]].append(match[1])
    return genes


def read_kos(path):
    assignments = defaultdict(list)
    if path:
        with path.open() as table:
            for fields in csv.reader(table, delimiter="\t"):
                if len(fields) == 2:
                    assignments[fields[0]].append(fields[1])
    return assignments


def assign(args):
    groups = defaultdict(list)
    seen = set()
    for contig, ranks in read_taxonomy(args.taxonomy, {"superkingdom", args.prok_rank, args.euk_rank}):
        if contig in seen:
            raise ValueError(f"{args.taxonomy}: duplicate taxonomy row for {contig}")
        seen.add(contig)
        superkingdom = ranks["superkingdom"]
        domain = DOMAINS.get(superkingdom)
        if domain:
            rank = args.euk_rank if domain == "eukaryote" else args.prok_rank
            taxon = ranks[rank]
            if taxon.lower() not in {"", "no-hit", "undef", "unclassified"}:
                groups[domain, superkingdom, rank, taxon].append(contig)

    # FCS-adaptor retains the original contig headers in the full assembly.
    with args.assembly.open() as assembly:
        records = {}
        for header, sequence in fasta_records(assembly):
            contig_id = header.split(maxsplit=1)[0]
            if contig_id in records:
                raise ValueError(f"{args.assembly}: duplicate FASTA identifier {contig_id}")
            records[contig_id] = header, sequence
    genes = read_genes(args.gff)
    kos = read_kos(args.kos)
    bins = Path("bins")
    bins.mkdir()
    with Path(f"{args.sample}.bins.tsv").open("w", newline="") as manifest, Path(f"{args.sample}.bin.csv").open(
        "w", newline=""
    ) as assignment_file:
        assignments = csv.writer(assignment_file, lineterminator="\n")
        writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
        writer.writerow(BIN_COLUMNS)
        for index, ((domain, superkingdom, rank, taxon), contigs) in enumerate(sorted(groups.items()), start=1):
            bin_id = f"{quote(args.sample, safe='')}__{index:04d}"
            bases = 0
            with (bins / f"{bin_id}.fasta").open("w") as fasta:
                for contig in contigs:
                    if contig not in records:
                        raise ValueError(f"{args.taxonomy}: contig {contig} is missing from {args.assembly}")
                    header, sequence = records[contig]
                    fasta.write(f">{header}\n")
                    for offset in range(0, len(sequence), 80):
                        fasta.write(f"{sequence[offset:offset + 80]}\n")
                    bases += len(sequence)
            writer.writerow((args.sample, bin_id, domain, superkingdom, rank, taxon, len(contigs), bases))
            assignments.writerows((contig, bin_id) for contig in contigs)
            if args.gff:
                bin_genes = [gene for contig in contigs for gene in genes[contig.split("_length_", 1)[0]]]
                (bins / f"{bin_id}.gids").write_text("".join(f"{gene}\n" for gene in bin_genes))
                if args.kos:
                    (bins / f"{bin_id}.ko").write_text(
                        "".join(f"{gene}\t{ko}\n" for gene in bin_genes for ko in kos[gene])
                    )


def quality(completeness, contamination):
    try:
        values = float(completeness), float(contamination)
    except (TypeError, ValueError):
        return None
    return values if all(isfinite(value) for value in values) else None


def summarize():
    prok_quality = {}
    for report in Path("checkm").glob("*.txt"):
        with report.open() as table:
            for row in csv.DictReader(table, delimiter="\t"):
                prok_quality[row["Bin Id"]] = quality(row["Completeness"], row["Contamination"])
    euk_quality = {}
    for report in Path("eukcc").glob("*/eukcc.tsv"):
        with report.open() as table:
            row = next(csv.DictReader(table, delimiter="\t"), {})
            euk_quality[report.parent.name] = quality(row.get("completeness"), row.get("contamination"))

    bins = []
    for manifest in Path("manifests").glob("*.bins.tsv"):
        with manifest.open() as table:
            bins.extend(csv.DictReader(table, delimiter="\t"))
    fields = (*BIN_COLUMNS, "estimator", "completeness", "contamination", "status")
    with Path("bins.tsv").open("w", newline="") as output, Path("passed_prokaryotes.txt").open("w") as passed:
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in sorted(bins, key=lambda row: (row["sample"], row["bin"])):
            bin_id = row["bin"]
            is_prokaryote = row["domain"] == "prokaryote"
            estimates = (prok_quality if is_prokaryote else euk_quality).get(bin_id)
            completeness, contamination = estimates if estimates is not None else ("", "")
            writer.writerow(
                dict(
                    row,
                    estimator="CheckM" if is_prokaryote else "EukCC",
                    completeness=completeness,
                    contamination=contamination,
                    status="estimated" if estimates is not None else "no_estimate",
                )
            )
            if is_prokaryote and estimates is not None and completeness >= 40 and contamination <= 10:
                passed.write(f"{bin_id}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    binning = subcommands.add_parser("assign")
    binning.add_argument("--sample", required=True)
    binning.add_argument("--assembly", type=Path, required=True)
    binning.add_argument("--taxonomy", type=Path, required=True)
    binning.add_argument("--prok-rank", choices=RANKS, required=True)
    binning.add_argument("--euk-rank", choices=RANKS, required=True)
    binning.add_argument("--gff", type=Path)
    binning.add_argument("--kos", type=Path)
    subcommands.add_parser("summarize")
    args = parser.parse_args()
    if args.command == "assign":
        assign(args)
    else:
        summarize()


if __name__ == "__main__":
    main()
