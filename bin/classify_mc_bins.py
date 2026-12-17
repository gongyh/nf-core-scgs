#!/usr/bin/env python3
"""Classify binner bins with the SAG Whokaryote domain rule."""

import argparse
import csv
import gzip
import shutil
import subprocess
from pathlib import Path


BIN_SUFFIXES = {".fa", ".fasta", ".fna", ".gz"}


def fasta_records(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt") as handle:
        header = None
        sequence = []
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence)
                header = line[1:].strip()
                sequence = []
            elif header is not None:
                sequence.append(line.strip())
        if header is not None:
            yield header, "".join(sequence)


def bin_name(path):
    name = path.name
    if name.endswith(".gz"):
        name = name[:-3]
    for suffix in (".fasta", ".fa", ".fna"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def bin_files(directory):
    return sorted(
        path
        for path in directory.rglob("*")
        if path.is_file() and (path.suffix in BIN_SUFFIXES or path.name.endswith((".fa.gz", ".fasta.gz", ".fna.gz")))
    )


def write_fasta(path, records):
    with path.open("w") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(f"{sequence[offset:offset + 80]}\n")


def run_whokaryote(fasta, workdir, threads):
    workdir.mkdir(parents=True, exist_ok=True)
    records = list(fasta_records(fasta))
    lengths = {header.split(maxsplit=1)[0]: len(sequence) for header, sequence in records}
    total = sum(lengths.values())
    long_records = [
        (header, sequence)
        for header, sequence in records
        if len(sequence) >= 5000
    ]
    predictions = {}
    if long_records:
        long_fasta = workdir / "contigs5000.fasta"
        write_fasta(long_fasta, long_records)
        gff = workdir / "contigs_genes.gff"
        subprocess.run(
            ["prodigal", "-i", str(long_fasta), "-o", str(gff), "-p", "meta", "-f", "gff", "-q"],
            check=True,
        )
        has_two_genes = False
        genes = {}
        if gff.exists():
            with gff.open() as handle:
                for line in handle:
                    if line.startswith("#"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) >= 3 and fields[2] == "CDS":
                        genes[fields[0]] = genes.get(fields[0], 0) + 1
                        has_two_genes = has_two_genes or genes[fields[0]] > 1
        if has_two_genes:
            output = workdir / "whokaryote"
            output.mkdir()
            subprocess.run(
                [
                    "whokaryote.py",
                    "--contigs",
                    str(fasta),
                    "--gff",
                    str(gff),
                    "--outdir",
                    str(output),
                    "--model",
                    "T",
                    "--threads",
                    str(threads),
                ],
                check=True,
            )
            prediction_file = output / "whokaryote_predictions_T.tsv"
            if prediction_file.exists():
                with prediction_file.open() as handle:
                    for line in handle:
                        fields = line.rstrip("\n").split("\t")
                        if len(fields) >= 2 and fields[0] != "contig":
                            predictions[fields[0]] = fields[1]

    prokaryote = sum(length for contig, length in lengths.items() if predictions.get(contig) == "prokaryote")
    eukaryote = sum(length for contig, length in lengths.items() if predictions.get(contig) == "eukaryote")
    unclassified = total - prokaryote - eukaryote
    raw_domain = "undetermined"
    if total and prokaryote >= 0.7 * total:
        raw_domain = "prokaryote"
    if total and eukaryote >= 0.7 * total:
        raw_domain = "eukaryote"
    return records, raw_domain, prokaryote, eukaryote, unclassified, total


def classify(args):
    args.euk_bins.mkdir(parents=True, exist_ok=True)
    records = []
    with args.prok_assignments.open("w", newline="") as prok_file:
        assignment_writer = csv.writer(prok_file, delimiter="\t", lineterminator="\n")
        for index, source in enumerate(bin_files(args.bins), start=1):
            name = bin_name(source)
            normalized = args.workdir / f"bin_{index:05d}.fasta"
            normalized.parent.mkdir(parents=True, exist_ok=True)
            source_records = list(fasta_records(source))
            write_fasta(normalized, source_records)
            source_records, raw_domain, prokaryote, eukaryote, unclassified, total = run_whokaryote(
                normalized, args.workdir / f"bin_{index:05d}", args.threads
            )
            domain = "eukaryote" if raw_domain == "eukaryote" else "prokaryote"
            records.append(
                (
                    args.method,
                    name,
                    raw_domain,
                    domain,
                    len(source_records),
                    prokaryote,
                    eukaryote,
                    unclassified,
                    total,
                )
            )
            if domain == "eukaryote":
                shutil.copy2(normalized, args.euk_bins / f"{args.method}__{name}.fasta")
            else:
                for header, _sequence in source_records:
                    assignment_writer.writerow((header.split(maxsplit=1)[0], name))

    with args.domain.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "method",
                "bin",
                "raw_domain",
                "domain",
                "contigs",
                "prokaryote_bases",
                "eukaryote_bases",
                "unclassified_bases",
                "total_bases",
            ]
        )
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=Path, required=True)
    parser.add_argument("--method", required=True)
    parser.add_argument("--domain", type=Path, required=True)
    parser.add_argument("--euk-bins", type=Path, required=True)
    parser.add_argument("--prok-assignments", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    args.workdir.mkdir(parents=True, exist_ok=True)
    classify(args)


if __name__ == "__main__":
    main()
