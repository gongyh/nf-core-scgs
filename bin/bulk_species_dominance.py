#!/usr/bin/env python3
"""Compare GTDB-Tk candidate species against per-sample bulk abundance rankings."""

import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

BY_BULK_HEADER = ("species", "mag_ids", "bulk_id", "abundance_pct", "rank", "status", "reason")
SUMMARY_HEADER = (
    "species",
    "mag_ids",
    "n_bulk",
    "n_evaluable",
    "n_detected",
    "n_dominant",
    "n_not_detected",
    "n_not_evaluable",
)


def tsv_rows(path, required):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not set(required).issubset(reader.fieldnames):
            raise ValueError(f'{path}: expected TSV columns {", ".join(required)}')
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{path}: duplicate column names")
        for row in reader:
            where = f"{path}:{reader.line_num}"
            if None in row or None in row.values():
                raise ValueError(f"{where}: incorrect number of TSV fields")
            yield where, [row[column].strip() for column in required]


def species_name(clade):
    clade = clade.strip()
    if not clade.startswith("s__"):
        return None
    name = clade[3:].split()
    if len(name) < 2 or "__" in clade[3:]:
        return None
    return "s__" + " ".join(name)


def percentage(value, where):
    try:
        number = Decimal(value)
    except InvalidOperation:
        raise ValueError(f"{where}: expected a numeric percentage in [0, 100]") from None
    if not number.is_finite() or not 0 <= number <= 100:
        raise ValueError(f"{where}: expected a numeric percentage in [0, 100]")
    return number


def load_bulk(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        if len(header) < 2 or header[0] != "clade_name":
            raise ValueError(f"{path}: expected a Sylph merge TSV with clade_name and sample columns on the first line")
        samples = [column.strip() for column in header[1:]]
        if any(not sample for sample in samples) or len(set(samples)) != len(samples):
            raise ValueError(f"{path}: sample names must be non-empty and unique")
        bulk = {sample: {} for sample in samples}
        seen = set()
        for row in reader:
            if not row:
                continue
            where = f"{path}:{reader.line_num}"
            if len(row) != len(header):
                raise ValueError(f"{where}: incorrect number of TSV fields")
            species = species_name(row[0].rsplit("|", 1)[-1])
            if species is None:
                continue
            if species in seen:
                raise ValueError(f"{where}: duplicate species in bulk table: {species}")
            seen.add(species)
            for sample, abundance in zip(samples, row[1:]):
                bulk[sample][species] = percentage(abundance, f"{where} ({sample})")
    return bulk


def load_candidates(directory):
    summaries = sorted(directory.glob("*.summary.tsv"))
    if not summaries:
        if (directory / "no_results.txt").is_file():
            return []
        raise ValueError(f"{directory}: no GTDB-Tk *.summary.tsv found")
    species_mags = defaultdict(list)
    unresolved = []
    seen = set()
    for path in summaries:
        for where, (mag, classification) in tsv_rows(path, ("user_genome", "classification")):
            if not mag or mag in seen:
                raise ValueError(f"{where}: empty or duplicate GTDB-Tk genome ID: {mag!r}")
            seen.add(mag)
            species = species_name(classification.rsplit(";", 1)[-1])
            if species:
                species_mags[species].append(mag)
            else:
                unresolved.append(mag)
    return [(species, ";".join(sorted(mags))) for species, mags in sorted(species_mags.items())] + [
        ("NA", mag) for mag in sorted(unresolved)
    ]


def rank_detected(abundances):
    ranked = {}
    previous = None
    ordered = sorted(abundances.items(), key=lambda item: item[1], reverse=True)
    for index, (species, abundance) in enumerate(ordered, 1):
        if not abundance:
            break
        if abundance != previous:
            rank = index
        ranked[species] = rank
        previous = abundance
    return ranked


def assess(species, abundances, ranks, top_n, minimum):
    if species == "NA":
        return "NA", "NA", "not_evaluable", "mag_species_unassigned"
    if species not in abundances:
        return "NA", "NA", "not_evaluable", "species_not_reported"
    abundance = abundances[species]
    if not abundance:
        return 0, "NA", "not_detected", "explicit_zero"
    rank = ranks[species]
    status = "dominant" if rank <= top_n and abundance >= minimum else "detected_non_dominant"
    return abundance, rank, status, ""


def write_reports(candidates, bulk, top_n, minimum):
    ranks = {sample: rank_detected(abundances) for sample, abundances in bulk.items()}
    samples = sorted(bulk)
    with open("species_by_bulk.tsv", "w", encoding="utf-8", newline="") as per_bulk, open(
        "species_summary.tsv", "w", encoding="utf-8", newline=""
    ) as aggregated:
        details = csv.writer(per_bulk, delimiter="\t", lineterminator="\n")
        summary = csv.writer(aggregated, delimiter="\t", lineterminator="\n")
        details.writerow(BY_BULK_HEADER)
        summary.writerow(SUMMARY_HEADER)
        for species, mags in candidates:
            counts = Counter()
            for sample in samples:
                abundance, rank, status, reason = assess(species, bulk[sample], ranks[sample], top_n, minimum)
                details.writerow((species, mags, sample, abundance, rank, status, reason))
                counts[status] += 1
            summary.writerow(
                (
                    species,
                    mags,
                    len(samples),
                    len(samples) - counts["not_evaluable"],
                    counts["dominant"] + counts["detected_non_dominant"],
                    counts["dominant"],
                    counts["not_detected"],
                    counts["not_evaluable"],
                )
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bulk-abundance", required=True, type=Path, help="Sylph merge relative abundance TSV")
    parser.add_argument("--gtdb-results", required=True, type=Path)
    parser.add_argument("--top-n", type=int, default=10)
    parser.add_argument("--min-abundance-pct", default="1")
    args = parser.parse_args()
    try:
        if args.top_n < 1:
            raise ValueError("--top-n must be at least 1")
        minimum = percentage(args.min_abundance_pct, "--min-abundance-pct")
        bulk = load_bulk(args.bulk_abundance)
        candidates = load_candidates(args.gtdb_results)
        write_reports(candidates, bulk, args.top_n, minimum)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
