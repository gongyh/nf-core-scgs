#!/usr/bin/env python3
"""Apply an FCS-adaptor report to the original FASTA and filter the resulting records."""

import argparse
import csv
import re
import sys


def read_actions(report, action_types=None):
    actions = {}
    with open(report, newline="", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            seq_id, length, action, intervals = row[:4]
            if action_types is not None:
                action_types[seq_id] = action if action_types.get(seq_id) != "ACTION_EXCLUDE" else "ACTION_EXCLUDE"
            seq_length = int(length)
            if action == "ACTION_EXCLUDE":
                ranges = [(0, seq_length)]
            elif action == "ACTION_TRIM":
                ranges = []
                for interval in intervals.split(","):
                    match = re.fullmatch(r"\s*(\d+)\.\.(\d+)\s*", interval)
                    if not match:
                        raise ValueError(f"Invalid FCS-adaptor interval for {seq_id}: {interval!r}")
                    start, end = map(int, match.groups())
                    if not 1 <= start <= end <= seq_length:
                        raise ValueError(f"Out-of-bounds FCS-adaptor interval for {seq_id}: {interval!r}")
                    ranges.append((start - 1, end))
            else:
                raise ValueError(f"Unsupported FCS-adaptor action for {seq_id}: {action}")

            expected_length, existing_ranges = actions.setdefault(seq_id, (seq_length, []))
            if expected_length != seq_length:
                raise ValueError(f"Conflicting FCS-adaptor lengths for {seq_id}")
            existing_ranges.extend(ranges)
    return actions


def fasta_records(fasta):
    header = None
    chunks = []
    for line in fasta:
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header = line[1:].strip()
            if not header:
                raise ValueError("FASTA record has no identifier")
            chunks = []
        elif line.strip():
            if header is None:
                raise ValueError("Sequence found before first FASTA header")
            chunks.append("".join(line.split()))
    if header is not None:
        yield header, "".join(chunks)


def clean_fasta(fasta, actions, min_length, spades_headers=False):
    kept = kept_bases = flagged_bases = 0
    for header, sequence in fasta_records(fasta):
        seq_id = header.split(maxsplit=1)[0]
        length, ranges = actions.pop(seq_id, (len(sequence), []))
        if len(sequence) != length:
            raise ValueError(f"FASTA and FCS-adaptor report disagree on the length of {seq_id}")

        # Emit the complement of the union of the contamination intervals.
        start = 0
        for end, next_start in sorted(ranges) + [(length, length)]:
            flagged_bases += max(0, next_start - max(start, end))
            if end - start >= min_length:
                fragment_header = header
                if ranges:
                    fragment_header = f"{seq_id}~{start + 1}..{end}"
                    if spades_headers:
                        base, _, fields = seq_id.partition("_length_")
                        fragment_header = f"{base}_fcs{start + 1}-{end}"
                        if fields:
                            _, separator, metadata = fields.partition("_")
                            fragment_header += f"_length_{end - start}{separator}{metadata}"
                print(f">{fragment_header}")
                for offset in range(start, end, 80):
                    print(sequence[offset : min(offset + 80, end)])
                kept += 1
                kept_bases += end - start
            start = max(start, next_start)

    if actions:
        missing_id = next(iter(actions))
        raise ValueError(f"FCS-adaptor report refers to a contig absent from the FASTA: {missing_id}")
    if not kept:
        raise ValueError(f"No contigs at least {min_length} bp remain after FCS-adaptor cleaning")
    return flagged_bases, kept, kept_bases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", help="FCS-adaptor TSV report")
    parser.add_argument("min_length", type=int, help="Minimum length after cleanup")
    parser.add_argument("--spades-headers", action="store_true", help="Preserve SPAdes metadata on fragments")
    parser.add_argument("--multiqc-sample", help="Write a MultiQC table for this sample")
    args = parser.parse_args()
    if args.min_length < 1:
        parser.error("min_length must be a positive integer")
    try:
        action_types = {}
        actions = read_actions(args.report, action_types)
        metrics = clean_fasta(sys.stdin, actions, args.min_length, args.spades_headers)
        if args.multiqc_sample:
            with open("scgs_fcs_adaptor_mqc.tsv", "w", newline="", encoding="utf-8") as report:
                report.write("# id: scgs_fcs_adaptor\n# section_name: FCS-adaptor Screening\n# plot_type: table\n")
                report.write("# pconfig:\n#   id: scgs_fcs_adaptor_table\n")
                writer = csv.writer(report, delimiter="\t", quoting=csv.QUOTE_NONNUMERIC)
                writer.writerow((
                    "Sample",
                    "Contigs with trim calls",
                    "Contigs with exclude calls",
                    "Bases flagged (bp)",
                    "Retained fragments",
                    "Retained bases (bp)",
                ))
                writer.writerow((
                    args.multiqc_sample,
                    list(action_types.values()).count("ACTION_TRIM"),
                    list(action_types.values()).count("ACTION_EXCLUDE"),
                    *metrics,
                ))
    except ValueError as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
