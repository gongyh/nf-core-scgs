#!/usr/bin/env python3
"""Extract translated CDS features from a GFF3 annotation."""

import argparse
from collections import defaultdict


CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def read_fasta(path):
    sequences = {}
    name = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            elif line:
                chunks.append(line)
    if name is not None:
        sequences[name] = "".join(chunks).upper()
    return sequences


def parse_attributes(value):
    attributes = {}
    for field in value.split(";"):
        if "=" in field:
            key, item = field.split("=", 1)
            attributes[key] = item
    return attributes


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def translate(sequence):
    sequence = sequence[: len(sequence) - len(sequence) % 3]
    protein = "".join(CODON_TABLE.get(sequence[index:index + 3], "X")
                       for index in range(0, len(sequence), 3))
    return protein.rstrip("*")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    sequences = read_fasta(args.fasta)
    cds_by_transcript = defaultdict(list)
    with open(args.gff) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2].lower() != "cds":
                continue
            attributes = parse_attributes(fields[8])
            parents = attributes.get("Parent") or attributes.get("ID")
            if not parents or fields[0] not in sequences:
                continue
            for parent in parents.split(","):
                cds_by_transcript[(fields[0], parent, fields[6])].append(
                    (int(fields[3]), int(fields[4]), fields[7])
                )

    with open(args.output, "w") as output:
        for index, ((sequence_id, transcript_id, strand), segments) in enumerate(cds_by_transcript.items(), 1):
            segments.sort(key=lambda segment: segment[0], reverse=strand == "-")
            coding_sequence = []
            for start, end, _phase in segments:
                fragment = sequences[sequence_id][start - 1:end]
                coding_sequence.append(reverse_complement(fragment) if strand == "-" else fragment)
            protein = translate("".join(coding_sequence))
            if protein:
                output.write(f">{transcript_id} helixer_gene_{index}\n")
                for offset in range(0, len(protein), 80):
                    output.write(protein[offset:offset + 80] + "\n")


if __name__ == "__main__":
    main()
