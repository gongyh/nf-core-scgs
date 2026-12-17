#!/usr/bin/env python3
"""Cluster FASTA bins using skANI ANI edges and retain one representative per cluster."""

import argparse
import csv
import shutil
from collections import defaultdict
from pathlib import Path


class UnionFind:
    def __init__(self, items):
        self.parent = {item: item for item in items}

    def find(self, item):
        parent = self.parent[item]
        if parent != item:
            self.parent[item] = self.find(parent)
        return self.parent[item]

    def union(self, left, right):
        left_root = self.find(left)
        right_root = self.find(right)
        if left_root != right_root:
            self.parent[right_root] = left_root


def fasta_size(path):
    size = 0
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                size += len(line.strip())
    return size


def parse_skani(path, names):
    edges = []
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                fields = line.split()
            if len(fields) < 3:
                continue
            if fields[0].lower() in {"ref_file", "query_file"}:
                continue
            left = Path(fields[0]).name
            right = Path(fields[1]).name
            try:
                ani = float(fields[2])
            except ValueError:
                continue
            if ani <= 1:
                ani *= 100
            if left in names and right in names and left != right and ani >= 95:
                edges.append((left, right, ani))
    return edges


def dereplicate(args):
    bins = {path.name: path for path in sorted(args.bins.glob("*.fasta"))}
    args.representatives.mkdir(parents=True, exist_ok=True)
    uf = UnionFind(bins)
    edges = parse_skani(args.skani, bins)
    for left, right, _ani in edges:
        uf.union(left, right)

    clusters = defaultdict(list)
    for name in bins:
        clusters[uf.find(name)].append(name)

    rows = []
    for index, members in enumerate(sorted(clusters.values(), key=lambda group: sorted(group)), start=1):
        representative = sorted(members, key=lambda name: (-fasta_size(bins[name]), name))[0]
        cluster_id = f"cluster_{index:04d}"
        shutil.copy2(bins[representative], args.representatives / representative)
        for member in sorted(members):
            rows.append((cluster_id, representative, member, fasta_size(bins[member])))

    with args.clusters.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["cluster", "representative", "bin", "bases"])
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=Path, required=True)
    parser.add_argument("--skani", type=Path, required=True)
    parser.add_argument("--clusters", type=Path, required=True)
    parser.add_argument("--representatives", type=Path, required=True)
    args = parser.parse_args()
    dereplicate(args)


if __name__ == "__main__":
    main()
