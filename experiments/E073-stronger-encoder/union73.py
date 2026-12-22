"""E073: how many NC genomes the union of several binnings holds (no truth; CheckM2's NC).

Usage: python union73.py CONTIGS_FNA_GZ ARMS_DIR ARM [ARM ...]

Each ARMS_DIR/ARM folder holds a run's `metrics.json` (binbench's CheckM2 rows) and its
`bins.tsv` (contig_id, bin_id). Bins of one sample are matched across arms when they share at
least half of the smaller bin's bp; the matched NC bins of all arms form one genome each. Prints
each arm's NC count, the genomes only it recovers, the union of all arms and of every pair.
A union overstates what a selection can realise: bins near the 90% line cross it by chance.
"""

from __future__ import annotations

import collections
import gzip
import itertools
import json
import re
import sys


def contig_lengths(path):
    lens, name, n = {}, None, 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    lens[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line) - 1
    if name:
        lens[name] = n
    return lens


def sample_of(contig):
    return re.match(r"(D\d+)C", contig).group(1)


def load(root, arm):
    q = {r["bin"]: r for r in json.load(open(f"{root}/{arm}/metrics.json"))["rows"]}
    bins = collections.defaultdict(set)
    for line in open(f"{root}/{arm}/bins.tsv"):
        if line.startswith("contig_id"):
            continue
        c, b = line.split()
        bins[b if "|" in b else f"{b}|{sample_of(c)}"].add(c)
    return {k: v for k, v in bins.items() if k in q and q[k]["nc"]}


def main(contigs, root, arms):
    lens = contig_lengths(contigs)
    nc = {a: load(root, a) for a in arms}
    items = [(a, v, sum(lens[c] for c in v)) for a in arms for v in nc[a].values()]
    parent = list(range(len(items)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    by_contig = collections.defaultdict(list)
    for i, (_, v, _) in enumerate(items):
        for c in v:
            by_contig[c].append(i)
    shared = collections.Counter()
    for c, ii in by_contig.items():
        for i, j in itertools.combinations(sorted(set(ii)), 2):
            shared[(i, j)] += lens[c]
    for (i, j), s in shared.items():
        if s >= 0.5 * min(items[i][2], items[j][2]):
            parent[find(i)] = find(j)
    groups = collections.defaultdict(set)
    for i, (a, _, _) in enumerate(items):
        groups[find(i)].add(a)
    out = {"nc": {a: len(nc[a]) for a in arms}, "union": len(groups),
           "only": {a: sum(g == {a} for g in groups.values()) for a in arms},
           "pairs": {f"{a}+{b}": sum(bool(g & {a, b}) for g in groups.values())
                     for a, b in itertools.combinations(arms, 2)}}  # fmt: skip
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
