"""E067: assembly-graph propagation of bins to unbinned contigs, offline (truth only to score).

The assembly graph is not an input: MEGAHIT's contigs overlap their graph neighbours exactly
at their ends (E066: median 121 bp), so exact end overlaps of at least 31 bp between contigs
of one sample (`binner.link`'s exact overlap scan) stand in for its edges.

Propagation (truth-free): an unbinned contig joins a bin when every binned neighbour it has
in its own sample is in that one bin, and at least `--min-votes` neighbours are; this repeats
for `--rounds` rounds, so bins can spread along chains of short contigs. Neighbours with more
than `--max-degree` edges (repeats) do not vote.

Reports (truth): edge precision by the shorter contig's length, the bp added and their
precision, and writes the new binning for gains66/losses67.

Usage: python graph67.py CONTIGS SEPARATOR TRUTH BINS OUT_BINS [--rounds R] [--min-votes V]
       [--max-degree D] [--threads T] [--edges-cache NPZ]
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from binner import link
from binner.io import read_bins


def edges(contigs: link.Contigs, threads: int) -> np.ndarray:
    link.set_num_threads(threads)
    seq, start = contigs.seq, contigs.start
    key, forward, valid = link._end_kmers(seq, start)
    entry = np.flatnonzero(valid)
    entry = entry[np.argsort(key[entry], kind="stable")]
    keys = key[entry]
    bits = link._filter_bits(keys)
    words = link._build_filter(keys, bits)
    pairs = link._overlaps(seq, start, keys, entry, forward, words, bits, link.K)
    same = contigs.sample[pairs[:, 0]] == contigs.sample[pairs[:, 1]]
    e = pairs[same][:, :2]
    e = np.sort(e, axis=1)
    e = e[e[:, 0] != e[:, 1]]
    return np.unique(e, axis=0)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("contigs")
    ap.add_argument("separator")
    ap.add_argument("truth")
    ap.add_argument("bins")
    ap.add_argument("out")
    ap.add_argument("--rounds", type=int, default=10)
    ap.add_argument("--min-votes", type=int, default=1)
    ap.add_argument("--max-degree", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--edges-cache")
    a = ap.parse_args()

    contigs = link.read_contigs(a.contigs, a.separator)
    names = contigs.names
    n = len(names)
    length = contigs.length
    if a.edges_cache and Path(a.edges_cache).exists():
        e = np.load(a.edges_cache)["e"]
    else:
        e = edges(contigs, a.threads)
        if a.edges_cache:
            np.savez_compressed(a.edges_cache, e=e)
    deg = np.bincount(e.ravel(), minlength=n)

    genome = {}
    with open(a.truth) as fh:
        fh.readline()
        for line in fh:
            c, g, _ = line.rstrip("\n").split("\t")
            genome[c] = g
    gid = np.array([genome.get(c, "") for c in names], dtype=object)

    # edge precision (both ends labelled), by the shorter contig's length
    stats = {"contigs": n, "edges_within_sample": int(len(e)),
             "median_degree": float(np.median(deg)), "contigs_with_an_edge": int((deg > 0).sum())}  # fmt: skip
    lab = (gid[e[:, 0]] != "") & (gid[e[:, 1]] != "")
    short = np.minimum(length[e[:, 0]], length[e[:, 1]])
    prec = {}
    for lo, hi in ((0, 300), (300, 500), (500, 1000), (1000, 2500), (2500, 10**9)):
        m = lab & (short >= lo) & (short < hi)
        same = gid[e[m, 0]] == gid[e[m, 1]]
        prec[f"{lo}-{hi}"] = {"edges": int(m.sum()), "same_genome": round(float(same.mean()), 4) if m.any() else None}
    stats["edge_precision_by_shorter_contig"] = prec

    bins = read_bins(a.bins)
    code = {}
    b = np.full(n, -1, dtype=np.int64)
    for i, c in enumerate(names):
        if c in bins:
            b[i] = code.setdefault(bins[c], len(code))
    bin_names = {v: k for k, v in code.items()}
    adj_first = np.zeros(n + 1, dtype=np.int64)
    np.add.at(adj_first, e[:, 0] + 1, 1)
    np.add.at(adj_first, e[:, 1] + 1, 1)
    adj_first = np.cumsum(adj_first)
    fill = adj_first[:-1].copy()
    adj = np.empty(2 * len(e), dtype=np.int64)
    for x, y in e:
        adj[fill[x]] = y
        fill[x] += 1
        adj[fill[y]] = x
        fill[y] += 1

    added = np.zeros(n, dtype=bool)
    for r in range(a.rounds):
        new = {}
        for u in np.flatnonzero((b < 0) & (deg > 0)):
            votes = Counter()
            for v in adj[adj_first[u]:adj_first[u + 1]]:
                if b[v] >= 0 and deg[v] <= a.max_degree:
                    votes[int(b[v])] += 1
            if len(votes) == 1:
                (k, cnt), = votes.items()
                if cnt >= a.min_votes:
                    new[u] = k
        if not new:
            break
        for u, k in new.items():
            b[u] = k
            added[u] = True
        stats[f"round_{r + 1}_added"] = len(new)

    # precision of the added bp: the bin's majority genome (by bp, before propagation)
    major = {}
    tot = Counter()
    for i in np.flatnonzero((b >= 0) & ~added):
        if gid[i]:
            tot[(int(b[i]), gid[i])] += int(length[i])
    for (k, g), x in tot.items():
        if x > major.get(k, ("", 0))[1]:
            major[k] = (g, x)
    ok = bad = unl = 0
    by_len = Counter()
    for i in np.flatnonzero(added):
        g = gid[i]
        cls = "<500" if length[i] < 500 else "500-999" if length[i] < 1000 else ">=1k"
        if not g:
            unl += int(length[i])
            by_len[(cls, "unlabelled")] += int(length[i])
        elif major.get(int(b[i]), ("", 0))[0] == g:
            ok += int(length[i])
            by_len[(cls, "right")] += int(length[i])
        else:
            bad += int(length[i])
            by_len[(cls, "wrong")] += int(length[i])
    stats["added_contigs"] = int(added.sum())
    stats["added_bp"] = int(length[added].sum())
    stats["added_bp_right_wrong_unlabelled"] = [ok, bad, unl]
    stats["added_precision_labelled"] = round(ok / max(1, ok + bad), 4)
    stats["added_bp_by_length"] = {f"{c} {k}": v for (c, k), v in sorted(by_len.items())}
    with open(a.out, "w") as fh:
        fh.write("contig_id\tbin_id\n")
        for i in np.flatnonzero(b >= 0):
            fh.write(f"{names[i]}\t{bin_names[int(b[i])]}\n")
    print(json.dumps(stats, indent=1))
    Path(a.out + ".json").write_text(json.dumps(stats, indent=1) + "\n")


if __name__ == "__main__":
    sys.exit(main())
