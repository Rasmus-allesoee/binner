"""E071: more feature spaces for diag71's neighbourhood test (offline, no truth).

Usage: python diag71b.py CONTIGS DEPTH OUR_BINS OUR_METRICS SB_BINS SB_METRICS CACHE OUT_JSON SAMPLE...

The same reference genomes and groups as diag71.py (SemiBin2's NC bins; *missing*, *target
core* and *shared* contigs >= 1 kb). CACHE (an .npz) keeps the parsed inputs for reruns.
Spaces: v0's with lower depth weights; *own/other*, in which each sample's graph weights its
own two depth columns (plain and EM) by `own` and the other samples' 14 by `other` (each
column z-scored as in v0); and parts of SemiBin2's input (raw 4-mer frequencies and plain
depth, each column divided by its sum, each row by its sum).
"""

from __future__ import annotations

import json
import os
import sys
from collections import defaultdict

import numpy as np

from binner.cluster import standardize
from binner.features.composition import kmer_frequencies
from binner.graph import knn
from binner.io import _open_text, read_bins, read_fasta

SEP = "C"
K = 10


def nc_bins(metrics_path: str, samples: set[str]) -> set[str]:
    rows = json.load(open(metrics_path))["rows"]
    return {r["bin"].split("|")[0] for r in rows if r["nc"] and r["sample"] in samples}


def load(contigs, depth_path, our_bins, our_metrics, sb_bins, sb_metrics, samples):
    keep = set(samples)
    ids, seqs = [], []
    for name, seq in read_fasta(contigs):
        if len(seq) >= 1000 and name.split(SEP, 1)[0] in keep:
            ids.append(name)
            seqs.append(seq)
    index = {c: i for i, c in enumerate(ids)}
    n = len(ids)
    lengths = np.array([len(s) for s in seqs], dtype=np.float64)
    sample_of = np.array([samples.index(c.split(SEP, 1)[0]) for c in ids])
    depth = np.zeros((n, 16))
    with _open_text(depth_path) as handle:
        header = handle.readline().rstrip("\n").split("\t")[1:]
        for line in handle:
            name, rest = line.split("\t", 1)
            i = index.get(name)
            if i is not None:
                depth[i] = np.array(rest.split("\t"), dtype=np.float64)
    own_cols = np.array([[header.index(s), header.index(f"{s}_asm_em")] for s in samples])
    ours, sb = read_bins(our_bins), read_bins(sb_bins)
    our_nc, sb_nc = nc_bins(our_metrics, keep), nc_bins(sb_metrics, keep)
    gnames = sorted(sb_nc)
    gid = {b: g for g, b in enumerate(gnames)}
    genome = np.full(n, -1)
    for c, b in sb.items():
        i = index.get(c)
        if i is not None and b in gid:
            genome[i] = gid[b]
    group = np.zeros(n, dtype=np.int8)  # 0 none, 1 missing, 2 target core, 3 shared
    for g in range(len(gnames)):
        members = np.flatnonzero(genome == g)
        bp = defaultdict(float)
        for i in members:
            o = ours.get(ids[i])
            if o is not None:
                bp[o] += lengths[i]
        best = max(bp, key=bp.get) if bp else None
        shared = best in our_nc and bp[best] > 0.5 * lengths[members].sum()
        for i in members:
            group[i] = 3 if shared else (2 if ours.get(ids[i]) == best else 1)
    return {
        "lengths": lengths,
        "sample_of": sample_of,
        "depth": depth,
        "own_cols": own_cols,
        "genome": genome,
        "group": group,
        "tnf_log": np.log(kmer_frequencies(seqs, 4, 1.0)),
        "tnf_freq": kmer_frequencies(seqs, 4, 0.0),
    }


def main() -> None:
    contigs, depth_path, our_bins, our_metrics, sb_bins, sb_metrics, cache, out = sys.argv[1:9]
    samples = sys.argv[9:]
    if os.path.exists(cache):
        d = dict(np.load(cache))
    else:
        d = load(contigs, depth_path, our_bins, our_metrics, sb_bins, sb_metrics, samples)
        np.savez(cache, **d)
    lengths, sample_of, genome, group = d["lengths"], d["sample_of"], d["genome"], d["group"]
    groups = {"missing": group == 1, "target_core": group == 2, "shared": group == 3}
    z_tnf = standardize(d["tnf_log"]) / np.sqrt(136)
    z16 = standardize(np.log1p(d["depth"])) / np.sqrt(16)
    plain = d["depth"][:, :8]

    def sb_norm(x):
        x = x / np.maximum(x.sum(axis=0, keepdims=True), 1e-12)
        return x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12)

    def own_other(own, other):
        def make(s):
            w = np.full(16, float(other))
            w[d["own_cols"][s]] = own
            return np.hstack([z_tnf, z16 * w])

        return make

    spaces = {
        "v0_w0.5": lambda s: np.hstack([z_tnf, 0.5 * z16]),
        "v0_w0.7": lambda s: np.hstack([z_tnf, 0.7 * z16]),
        "own2_other1": own_other(2, 1),
        "own2_other0.5": own_other(2, 0.5),
        "own1_other0.5": own_other(1, 0.5),
        "own2_other0.25": own_other(2, 0.25),
        "own1_other0": own_other(1, 0),
        "own2_other0": own_other(2, 0),
        "sb_kmer_only": lambda s: sb_norm(d["tnf_freq"]),
        "sb_kmer_plus_v0depth_w1": lambda s: np.hstack(
            [standardize(sb_norm(d["tnf_freq"])) / np.sqrt(136), 1 * z16]
        ),
    }
    hood = {}
    for name, make in spaces.items():
        same, other = np.zeros(len(lengths)), np.zeros(len(lengths))
        for s in range(len(samples)):
            idx = np.flatnonzero(sample_of == s)
            x = make(s)[idx]
            nb, _ = knn(x, K, threads=6)
            g_nb, g_me = genome[idx][nb], genome[idx][:, None]
            same[idx] = ((g_nb == g_me) & (g_me >= 0)).mean(axis=1)
            other[idx] = ((g_nb != g_me) & (g_nb >= 0)).mean(axis=1)
        hood[name] = {
            g: {
                "same": round(float(np.average(same[m], weights=lengths[m])), 4),
                "other": round(float(np.average(other[m], weights=lengths[m])), 4),
            }
            for g, m in groups.items()
        }
        print(name, json.dumps(hood[name]), flush=True)
    json.dump({"samples": samples, "neighbourhood_k10": hood}, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
