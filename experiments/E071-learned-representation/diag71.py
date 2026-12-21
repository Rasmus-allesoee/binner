"""E071: why v0's clusters miss parts of real genomes (offline, no truth, E070's local files).

Usage: python diag71.py CONTIGS DEPTH OUR_BINS OUR_METRICS SB_BINS SB_METRICS OUT_JSON SAMPLE...

Reference genomes are SemiBin2's CheckM2-NC bins in the given samples (E070's run
20261219T050542Z-4405ef); OUR_* is the default's run (20261218T235849Z-71a4db). For each
reference genome, the default bin holding most of its bp is "ours"; the genome is *shared* when
that bin is NC, otherwise a *target* (E070's 87). A target's contigs in our bin are *core*,
the others *missing*. Only contigs >= 1 kb (v0's floor) are used.

1. Depth decomposition (plain `sam` depth, the 8 per-sample columns): per genome, the core's
   length-weighted median depth per sample; samples where it is >= 1 are the genome's
   *present* samples. Each contig's deviation d_s = log1p(depth) - log1p(median) over present
   samples splits into a *level* (mean over present samples) and a *shape* (RMS around it).
   GC deviation is the contig's GC minus the core's length-weighted mean.
2. Neighbourhoods: per sample, the 10 nearest neighbours of every contig among that sample's
   contigs, in several feature spaces. For contigs of reference genomes: the bp-weighted share
   of neighbours in the same genome, and in another reference genome.

Prints a summary and writes OUT_JSON.
"""

from __future__ import annotations

import json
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


def main() -> None:
    contigs, depth_path, our_bins, our_metrics, sb_bins, sb_metrics, out = sys.argv[1:8]
    samples = sys.argv[8:]
    keep = set(samples)

    ids, seqs = [], []
    for name, seq in read_fasta(contigs):
        if len(seq) >= 1000 and name.split(SEP, 1)[0] in keep:
            ids.append(name)
            seqs.append(seq)
    index = {c: i for i, c in enumerate(ids)}
    n = len(ids)
    lengths = np.array([len(s) for s in seqs], dtype=np.float64)
    gc = np.array([(s.count("G") + s.count("C")) / max(1, len(s)) for s in seqs])
    sample_of = np.array([samples.index(c.split(SEP, 1)[0]) for c in ids])
    print(f"{n} contigs >= 1 kb in {samples}", flush=True)

    depth = np.zeros((n, 16))
    with _open_text(depth_path) as handle:
        header = handle.readline().rstrip("\n").split("\t")[1:]
        for line in handle:
            name, rest = line.split("\t", 1)
            i = index.get(name)
            if i is not None:
                depth[i] = np.array(rest.split("\t"), dtype=np.float64)
    plain = depth[:, :8]
    print("depth columns:", header[:8], flush=True)

    ours, sb = read_bins(our_bins), read_bins(sb_bins)
    our_nc = nc_bins(our_metrics, keep)
    sb_nc = nc_bins(sb_metrics, keep)

    # Reference genomes: SemiBin2's NC bins, contigs >= 1 kb.
    genome = np.full(n, -1)
    gnames = sorted(sb_nc)
    gid = {b: g for g, b in enumerate(gnames)}
    for c, b in sb.items():
        i = index.get(c)
        if i is not None and b in gid:
            genome[i] = gid[b]
    kind, core = {}, np.zeros(n, dtype=bool)
    for g, b in enumerate(gnames):
        members = np.flatnonzero(genome == g)
        bp = defaultdict(float)
        for i in members:
            o = ours.get(ids[i])
            if o is not None:
                bp[o] += lengths[i]
        best = max(bp, key=bp.get) if bp else None
        kind[g] = "shared" if best in our_nc and bp[best] > 0.5 * lengths[members].sum() else "target"
        for i in members:
            core[i] = ours.get(ids[i]) == best
    is_target = np.array([genome[i] >= 0 and kind[genome[i]] == "target" for i in range(n)])
    missing = is_target & ~core
    tcore = is_target & core
    shared = np.array([genome[i] >= 0 and kind[genome[i]] == "shared" for i in range(n)])
    print(
        f"reference genomes {len(gnames)}: shared {sum(k == 'shared' for k in kind.values())}, "
        f"targets {sum(k == 'target' for k in kind.values())}; target bp core "
        f"{lengths[tcore].sum() / 1e6:.1f} Mbp, missing {lengths[missing].sum() / 1e6:.1f} Mbp",
        flush=True,
    )

    # 1. Depth decomposition per genome (core of targets; all of shared genomes).
    L = np.log1p(plain)
    level = np.full(n, np.nan)
    shape = np.full(n, np.nan)
    own = np.full(n, np.nan)
    gcdev = np.full(n, np.nan)
    present_n = {}
    for g in range(len(gnames)):
        members = np.flatnonzero(genome == g)
        ref = members[core[members]] if kind[g] == "target" else members
        w = lengths[ref]
        med = np.zeros(8)  # the core's length-weighted median depth per sample
        for s in range(8):
            order = np.argsort(plain[ref, s])
            cw = np.cumsum(w[order])
            med[s] = plain[ref, s][order][np.searchsorted(cw, cw[-1] / 2)]
        present = med >= 1.0
        present_n[g] = int(present.sum())
        dev = L[members][:, present] - np.log1p(med[present])[None, :]
        level[members] = dev.mean(axis=1)
        shape[members] = np.sqrt(((dev - dev.mean(axis=1, keepdims=True)) ** 2).mean(axis=1))
        s_own = sample_of[members[0]]
        own_col = header.index(samples[s_own])
        own[members] = L[members, own_col] - np.log1p(med[own_col])
        gcdev[members] = gc[members] - np.average(gc[ref], weights=w)

    def wshare(mask, cond):
        return float(lengths[mask & cond].sum() / max(1.0, lengths[mask].sum()))

    def wq(x, mask, qs=(0.1, 0.5, 0.9)):
        v, w = x[mask], lengths[mask]
        order = np.argsort(v)
        cw = np.cumsum(w[order]) / w.sum()
        return [round(float(v[order][np.searchsorted(cw, q)]), 3) for q in qs]

    groups = {"missing": missing, "target_core": tcore, "shared": shared}
    decomposition = {}
    for name, m in groups.items():
        decomposition[name] = {
            "bp": int(lengths[m].sum()),
            "own_abs_gt_0.3": wshare(m, np.abs(own) > 0.3),
            "level_abs_gt_0.3": wshare(m, np.abs(level) > 0.3),
            "shape_gt_0.3": wshare(m, shape > 0.3),
            "level_q10_50_90": wq(level, m),
            "shape_q10_50_90": wq(shape, m),
            "gcdev_abs_q50_90": wq(np.abs(gcdev), m, (0.5, 0.9)),
            "corr_level_gcdev": float(np.corrcoef(level[m], gcdev[m])[0, 1]),
            "corr_level_abs_gcdev": float(np.corrcoef(level[m], np.abs(gcdev[m]))[0, 1]),
        }
    pres = [present_n[g] for g in range(len(gnames))]
    print("present samples per genome:", np.bincount(pres, minlength=9).tolist(), flush=True)
    for name, d in decomposition.items():
        print(name, json.dumps(d), flush=True)

    # 2. Neighbourhoods in several feature spaces.
    tnf = np.log(kmer_frequencies(seqs, 4, 1.0))
    z_tnf = standardize(tnf) / np.sqrt(tnf.shape[1])
    l16 = np.log1p(depth)
    z16 = standardize(l16) / np.sqrt(16)
    prof = np.hstack([l16[:, :8] - l16[:, :8].mean(1, keepdims=True),
                      l16[:, 8:] - l16[:, 8:].mean(1, keepdims=True)])  # fmt: skip
    zprof = standardize(prof) / np.sqrt(16)
    lev = standardize(np.stack([l16[:, :8].mean(1), l16[:, 8:].mean(1)], axis=1)) / np.sqrt(2)
    freq = kmer_frequencies(seqs, 4, 0.0)
    sbx = np.hstack([freq, plain])
    sbx = sbx / np.maximum(sbx.sum(axis=0, keepdims=True), 1e-12)
    sbx = sbx / np.maximum(sbx.sum(axis=1, keepdims=True), 1e-12)
    spaces = {
        "v0_w4": np.hstack([z_tnf, 4 * z16]),
        "v0_w2": np.hstack([z_tnf, 2 * z16]),
        "v0_w1": np.hstack([z_tnf, 1 * z16]),
        "tnf_only": z_tnf,
        "depth_only": z16,
        "profile_w4": np.hstack([z_tnf, 4 * zprof]),
        "profile_w4_level1": np.hstack([z_tnf, 4 * zprof, 1 * lev]),
        "profile_w2_level1": np.hstack([z_tnf, 2 * zprof, 1 * lev]),
        "semibin2_input": sbx,
    }
    hood = {}
    for sname, x in spaces.items():
        same = np.zeros(n)
        other = np.zeros(n)
        for s in range(len(samples)):
            idx = np.flatnonzero(sample_of == s)
            nb, _ = knn(x[idx], K, threads=6)
            g_nb = genome[idx][nb]
            g_me = genome[idx][:, None]
            same[idx] = ((g_nb == g_me) & (g_me >= 0)).mean(axis=1)
            other[idx] = ((g_nb != g_me) & (g_nb >= 0)).mean(axis=1)
        hood[sname] = {
            name: {
                "same": round(float(np.average(same[m], weights=lengths[m])), 4),
                "other": round(float(np.average(other[m], weights=lengths[m])), 4),
            }
            for name, m in groups.items()
        }
        print(sname, json.dumps(hood[sname]), flush=True)

    json.dump(
        {
            "samples": samples,
            "contigs": n,
            "genomes": {"shared": sum(k == "shared" for k in kind.values()),
                        "target": sum(k == "target" for k in kind.values())},
            "present_samples_hist": np.bincount(pres, minlength=9).tolist(),
            "decomposition": decomposition,
            "neighbourhood_k10": hood,
        },
        open(out, "w"),
        indent=1,
    )  # fmt: skip


if __name__ == "__main__":
    main()
