"""E065 step 1: how well do depth and composition separate genomes, by contig length?

Two measurements per sample of a multi-split dev site (truth; diagnosis only).

1. *The neighbour oracle.* v0's features (log 4-mer frequencies and log(1 + depth),
   z-scored over the site's contigs at the floor, block-scaled, depth weight 4) for floors
   of 150, 500 and 1,000 bp, and each contig's `K` nearest neighbours in its sample (exact).
   Reported: the share of the 10 nearest that come from the same genome, and what a vote
   with the neighbours' *true* labels would give: each contig under 5 kb takes the majority
   copy of its 10 or 30 nearest.
2. *The genome-model oracle.* Every genome copy gets a perfect model from its own contigs.
   Contigs of at least 5 kb get their true genome and train every model (they are not the
   question, and a genome of a few long contigs would otherwise lose its model). Shorter
   contigs are cross-fitted over five random folds: none is scored by a model that saw it.
   - depth: bp-weighted mean per column; a contig's reads per column (depth x length / 150)
     are negative binomial around the model's, plus 0.05 stray reads. The size is the best
     of a grid on the true assignments, per column kind (plain, per-assembly EM);
   - composition: Markov chains of order 3 to 7 (4-mers to 8-mers) counted on both strands,
     each order backed off to the one below (Dirichlet, `BACKOFF` pseudo-counts).
   Each contig of 150-4,999 bp goes to the copy of its sample with the highest
   log-likelihood. Variants: depth
   columns (plain, EM, both, half of each), chain order (none, 3-7) and the weight of
   composition (`TAUS`).
   Reported: bp-weighted accuracy per length and coverage band, and the oracle's bins
   scored like the harness's headline (NC copies and genomes), for floors of 150, 300, 500
   and 1,000 bp, with the best common rejection margin.

Both bound what a truth-free method can do with these features, each for its kind: the
first for graph clustering, the second for genome models. Neither bounds the other, because
a genome's contigs need not share one depth profile (strains share reads locus by locus).

Usage: python separability.py SITE [--knn-floors 150 500 1000]
Output: separability-<site>.json beside this script.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common65 as C  # noqa: E402

FOLDS = 5
ORDERS = (3, 4, 5, 6, 7)
TOP = ORDERS[-1]
BACKOFF = 8.0
TAUS = (0.25, 0.5, 1.0)
DEPTHS = ("none", "plain", "asm", "both", "half")
SIZES = (2.0, 5.0, 10.0, 20.0, 50.0, 100.0)
FLOORS = (150, 300, 500, 1000)
MARGINS = (0.0, 2.0, 5.0, 10.0)
LONG = 5000  # contigs this long get their true genome and train every fold's model
COV_EDGES = (1.0, 2.0, 3.0, 5.0, 10.0)
COV_NAMES = ("<1x", "1-2x", "2-3x", "3-5x", "5-10x", ">=10x")
K = 30
VOTES = (10, 30)
VOTE_MARGINS = (0.0, 0.2, 0.4, 0.6)


@njit(parallel=True, cache=True)
def count_top(seq, start, stop, model, n_models, order):
    """(order+1)-mer counts on both strands per model, contigs grouped by model."""
    w = order + 1
    size = 4**w
    mask = size - 1
    out = np.zeros((n_models, size), dtype=np.float32)
    by = np.argsort(model)
    first = np.searchsorted(model[by], np.arange(n_models + 1))
    for m in prange(n_models):
        row = out[m]
        for q in range(first[m], first[m + 1]):
            i = by[q]
            code = 0
            rc = 0
            run = 0
            for p in range(start[i], stop[i]):
                b = seq[p]
                if b > 3:
                    run = 0
                    continue
                code = ((code << 2) | b) & mask
                rc = (rc >> 2) | ((3 - b) << (2 * order))
                run += 1
                if run >= w:
                    row[code] += 1
                    row[rc] += 1
    return out


def chains(top: np.ndarray) -> list:
    """Log transition tables per order, (4^(o+1), models) float32, backed off order by order."""
    counts = {TOP: top}
    for o in range(TOP - 1, -1, -1):
        counts[o] = counts[o + 1].reshape(len(top), 4, -1).sum(axis=1)
    prob = np.full((len(top), 4), 0.25)
    out = []
    for o in range(TOP + 1):
        c = counts[o].reshape(len(top), -1, 4).astype(np.float64)
        lower = prob.reshape(len(top), -1, 4)  # p(b | shorter context)
        if o:
            lower = np.tile(lower, (1, 4, 1))  # the new first base of the context is free
        p = (c + BACKOFF * lower) / (c.sum(axis=2, keepdims=True) + BACKOFF)
        prob = p.reshape(len(top), -1)
        if o in ORDERS:
            out.append(np.log(prob).T.astype(np.float32).copy())
    return out


@njit(parallel=True, cache=True)
def score_chain(seq, start, stop, fold, tables, order):
    """Log-likelihood of each contig under every model of its fold's table."""
    n, k = len(start), tables.shape[2]
    w = order + 1
    mask = 4**w - 1
    out = np.zeros((n, k), dtype=np.float32)
    for i in prange(n):
        acc = np.zeros(k, dtype=np.float32)
        t = tables[fold[i]]
        code = 0
        run = 0
        for p in range(start[i], stop[i]):
            b = seq[p]
            if b > 3:
                run = 0
                continue
            code = ((code << 2) | b) & mask
            run += 1
            if run >= w:
                acc += t[code]
        out[i] = acc
    return out


@njit(parallel=True, cache=True)
def score_depth(reads, scale, fold, abund, size, stray):
    """Negative-binomial log-likelihood (terms that vary by model) per contig and model."""
    n, d = reads.shape
    k = abund.shape[1]
    out = np.zeros((n, k), dtype=np.float32)
    for i in prange(n):
        a = abund[fold[i]]
        for j in range(k):
            acc = 0.0
            for c in range(d):
                mu = a[j, c] * scale[i] + stray
                acc += reads[i, c] * np.log(mu) - (reads[i, c] + size) * np.log(mu + size)
            out[i, j] = acc
    return out


def fit_size(reads, scale, abund_own, stray=0.05) -> float:
    """The NB size with the highest likelihood on true assignments."""
    from scipy.special import gammaln

    mu = abund_own * scale[:, None] + stray
    best = None
    for r in SIZES:
        ll = (gammaln(reads + r) - gammaln(r) + r * np.log(r) + reads * np.log(mu)
              - (reads + r) * np.log(mu + r)).sum()  # fmt: skip
        if best is None or ll > best[0]:
            best = (ll, r)
    return best[1]


def standardize(x):
    std = x.std(axis=0)
    std[std == 0] = 1
    return (x - x.mean(axis=0)) / std


@njit(parallel=True, cache=True)
def count4(seq, start, stop, lookup):
    n = len(start)
    out = np.zeros((n, 136), dtype=np.float32)
    for i in prange(n):
        code = 0
        run = 0
        for p in range(start[i], stop[i]):
            b = seq[p]
            if b > 3:
                run = 0
                continue
            code = ((code << 2) | b) & 255
            run += 1
            if run >= 4:
                out[i, lookup[code]] += 1
    return out


@njit(parallel=True, cache=True, fastmath=True)
def nearest(x, k, first, q_block=32, r_block=512):
    """The k nearest other rows (squared Euclidean distance) of every row, nearest first.

    Exact (ties to the lower row). Query and row blocks fit the CPU caches. The first
    `first` columns (depth, the heaviest block) are summed before the rest, and a row is
    dropped as soon as its partial distance exceeds the k-th best so far.
    """
    n, d = x.shape
    out = np.empty((n, k), dtype=np.int32)
    blocks = (n + q_block - 1) // q_block
    for qb in prange(blocks):
        q0, q1 = qb * q_block, min((qb + 1) * q_block, n)
        dist = np.full((q1 - q0, k), np.inf, dtype=np.float32)
        idx = np.full((q1 - q0, k), -1, dtype=np.int32)
        for r0 in range(0, n, r_block):
            r1 = min(r0 + r_block, n)
            for q in range(q0, q1):
                row, dq, iq = x[q], dist[q - q0], idx[q - q0]
                for j in range(r0, r1):
                    acc = np.float32(0)
                    for c in range(first):
                        e = x[j, c] - row[c]
                        acc += e * e
                    if acc >= dq[k - 1] or j == q:
                        continue
                    for c in range(first, d):
                        e = x[j, c] - row[c]
                        acc += e * e
                    if acc >= dq[k - 1]:
                        continue
                    p = k - 1
                    while p > 0 and dq[p - 1] > acc:
                        dq[p], iq[p] = dq[p - 1], iq[p - 1]
                        p -= 1
                    dq[p], iq[p] = acc, j
        out[q0:q1] = idx
    return out


@njit(parallel=True, cache=True)
def vote(near, copy, k):
    """Majority copy among the k nearest neighbours (ties to the nearer) and its vote margin."""
    n = len(near)
    best = np.empty(n, dtype=np.int64)
    margin = np.empty(n, dtype=np.float32)
    for i in prange(n):
        lab = np.empty(k, dtype=np.int64)
        cnt = np.zeros(k, dtype=np.int64)
        m = 0
        for j in range(k):
            c = copy[near[i, j]]
            for t in range(m):
                if lab[t] == c:
                    cnt[t] += 1
                    break
            else:
                lab[m], cnt[m] = c, 1
                m += 1
        top = 0
        for t in range(1, m):
            if cnt[t] > cnt[top]:
                top = t
        second = 0
        for t in range(m):
            if t != top:
                second = max(second, cnt[t])
        best[i], margin[i] = lab[top], (cnt[top] - second) / k
    return best, margin


def features(s: C.Site, kmer4: np.ndarray, use: np.ndarray) -> np.ndarray:
    """v0's features over the rows `use`, the depth block first."""
    tnf = kmer4[use] + 1.0
    tnf = standardize(np.log(tnf / tnf.sum(axis=1, keepdims=True)))
    dep = standardize(np.log1p(s.depth[use]))
    blocks = [4.0 * dep / np.sqrt(dep.shape[1]), tnf / np.sqrt(tnf.shape[1])]
    return np.hstack(blocks).astype(np.float32)


def neighbour_oracle(s: C.Site, kmer4, floors, cov_band):
    """Per floor: same-genome shares, and the votes {name: (rows, predicted copy, margin)}."""
    rows, votes = [], {}
    band = s.band()
    for floor in floors:
        t0 = time.perf_counter()
        use = np.flatnonzero((s.length >= floor) & (s.copy >= 0))
        x = features(s, kmer4, use)
        same = np.zeros(len(use), dtype=np.float32)
        got = {k: (np.full(len(use), -1, dtype=np.int64), np.zeros(len(use), dtype=np.float32))
               for k in VOTES}  # fmt: skip
        for j in range(len(s.sample_names)):
            idx = np.flatnonzero(s.sample[use] == j)
            if len(idx) <= K:
                continue
            copy = s.copy[use[idx]]
            near = nearest(x[idx], K, s.depth.shape[1])
            same[idx] = (copy[near[:, :10]] == copy[:, None]).mean(axis=1)
            for k in VOTES:
                got[k][0][idx], got[k][1][idx] = vote(near, copy, k)
        cb = cov_band[s.copy[use]]
        for b in range(len(C.BANDS)):
            for c in range(len(COV_NAMES)):
                m = (band[use] == b) & (cb == c)
                if m.any():
                    cell = {"floor": floor, "band": C.BAND_NAMES[b], "coverage": COV_NAMES[c]}
                    rows.append(cell | {"contigs": int(m.sum()), "same10": float(same[m].mean())})
        for k in VOTES:
            votes[f"vote{k}@{floor}"] = (floor, use, *got[k])
        print(f"  neighbours from {floor} bp: {time.perf_counter() - t0:.0f} s", flush=True)
    return rows, votes


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("--knn-floors", type=int, nargs="*", default=[150, 500, 1000])
    a = p.parse_args()
    t0 = time.perf_counter()
    s = C.load(a.site)
    cp = C.copies(s)
    cov_band = np.searchsorted(COV_EDGES, cp["coverage"], side="right")
    band = s.band()
    rng = np.random.default_rng(0)
    out: dict = {"site": a.site}
    from binner.features.composition import canonical_index

    kmer4 = count4(s.seq, s.start[:-1], s.start[1:], canonical_index(4)[0])
    out["knn"], votes = neighbour_oracle(s, kmer4, a.knn_floors, cov_band)
    del kmer4
    fold = rng.integers(0, FOLDS, s.n).astype(np.int64)
    half = s.depth.shape[1] // 2
    variants = [("none", o, 1.0) for o in ORDERS] + [(d, None, 0.0) for d in DEPTHS[1:]]
    variants += [(d, o, t) for d in DEPTHS[1:] for o in ORDERS for t in TAUS]
    pred = np.full((len(variants), s.n), -1, dtype=np.int32)  # best copy
    margin = np.zeros((len(variants), s.n), dtype=np.float32)
    sizes = {}
    for k, name in enumerate(s.sample_names):
        t1 = time.perf_counter()
        idx = np.flatnonzero((s.sample == k) & (s.copy >= 0) & (s.length >= 150))
        here, g = np.unique(s.copy[idx], return_inverse=True)
        nk = len(here)
        start, stop = s.start[idx], s.start[idx + 1]
        w = s.length[idx].astype(np.float64)
        # Fold FOLDS holds the long contigs: never left out.
        f = np.where(w >= LONG, FOLDS, fold[idx])
        nf = FOLDS + 1
        top = count_top(s.seq, start, stop, g * nf + f, nk * nf, TOP).reshape(nk, nf, -1)
        total = top.sum(axis=1)
        dsum = np.zeros((nk * nf, 2 * half))
        bsum = np.bincount(g * nf + f, w, nk * nf)
        for c in range(2 * half):
            dsum[:, c] = np.bincount(g * nf + f, w * s.depth[idx, c], nk * nf)
        dsum, bsum = dsum.reshape(nk, nf, -1), bsum.reshape(nk, nf)
        tables = {o: [] for o in ORDERS}
        abund = np.zeros((FOLDS, nk, 2 * half))
        for h in range(FOLDS):
            for o, t in zip(ORDERS, chains(total - top[:, h]), strict=True):
                tables[o].append(t)
            b = bsum.sum(axis=1) - bsum[:, h]
            abund[h] = (dsum.sum(axis=1) - dsum[:, h]) / np.maximum(b, 1)[:, None]
        del top, total
        tables = {o: np.stack(t) for o, t in tables.items()}
        is_long = w >= LONG  # their true genome, with a margin no threshold rejects
        pred[:, idx[is_long]] = here[g[is_long]]
        margin[:, idx[is_long]] = np.inf
        short = ~is_long
        idx, g, f, w = idx[short], g[short], f[short], w[short]
        start, stop = start[short], stop[short]
        scale = w / 150.0
        reads = s.depth[idx].astype(np.float64) * scale[:, None]
        fit = np.flatnonzero(w >= 500)
        fit = rng.choice(fit, min(50_000, len(fit)), replace=False)
        size = [fit_size(reads[fit][:, cols], scale[fit], abund[f[fit], g[fit]][:, cols])
                for cols in (slice(0, half), slice(half, None))]  # fmt: skip
        sizes[name] = size
        for lo in range(0, len(idx), 100_000):
            r = slice(lo, lo + 100_000)
            dl = {}
            for c, name_ in enumerate(("plain", "asm")):
                cols = slice(c * half, (c + 1) * half)
                dl[name_] = score_depth(reads[r][:, cols], scale[r], f[r],
                                        abund[:, :, cols].copy(), size[c], 0.05)  # fmt: skip
            dl["both"] = dl["plain"] + dl["asm"]
            dl["half"] = 0.5 * dl["both"]
            cl = {o: score_chain(s.seq, start[r], stop[r], f[r], tables[o], o) for o in ORDERS}
            for v, (d, o, tau) in enumerate(variants):
                m = dl[d] if o is None else cl[o] if d == "none" else dl[d] + tau * cl[o]
                best = m.argmax(axis=1)
                row = np.arange(len(best))
                top1 = m[row, best].copy()
                if nk > 1:
                    if m is dl.get(d) or m is cl.get(o):
                        m = m.copy()
                    m[row, best] = -np.inf
                    margin[v, idx[r]] = top1 - m.max(axis=1)
                pred[v, idx[r]] = here[best]
        print(f"  {name}: {len(idx)} contigs, {nk} genomes, NB size {size}, "
              f"{time.perf_counter() - t1:.0f} s", flush=True)  # fmt: skip
    out["nb_size"] = sizes
    # Accuracy by length and coverage, per variant.
    known = np.flatnonzero((s.copy >= 0) & (s.length >= 150))
    length = s.length[known].astype(np.float64)
    ok = pred[:, known] == s.copy[known][None, :]
    cell = band[known].astype(np.int64) * len(COV_NAMES) + cov_band[s.copy[known]]
    ncell = len(C.BANDS) * len(COV_NAMES)
    bp = np.bincount(cell, length, ncell)
    acc = np.stack([np.bincount(cell, length * o, ncell) for o in ok])
    label = [f"{d}/{o}/{t}" for d, o, t in variants]
    out["variants"] = label
    out["bp"] = bp.reshape(len(C.BANDS), -1).round().tolist()
    out["correct_bp"] = {v: acc[j].reshape(len(C.BANDS), -1).round().tolist()
                         for j, v in enumerate(label)}  # fmt: skip
    # The oracle's bins, scored as the harness scores copies.
    size, cls = cp["size"], cp["class"]
    best_class = np.full(len(s.genome_names), 3)  # a genome's class is its best copy's
    np.minimum.at(best_class, s.copy_genome, cls)
    out["classes"] = {C.CLASSES[c]: int((best_class == c).sum()) for c in range(4)}
    rows = []

    def score(name, floor, m, use, b):
        n = s.length[use].astype(np.float64)
        tot = np.bincount(b, n, len(size))
        good = np.bincount(b, n * (b == s.copy[use]), len(size))
        nc = (good > 0.9 * size) & (good > 0.95 * tot) & (tot >= C.FLOOR_BP)
        genomes = np.unique(s.copy_genome[nc])
        by_class = np.bincount(best_class[genomes], minlength=4).tolist()
        real = np.unique(s.copy_genome[nc & (cp["covered"] >= 0.9)])
        rows.append({"variant": name, "floor": floor, "margin": m, "nc": len(genomes),
                     "nc_real": len(real), "by_class": by_class})  # fmt: skip

    for j, v in enumerate(label):
        for floor in FLOORS:
            for m in MARGINS:
                use = known[(s.length[known] >= floor) & (margin[j, known] >= m)]
                score(v, floor, m, use, pred[j, use])
    for name, (floor, use, best, share) in votes.items():
        is_long = s.length[use] >= LONG
        best = np.where(is_long, s.copy[use], best)
        hit = np.zeros(ncell)
        cells = band[use].astype(np.int64) * len(COV_NAMES) + cov_band[s.copy[use]]
        hit += np.bincount(cells, s.length[use] * (best == s.copy[use]), ncell)
        out["correct_bp"][name] = hit.reshape(len(C.BANDS), -1).round().tolist()
        for m in VOTE_MARGINS:
            keep = (best >= 0) & (is_long | (share >= m))
            score(name, floor, m, use[keep], best[keep])
    out["oracle"] = rows
    path = C.HERE / f"separability-{a.site}.json"
    path.write_text(json.dumps(out) + "\n")
    print(f"classes (genomes by best copy): {np.bincount(best_class, minlength=4).tolist()}")
    for floor in FLOORS:
        for votes_ in (False, True):
            got = [
                x for x in rows if x["floor"] == floor and x["variant"].startswith("vote") == votes_
            ]
            if got:
                r = max(got, key=lambda x: x["nc"])
                print(f"floor {floor:5d}: best oracle NC {r['nc']} (real {r['nc_real']}) by class "
                      f"{r['by_class']} with {r['variant']}, margin {r['margin']}")  # fmt: skip
    print(f"in {time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    main()
