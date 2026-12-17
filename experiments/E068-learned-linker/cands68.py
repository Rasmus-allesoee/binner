"""E068 steps 1-2: the tolerant linker's candidate overlaps, labelled by truth and featurised.

Candidates are the overlaps `binner.link`'s tolerant search finds at a generous tolerance
`--eps` (default 0.16, about A = 16 on Oral's real assembly): seeds near contig ends, banded
verification, edits within HANG bases of an end not counted (D046). A walk that stays within
a smaller budget is the same walk, so the default's overlaps (A = 8) are a subset: an overlap
with `edits <= int(eps * n)` is one the default finds.

Each overlap is re-walked to record where its edits fall, and every cross-sample overlap gets
truth-free features (module constant FEATURES) and, for diagnosis and scoring only, a truth
class: 1 both contigs labelled with one genome, 0 two genomes, -1 unknown (E066's labels).

Outputs (NPZ, beside OUT's name):
- OUT: `rows` (q, t, offset, strand, length, edits as the search reports them, every
  overlap, same-sample ones too: they vote in the ambiguity test) and `pairs` (the same
  overlaps oriented as `binner.link._link_tolerant` does: (container, contained) for
  containments), `cross` (bool per row), and per contig `sample`, `length`, `genome`;
- OUT with `-features`: for the cross-sample rows, `X` (float32), `names`, `y`, `group` (the
  genome of the first labelled contig, for grouped folds; -1 if neither is labelled).

Usage: python cands68.py CONTIGS DEPTH LABELS_DIR OUT [--eps 0.16] [--q10 Q] [--threads 4]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit, prange, set_num_threads

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))

import diagnose as D  # noqa: E402

from binner import link as L  # noqa: E402
from binner.io import read_depth  # noqa: E402

CLUSTER, WINDOW, EDGE, READ = 20, 50, 50, 150
DETAIL = ("n", "counted", "subs", "indels", "indel_bp", "in_hang", "clusters", "max50",
          "first50", "last50", "longest_exact")  # fmt: skip
FEATURES = (
    # alignment
    "log_n", "counted", "divergence", "div_over_q10", "subs_share", "indels_per_kb",
    "indel_bp_per_event", "in_hang", "clusters_per_kb", "edits_per_cluster", "max50",
    "first50", "last50", "middle_per_kb", "longest_exact_share",
    # geometry
    "contained", "log_la", "log_lb", "log_min_len", "reach_a", "reach_b", "flush",
    # context
    "over_a", "over_b", "own_a", "own_b", "samples_a", "samples_b", "log_deg_a", "log_deg_b",
    "support", "support_share",
    # depth (per-assembly EM)
    "log_own_a", "log_own_b", "own_log_ratio", "g_stat", "g_per_df", "df", "mean_abs_log",
    "profile_corr", "presence_disagree",
    # composition
    "tnf_l1", "gc_diff",
)  # fmt: skip


@njit(cache=True)
def _detail(seq, start, a, b, rc, ia, ib, hang, ring):
    """Re-walk an overlap as `binner.link._walk` does, without a limit, and describe its edits.

    Positions are bases of a from the overlap's start. Edits within `hang` of the walk's
    start or of either contig's end are not counted (as the product), and are reported apart.
    """
    a0, a1, b0, b1 = start[a], start[a + 1], start[b], start[b + 1]
    stop_a, stop_b = a1 - a0, b1 - b0
    nexp = min(stop_a - ia, stop_b - ib)
    i, j = ia, ib
    counted = subs = events = ibp = inhang = clusters = mx = first = last = 0
    run = longest = 0
    lastpos = -1_000_000
    head = tail = 0
    while i < stop_a and j < stop_b:
        x = seq[a0 + i]
        y = L._base(seq, b0, b1, rc, j)
        if x == y and x < 4:
            i += 1
            j += 1
            run += 1
            continue
        longest = max(longest, run)
        run = 0
        d, side = L._shift(seq, a0, a1, False, b0, b1, rc, i, j, stop_a, stop_b, 1)
        p = i - ia
        if d == 0:
            subs += 1
        else:
            events += 1
            ibp += d
        if (i - ia < hang) or (stop_a - i <= hang) or (stop_b - j <= hang):
            inhang += 1
        else:
            counted += 1
            if p - lastpos >= CLUSTER:
                clusters += 1
            lastpos = p
            ring[tail % 64] = p
            tail += 1
            while ring[head % 64] <= p - WINDOW:
                head += 1
            mx = max(mx, tail - head)
            if p < EDGE:
                first += 1
            if p >= nexp - EDGE:
                last += 1
        if d == 0:
            i += 1
            j += 1
        elif side == 0:
            i += d
        else:
            j += d
    longest = max(longest, run)
    return i - ia, counted, subs, events, ibp, inhang, clusters, mx, first, last, longest


@njit(parallel=True, cache=True)
def _details(seq, start, pairs, hang):
    m = len(pairs)
    out = np.zeros((m, 11), dtype=np.int32)
    for k in prange(m):
        a, b, off, rc = pairs[k, 0], pairs[k, 1], pairs[k, 2], pairs[k, 3] == 1
        ia, ib = (off, 0) if off >= 0 else (0, -off)
        ring = np.empty(64, dtype=np.int64)
        r = _detail(seq, start, a, b, rc, ia, ib, hang, ring)
        for c in range(11):
            out[k, c] = r[c]
    return out


@njit(parallel=True, cache=True)
def _end_context(start, sample, first, near, hang):
    """Per contig end: candidates reaching more than `hang` bases over it, how many come from
    the contig's own sample, and from how many samples (up to 63)."""
    n = len(start) - 1
    over = np.zeros((n, 2), dtype=np.int32)
    own = np.zeros((n, 2), dtype=np.int32)
    samples = np.zeros((n, 2), dtype=np.int32)
    for i in prange(n):
        li = start[i + 1] - start[i]
        for e in range(2):
            mask = np.uint64(0)
            for x in range(first[i], first[i + 1]):
                j, offset = near[x, 0], near[x, 1]
                beyond = offset + start[j + 1] - start[j] - li if e == 1 else -offset
                if beyond <= hang:
                    continue
                over[i, e] += 1
                if sample[j] == sample[i]:
                    own[i, e] += 1
                mask |= np.uint64(1) << np.uint64(min(sample[j], 63))
            c = 0
            while mask:
                c += 1
                mask &= mask - np.uint64(1)
            samples[i, e] = c
    return over, own, samples


@njit(parallel=True, cache=True)
def _sorted_neighbours(first, near):
    n = len(first) - 1
    ids = near[:, 0].copy()
    for i in prange(n):
        ids[first[i] : first[i + 1]] = np.sort(ids[first[i] : first[i + 1]])
    return ids


@njit(parallel=True, cache=True)
def _support(pairs, first, ids):
    """Contigs other than the pair that are candidates of both."""
    m = len(pairs)
    out = np.zeros(m, dtype=np.int32)
    for k in prange(m):
        a, b = pairs[k, 0], pairs[k, 1]
        x, xe, y, ye = first[a], first[a + 1], first[b], first[b + 1]
        c = 0
        while x < xe and y < ye:
            u, v = ids[x], ids[y]
            if u == v:
                if u != a and u != b:
                    c += 1
                x += 1
                y += 1
            elif u < v:
                x += 1
            else:
                y += 1
        out[k] = c
    return out


@njit(parallel=True, cache=True)
def _tnf(seq, start, lookup):
    """Canonical 4-mer counts per contig (136 columns) and G+C counts."""
    n = len(start) - 1
    out = np.zeros((n, 136), dtype=np.int32)
    gc = np.zeros(n, dtype=np.int64)
    for i in prange(n):
        code, run = 0, 0
        for p in range(start[i], start[i + 1]):
            b = seq[p]
            if b > 3:
                run = 0
                continue
            if b == 1 or b == 2:
                gc[i] += 1
            code = ((code << 2) | b) & 255
            run += 1
            if run >= 4:
                out[i, lookup[code]] += 1
    return out, gc


@njit(parallel=True, cache=True)
def _pair_features(pairs, det, start, sample, own_col, depth, tnf, gc, over, own, samples,
                   deg, support, q10, out):  # fmt: skip
    m = len(pairs)
    s_n = depth.shape[1]
    for k in prange(m):
        a, b, off, rc = pairs[k, 0], pairs[k, 1], pairs[k, 2], pairs[k, 3] == 1
        la, lb = start[a + 1] - start[a], start[b + 1] - start[b]
        n = max(det[k, 0], 1)
        counted, subs, events, ibp = det[k, 1], det[k, 2], det[k, 3], det[k, 4]
        total = subs + events
        f = out[k]
        f[0] = np.log(n)
        f[1] = counted
        f[2] = counted / n
        f[3] = counted / n / q10
        f[4] = subs / total if total else 1.0
        f[5] = events * 1000.0 / n
        f[6] = ibp / events if events else 0.0
        f[7] = det[k, 5]
        f[8] = det[k, 6] * 1000.0 / n
        f[9] = counted / det[k, 6] if det[k, 6] else 0.0
        f[10] = det[k, 7]
        f[11] = det[k, 8]
        f[12] = det[k, 9]
        f[13] = (counted - det[k, 8] - det[k, 9]) * 1000.0 / max(n - 100, 1)
        f[14] = det[k, 10] / n
        inside = off >= 0 and off + lb <= la
        f[15] = 1.0 if inside else 0.0
        f[16] = np.log(la)
        f[17] = np.log(lb)
        f[18] = np.log(min(la, lb))
        f[19] = np.log1p(max(la - n, 0))
        f[20] = np.log1p(max(lb - n, 0))
        f[21] = 1.0 if (off == 0 or off + lb == la) else 0.0
        # the ends that join (dovetail), or the contained contig's two ends
        left, right = (1, 0) if rc else (0, 1)
        if inside:
            ea, ia, eb, ib = b, 0, b, 1
        elif off > 0:
            ea, ia, eb, ib = a, 1, b, left
        else:
            ea, ia, eb, ib = a, 0, b, right
        f[22] = over[ea, ia]
        f[23] = over[eb, ib]
        f[24] = own[ea, ia]
        f[25] = own[eb, ib]
        f[26] = samples[ea, ia]
        f[27] = samples[eb, ib]
        f[28] = np.log1p(deg[a])
        f[29] = np.log1p(deg[b])
        f[30] = support[k]
        f[31] = support[k] / max(min(deg[a], deg[b]) - 1, 1)
        # depth: per-assembly EM columns, pseudo read counts for the G statistic
        da, db = depth[a, own_col[sample[a]]], depth[b, own_col[sample[b]]]
        f[32] = np.log(da + 0.05)
        f[33] = np.log(db + 0.05)
        f[34] = abs(f[32] - f[33])
        g, df, mal, dis = 0.0, 0, 0.0, 0
        sx = sy = sxx = syy = sxy = 0.0
        wa, wb = la / (la + lb), lb / (la + lb)
        for s in range(s_n):
            x, y = depth[a, s], depth[b, s]
            ca, cb = x * la / READ, y * lb / READ
            if ca + cb > 0:
                df += 1
                ea_, eb_ = (ca + cb) * wa, (ca + cb) * wb
                if ca > 0:
                    g += ca * np.log(ca / ea_)
                if cb > 0:
                    g += cb * np.log(cb / eb_)
                mal += abs(np.log((x + 0.1) / (y + 0.1)))
            if (x >= 1.0 and y == 0.0) or (y >= 1.0 and x == 0.0):
                dis += 1
            lx, ly = np.log1p(x), np.log1p(y)
            sx += lx
            sy += ly
            sxx += lx * lx
            syy += ly * ly
            sxy += lx * ly
        f[35] = 2 * g
        f[36] = 2 * g / max(df - 1, 1)
        f[37] = df
        f[38] = mal / max(df, 1)
        vx, vy = sxx - sx * sx / s_n, syy - sy * sy / s_n
        f[39] = (sxy - sx * sy / s_n) / np.sqrt(vx * vy) if vx > 1e-12 and vy > 1e-12 else 0.0
        f[40] = dis
        # composition
        na = nb = 0.0
        for c in range(136):
            na += tnf[a, c]
            nb += tnf[b, c]
        l1 = 0.0
        for c in range(136):
            l1 += abs((tnf[a, c] + 0.5) / (na + 68.0) - (tnf[b, c] + 0.5) / (nb + 68.0))
        f[41] = l1
        f[42] = abs(gc[a] / la - gc[b] / lb)


def candidates(contigs: L.Contigs, eps: float, min_overlap: int, hang: int):
    """The search's rows and the pairs `_link_tolerant` would decide on (its orientation)."""
    seq, start = contigs.seq, contigs.start
    keys, entry, forward, pos, words, bits = L._seed_index(contigs)
    every = np.arange(len(contigs.sample), dtype=np.int64)
    rows = L._overlaps_of(every, seq, start, keys, entry, forward, pos, words, bits,
                          min_overlap, float(eps), int(hang))  # fmt: skip
    rows = L._unique(L._as_pairs(rows, start))
    pairs = rows[:, :4].copy()
    la, lb = contigs.length[pairs[:, 0]], contigs.length[pairs[:, 1]]
    inner = (pairs[:, 2] <= 0) & (pairs[:, 2] + lb >= la) & ~((pairs[:, 2] == 0) & (la == lb))
    back = np.where(pairs[:, 3] == 1, pairs[:, 2] + lb - la, -pairs[:, 2])
    pairs[inner, 0], pairs[inner, 1], pairs[inner, 2] = (
        pairs[inner, 1].copy(),
        pairs[inner, 0].copy(),
        back[inner],
    )
    return rows, pairs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("contigs")
    ap.add_argument("depth")
    ap.add_argument("labels")
    ap.add_argument("out")
    ap.add_argument("--eps", type=float, default=0.16)
    ap.add_argument("--q10", type=float, default=0.07906558849955077 / 8)  # Oral real (E067)
    ap.add_argument("--min-overlap", type=int, default=31)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    set_num_threads(a.threads)
    t = {}
    t0 = time.time()
    contigs = L.read_contigs(a.contigs, "C")
    seq, start, sample, length = contigs.seq, contigs.start, contigs.sample, contigs.length
    genome, _, _ = D.read_labels(Path(a.labels), contigs.names)
    t["read"] = time.time() - t0

    t0 = time.time()
    rows, pairs = candidates(contigs, a.eps, a.min_overlap, L.HANG)
    cross = sample[pairs[:, 0]] != sample[pairs[:, 1]]
    t["search"] = time.time() - t0
    print(json.dumps({"rows": len(rows), "cross": int(cross.sum()), "seconds": t}), flush=True)
    out = Path(a.out)
    np.savez(out, rows=rows, pairs=pairs, cross=cross, sample=sample, length=length,
             genome=genome)  # fmt: skip

    t0 = time.time()
    first, near = L._neighbours(pairs, start)
    over, own, samples = _end_context(start, sample, first, near, L.HANG)
    deg = np.diff(first).astype(np.int64)
    ids = _sorted_neighbours(first, near)
    del near
    cp = pairs[cross]
    support = _support(cp, first, ids)
    del ids
    det = _details(seq, start, cp, L.HANG)
    t["context_and_walks"] = time.time() - t0

    t0 = time.time()
    table = read_depth(a.depth)
    names = [x.split("C", 1)[0] for x in contigs.names]
    order = {}
    for nm, s in zip(names, sample.tolist(), strict=True):
        order.setdefault(s, nm)
    em = [c for c, nm in enumerate(table.samples) if nm.endswith("_asm_em")]
    em_names = [table.samples[c][: -len("_asm_em")] for c in em]
    own_col = np.array([em_names.index(order[s]) for s in range(len(order))], dtype=np.int64)
    depth = table.rows(contigs.names)[:, em].astype(np.float32)
    del table
    from binner.features.composition import canonical_index

    lookup, _ = canonical_index(4)
    tnf, gc = _tnf(seq, start, lookup.astype(np.int64))
    t["depth_tnf"] = time.time() - t0

    t0 = time.time()
    X = np.zeros((len(cp), len(FEATURES)), dtype=np.float32)
    _pair_features(cp, det, start, sample, own_col, depth, tnf, gc, over, own, samples, deg,
                   support, a.q10, X)  # fmt: skip
    ga, gb = genome[cp[:, 0]], genome[cp[:, 1]]
    y = np.where((ga >= 0) & (gb >= 0), (ga == gb).astype(np.int8), np.int8(-1)).astype(np.int8)
    group = np.where(ga >= 0, ga, gb)
    t["features"] = time.time() - t0
    np.savez(out.with_name(out.stem + "-features.npz"), X=X, names=np.array(FEATURES), y=y,
             group=group, detail=det, detail_names=np.array(DETAIL))  # fmt: skip
    within = rows[cross, 5] <= (a.q10 * 8 * rows[cross, 4]).astype(np.int64)
    summary = {
        "rows": len(rows),
        "cross": int(cross.sum()),
        "same": int((y == 1).sum()),
        "other": int((y == 0).sum()),
        "unknown": int((y == -1).sum()),
        "default_eps": a.q10 * 8,
        "cross_within_default": int(within.sum()),
        "same_within_default": int((within & (y == 1)).sum()),
        "other_within_default": int((within & (y == 0)).sum()),
        "seconds": {k: round(v, 1) for k, v in t.items()},
    }
    print(json.dumps(summary), flush=True)
    out.with_name(out.stem + "-summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
