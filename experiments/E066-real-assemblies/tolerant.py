"""E066 prototype: cross-sample linking that tolerates a calibrated rate of differences.

`binner.link` (D045) links two contigs of different samples only where their overlap agrees on
every base and every contig reaching over an end agrees beyond it. One wrong base in a real
contig then hides the overlap or makes the end ambiguous. This version keeps the same
decisions and changes how sequences are compared:

1. *Seeds.* Up to `SEEDS` canonical 31-mers per contig end, every `STEP` bases from the end,
   are indexed, so an error near the end does not hide an overlap.
2. *Placements.* Every k-mer of every contig is looked up (one filter lookup per k-mer, as in
   `binner.link`); a hit places the seed's contig on the scanned one. Each placement is
   verified once per scanned contig (a hash set of placements within 2 x `BAND` bases), as
   it is found, with no cap: repeats and strains give long contigs tens of thousands.
3. *Verification.* A greedy banded alignment along the placement: on a mismatch the next
   `LOOK` bases decide between a substitution and an indel of up to `BAND` bases. It stops at
   the first contig end. The overlap is kept if it runs from an end of one contig to an end
   of one contig, is at least `min_overlap` long, and its edits outside the last `hang`
   bases at each end are at most `budget(eps, length)`. Edits within `hang` bases of a
   contig end are allowed: real contigs' ends are their least reliable bases.
4. *Ambiguous ends,* as in `binner.link`: two contigs of one sample over an end, or one of
   the contig's own sample, make it ambiguous; and two reaching contigs disagree only if
   their sequences beyond the end differ by more than `budget(eps, length)`.
5. *Links and layout* as in `binner.link`; offsets are those at each overlap's start, so a
   piece with indels is laid out within a few bases.

`eps = 0` with `hang = 0` reproduces the exact linker's decisions on error-free contigs (the
test in this folder checks the pieces).

Usage: as `binner.link.link`, `link(contigs, eps, min_overlap=31, threads=None, hang=HANG)`.
"""

from __future__ import annotations

import numpy as np
from numba import config as numba_config
from numba import njit, prange, set_num_threads

from binner import link as L

K = L.K
MASK, TOP = L.MASK, L.TOP
ONE, TWO, SIX, LOW6 = L.ONE, L.TWO, L.SIX, L.LOW6
SEEDS, STEP = 8, 16  # seeds per contig end, every STEP bases from it
BAND, LOOK = 8, 12  # longest indel; bases looked ahead to choose a substitution or an indel
HANG = 10  # bases at a contig end whose edits are not counted
COMPARE = L.COMPARE
TABLE = 1 << 16  # hash set of placements per parallel task
TASKS = 4096  # parallel tasks over the contigs


@njit(cache=True)
def budget(eps, n):
    """Edits allowed over n compared bases."""
    return int(eps * n)


@njit(parallel=True, cache=True)
def _seed_kmers(seq, start):
    n = len(start) - 1
    m = 2 * SEEDS * n
    key = np.zeros(m, dtype=np.uint64)
    forward = np.zeros(m, dtype=np.uint8)
    valid = np.zeros(m, dtype=np.uint8)
    pos = np.zeros(m, dtype=np.int64)
    for i in prange(n):
        li = start[i + 1] - start[i]
        for e in range(2):
            for s in range(SEEDS):
                o = s * STEP
                if o + K > li:
                    break
                at = start[i] + o if e == 0 else start[i + 1] - K - o
                f, r, ok = np.uint64(0), np.uint64(0), True
                for j in range(K):
                    b = seq[at + j]
                    if b > 3:
                        ok = False
                        break
                    f = (f << TWO) | np.uint64(b)
                    r |= np.uint64(3 - b) << np.uint64(2 * j)
                if ok:
                    x = (2 * i + e) * SEEDS + s
                    key[x], forward[x], valid[x] = min(f, r), f <= r, 1
                    pos[x] = at - start[i]
    return key, forward, valid, pos


@njit(cache=True)
def _scan(q, seq, start, keys, entry, forward, pos, words, bits, min_overlap, eps, hang, table,
          used, out, at):  # fmt: skip
    """Verified overlaps of q with the contigs whose seeds it holds; written from row `at` of
    `out` (q, t, offset of t in q at the overlap's start, strand, length, edits) if at >= 0.

    Each placement (contig, strand, offset bucket of 2 x BAND bases) is verified once per q:
    `table` is a hash set of placements and `used` lists its filled slots, so that both are
    emptied after q. If half the table fills, it is emptied early and a placement may be
    verified twice; duplicates are removed later.
    """
    s0, s1 = start[q], start[q + 1]
    lq = s1 - s0
    shift = np.uint64(64 - bits)
    size = len(table)
    f, r, run, found, filled = np.uint64(0), np.uint64(0), 0, 0, 0
    for p in range(lq):
        b = seq[s0 + p]
        if b > 3:
            run = 0
            continue
        f = ((f << TWO) | np.uint64(b)) & MASK
        r = (r >> TWO) | (np.uint64(3 - b) << TOP)
        run += 1
        if run < K:
            continue
        key = min(f, r)
        h = L._mix(key) >> shift
        if not (words[h >> SIX] >> (h & LOW6)) & ONE:
            continue
        j = np.searchsorted(keys, key)
        while j < len(keys) and keys[j] == key:
            x = entry[j]
            j += 1
            t = x // (2 * SEEDS)
            if t == q:
                continue
            lt = start[t + 1] - start[t]
            rc = (forward[x] == 1) != (f <= r)
            seed_at = lt - K - pos[x] if rc else pos[x]
            offset = p + 1 - K - seed_at
            if min(offset + lt, lq) - max(offset, 0) < min_overlap:
                continue
            packed = (t << 27) | (np.int64(rc) << 26) | ((offset // (2 * BAND)) + (1 << 25))
            slot = np.int64(L._mix(np.uint64(packed)) % np.uint64(size))
            while table[slot] != -1 and table[slot] != packed:
                slot = (slot + 1) % size
            if table[slot] == packed:
                continue
            if 2 * filled >= size:  # empty the set early
                for u in range(filled):
                    table[used[u]] = -1
                filled = 0
                slot = np.int64(L._mix(np.uint64(packed)) % np.uint64(size))
            table[slot] = packed
            used[filled] = slot
            filled += 1
            ia, ib = (offset, 0) if offset >= 0 else (0, -offset)
            span = min(lq - ia, lt - ib)
            i_, j_, edits, _, _, _ = _walk(seq, start, q, t, rc, ia, ib, lq, lt, budget(eps, span),
                                           hang)  # fmt: skip
            n = i_ - ia
            if (i_ < lq and j_ < lt) or n < min_overlap or edits > budget(eps, n):
                continue
            if at >= 0:
                row = at + found
                out[row, 0], out[row, 1], out[row, 2], out[row, 3] = q, t, offset, rc
                out[row, 4], out[row, 5] = n, edits
            found += 1
    for u in range(filled):
        table[used[u]] = -1
    return found


@njit(parallel=True, cache=True)
def _overlaps(seq, start, keys, entry, forward, pos, words, bits, min_overlap, eps, hang):
    """Verified overlaps (a, b, offset of b in a, strand, length, edits), a < b, both scans."""
    n = len(start) - 1
    chunk = max(1, (n + TASKS - 1) // TASKS)
    chunks = (n + chunk - 1) // chunk
    count = np.zeros(n + 1, dtype=np.int64)
    nothing = np.zeros((0, 6), dtype=np.int64)
    for c in prange(chunks):
        table = np.full(TABLE, -1, dtype=np.int64)
        used = np.empty(TABLE // 2 + 1, dtype=np.int64)
        for q in range(c * chunk, min(n, (c + 1) * chunk)):
            count[q + 1] = _scan(q, seq, start, keys, entry, forward, pos, words, bits,
                                 min_overlap, eps, hang, table, used, nothing, -1)  # fmt: skip
    at = np.cumsum(count)
    out = np.empty((at[n], 6), dtype=np.int64)
    for c in prange(chunks):
        table = np.full(TABLE, -1, dtype=np.int64)
        used = np.empty(TABLE // 2 + 1, dtype=np.int64)
        for q in range(c * chunk, min(n, (c + 1) * chunk)):
            if count[q + 1]:
                _scan(q, seq, start, keys, entry, forward, pos, words, bits, min_overlap, eps,
                      hang, table, used, out, at[q])  # fmt: skip
    for k in prange(len(out)):  # as (a, b) with a < b
        q, t = out[k, 0], out[k, 1]
        if q > t:
            lq, lt = start[q + 1] - start[q], start[t + 1] - start[t]
            o = out[k, 2]
            out[k, 0], out[k, 1] = t, q
            out[k, 2] = o + lt - lq if out[k, 3] else -o
    return out


@njit(parallel=True, cache=True)
def _overlaps_of(queries, seq, start, keys, entry, forward, pos, words, bits, min_overlap, eps,
                 hang):  # fmt: skip
    """As `_overlaps` for the listed query contigs only, rows as `_scan` writes them."""
    m = len(queries)
    chunk = max(1, (m + TASKS - 1) // TASKS)
    chunks = (m + chunk - 1) // chunk
    count = np.zeros(m + 1, dtype=np.int64)
    nothing = np.zeros((0, 6), dtype=np.int64)
    for c in prange(chunks):
        table = np.full(TABLE, -1, dtype=np.int64)
        used = np.empty(TABLE // 2 + 1, dtype=np.int64)
        for k in range(c * chunk, min(m, (c + 1) * chunk)):
            count[k + 1] = _scan(queries[k], seq, start, keys, entry, forward, pos, words, bits,
                                 min_overlap, eps, hang, table, used, nothing, -1)  # fmt: skip
    at = np.cumsum(count)
    out = np.empty((at[m], 6), dtype=np.int64)
    for c in prange(chunks):
        table = np.full(TABLE, -1, dtype=np.int64)
        used = np.empty(TABLE // 2 + 1, dtype=np.int64)
        for k in range(c * chunk, min(m, (c + 1) * chunk)):
            if count[k + 1]:
                _scan(queries[k], seq, start, keys, entry, forward, pos, words, bits, min_overlap,
                      eps, hang, table, used, out, at[k])  # fmt: skip
    return out


def calibrate(contigs: L.Contigs, emax: float = 0.10, queries: int = 20_000, seed: int = 0,
              min_length: int = 300, max_length: int = 3000, hang: int = HANG,
              threads: int | None = None) -> dict:  # fmt: skip
    """Truth-free: divergence of cross-sample containments found by a wide scan of a sample.

    Up to `queries` random contigs of at least `min_length` bp are scanned at tolerance `emax`
    for contigs of `min_length` to `max_length` bp (only theirs are indexed, which bounds each
    verification). Those of other samples found inside them give the divergence (edits per
    base) quantiles and the share without any edit.
    """
    if threads:
        set_num_threads(min(threads, numba_config.NUMBA_NUM_THREADS))
    seq, start, sample, length = contigs.seq, contigs.start, contigs.sample, contigs.length
    key, forward, valid, pos = _seed_kmers(seq, start)
    owner = length[np.arange(len(valid)) // (2 * SEEDS)]
    entry = np.flatnonzero(valid & (owner >= min_length) & (owner <= max_length))
    entry = entry[np.argsort(key[entry], kind="stable")]
    keys = key[entry]
    bits = int(np.clip(int(np.ceil(np.log2(max(len(keys), 1) * 128))), 10, 36))
    words = L._build_filter(keys, bits)
    pool = np.flatnonzero(length >= min_length)
    rng = np.random.default_rng(seed)
    chosen = np.sort(rng.choice(pool, size=min(queries, len(pool)), replace=False))
    rows = _overlaps_of(chosen, seq, start, keys, entry, forward, pos, words, bits, K,
                        float(emax), int(hang))  # fmt: skip
    q, t, off, n, ed = rows[:, 0], rows[:, 1], rows[:, 2], rows[:, 4], rows[:, 5]
    m = (sample[q] != sample[t]) & (off >= 0) & (off + length[t] <= length[q]) & (n >= min_length)
    d = ed[m] / n[m]
    qs = np.quantile(d, [0.1, 0.25, 0.5, 0.75]) if m.any() else np.full(4, np.nan)
    return {
        "queries": len(chosen),
        "containments": int(m.sum()),
        "zero_share": round(float((ed[m] == 0).mean()), 4) if m.any() else float("nan"),
        "q10": float(qs[0]),
        "q25": float(qs[1]),
        "median": float(qs[2]),
        "q75": float(qs[3]),
    }


def _unique(rows: np.ndarray) -> np.ndarray:
    """One overlap per pair and strand within BAND bases of offset."""
    if not len(rows):
        return rows
    pair = (rows[:, 0] << 27) ^ (rows[:, 1] << 1) ^ rows[:, 3]  # a, b < 2**26 assumed below
    order = np.argsort(rows[:, 2], kind="stable")
    order = order[np.argsort(pair[order], kind="stable")]
    c = rows[order]
    same = (c[1:, 0] == c[:-1, 0]) & (c[1:, 1] == c[:-1, 1]) & (c[1:, 3] == c[:-1, 3])
    near = same & (np.abs(c[1:, 2] - c[:-1, 2]) <= BAND)
    return c[np.concatenate([[True], ~near])]


@njit(cache=True)
def _walk(seq, start, a, b, rc, ia, ib, stop_a, stop_b, limit, hang):
    """Greedy banded alignment of a (forward) and b (strand rc) from (ia, ib).

    Walks until stop_a in a or stop_b in b (exclusive). Returns (end in a, end in b, edits
    counted, edits within HANG of the start or the end, subs, indel events); stops early once
    the counted edits exceed `limit`.
    """
    a0, b0, b1 = start[a], start[b], start[b + 1]
    i, j = ia, ib
    edits = subs = indels = 0
    first_at = i
    end_edits = 0
    while i < stop_a and j < stop_b:
        x = seq[a0 + i]
        y = L._base(seq, b0, b1, rc, j)
        if x == y and x < 4:
            i += 1
            j += 1
            continue
        best, best_d, best_side = -1, 0, 0
        for d in range(BAND + 1):
            for side in range(2 if d else 1):
                score = 0
                for k in range(LOOK):
                    u = i + (d if side == 0 else 0) + k + (1 if d == 0 else 0)
                    v = j + (d if side == 1 else 0) + k + (1 if d == 0 else 0)
                    if u >= stop_a or v >= stop_b:
                        break
                    xu = seq[a0 + u]
                    if xu < 4 and xu == L._base(seq, b0, b1, rc, v):
                        score += 1
                if score > best:
                    best, best_d, best_side = score, d, side
        near_end = (i - first_at < hang) or (stop_a - i <= hang) or (stop_b - j <= hang)
        if near_end:
            end_edits += 1
        else:
            edits += 1
            if edits > limit:
                return i, j, edits, end_edits, subs, indels
        if best_d == 0:
            subs += 1
            i += 1
            j += 1
        else:
            indels += 1
            if best_side == 0:
                i += best_d
            else:
                j += best_d
    return i, j, edits, end_edits, subs, indels


@njit(cache=True)
def _differ(seq, start, j, joff, jrc, f, foff, frc, li, right, n, eps, hang):
    """Do contigs j and f, placed on contig i (length li), disagree over n bases beyond its end?

    Their sequences beyond the end are walked together; ends within HANG bases of either
    contig's end are forgiven, as in verification.
    """
    # position of i's end in each contig's own (oriented) coordinates
    if right:
        pj, pf = li - joff, li - foff
        lj, lf = start[j + 1] - start[j], start[f + 1] - start[f]
        # walk forward from pj and pf, n bases
        i_, j_ = pj, pf
        edits = 0
        a0, a1, b0, b1 = start[j], start[j + 1], start[f], start[f + 1]
        stop_a, stop_b = min(lj, pj + n), min(lf, pf + n)
        while i_ < stop_a and j_ < stop_b:
            x = L._base(seq, a0, a1, jrc, i_)
            y = L._base(seq, b0, b1, frc, j_)
            if x == y and x < 4:
                i_ += 1
                j_ += 1
                continue
            if stop_a - i_ > hang and stop_b - j_ > hang:
                edits += 1
                if edits > budget(eps, n):
                    return True
            # resynchronise on the best shift in the next LOOK bases
            best, bd, bs = -1, 0, 0
            for d in range(BAND + 1):
                for side in range(2 if d else 1):
                    score = 0
                    for k in range(LOOK):
                        u = i_ + (d if side == 0 else 0) + k + (1 if d == 0 else 0)
                        v = j_ + (d if side == 1 else 0) + k + (1 if d == 0 else 0)
                        if u >= stop_a or v >= stop_b:
                            break
                        xu = L._base(seq, a0, a1, jrc, u)
                        if xu < 4 and xu == L._base(seq, b0, b1, frc, v):
                            score += 1
                    if score > best:
                        best, bd, bs = score, d, side
            if bd == 0:
                i_ += 1
                j_ += 1
            elif bs == 0:
                i_ += bd
            else:
                j_ += bd
        return False
    # left: walk backwards from just before i's start, n bases
    lj, lf = start[j + 1] - start[j], start[f + 1] - start[f]
    a0, a1, b0, b1 = start[j], start[j + 1], start[f], start[f + 1]
    i_, j_ = -joff - 1, -foff - 1
    stop_a, stop_b = max(-1, i_ - n), max(-1, j_ - n)
    edits = 0
    while i_ > stop_a and j_ > stop_b:
        x = L._base(seq, a0, a1, jrc, i_)
        y = L._base(seq, b0, b1, frc, j_)
        if x == y and x < 4:
            i_ -= 1
            j_ -= 1
            continue
        if i_ - stop_a > hang and j_ - stop_b > hang:
            edits += 1
            if edits > budget(eps, n):
                return True
        best, bd, bs = -1, 0, 0
        for d in range(BAND + 1):
            for side in range(2 if d else 1):
                score = 0
                for k in range(LOOK):
                    u = i_ - (d if side == 0 else 0) - k - (1 if d == 0 else 0)
                    v = j_ - (d if side == 1 else 0) - k - (1 if d == 0 else 0)
                    if u <= stop_a or v <= stop_b:
                        break
                    xu = L._base(seq, a0, a1, jrc, u)
                    if xu < 4 and xu == L._base(seq, b0, b1, frc, v):
                        score += 1
                if score > best:
                    best, bd, bs = score, d, side
        if bd == 0:
            i_ -= 1
            j_ -= 1
        elif bs == 0:
            i_ -= bd
        else:
            j_ -= bd
    return False


@njit(cache=True)
def _is_ambiguous(i, right, seq, start, sample, first, near, eps, hang, rules):
    li = start[i + 1] - start[i]
    far, reach = -1, 0
    for a in range(first[i], first[i + 1]):
        j, offset = near[a, 0], near[a, 1]
        beyond = offset + start[j + 1] - start[j] - li if right else -offset
        if beyond <= hang:
            continue
        if rules and sample[j] == sample[i]:
            return True
        for b in range(first[i], a if rules else first[i]):
            o, off = near[b, 0], near[b, 1]
            e = off + start[o + 1] - start[o] - li if right else -off
            if e > hang and sample[o] == sample[j]:
                return True
        if beyond > reach:
            far, reach = a, beyond
    if far < 0:
        return False
    f, foff, frc = near[far, 0], near[far, 1], near[far, 2] == 1
    for a in range(first[i], first[i + 1]):
        j, offset, rc = near[a, 0], near[a, 1], near[a, 2] == 1
        beyond = offset + start[j + 1] - start[j] - li if right else -offset
        if beyond <= hang or a == far:
            continue
        if _differ(seq, start, j, offset, rc, f, foff, frc, li, right, min(beyond, reach, COMPARE),
                   eps, hang):  # fmt: skip
            return True
    return False


@njit(parallel=True, cache=True)
def _ambiguous(seq, start, sample, first, near, eps, hang, rules):
    n = len(start) - 1
    out = np.zeros((n, 2), dtype=np.bool_)
    for i in prange(n):
        if first[i + 1] > first[i]:
            out[i, 0] = _is_ambiguous(i, False, seq, start, sample, first, near, eps, hang, rules)
            out[i, 1] = _is_ambiguous(i, True, seq, start, sample, first, near, eps, hang, rules)
    return out


def link(
    contigs: L.Contigs,
    eps: float,
    min_overlap: int = K,
    threads: int | None = None,
    hang: int = HANG,
    sample_rules: bool = True,
):
    """Pieces as `binner.link.link`, with overlaps and ends compared up to rate eps."""
    if threads:
        set_num_threads(min(threads, numba_config.NUMBA_NUM_THREADS))
    seq, start, sample = contigs.seq, contigs.start, contigs.sample
    n = len(sample)
    key, forward, valid, pos = _seed_kmers(seq, start)
    entry = np.flatnonzero(valid)
    entry = entry[np.argsort(key[entry], kind="stable")]
    keys = key[entry]
    bits = int(np.clip(int(np.ceil(np.log2(max(len(keys), 1) * 128))), 10, 36))
    words = L._build_filter(keys, bits)
    if n >= 1 << 26:
        raise ValueError("more than 2**26 contigs")
    rows = _unique(_overlaps(seq, start, keys, entry, forward, pos, words, bits, min_overlap,
                             float(eps), int(hang)))  # fmt: skip
    del key, keys, entry, words
    pairs = rows[:, :4].copy()
    # binner.link's decisions expect a containment as (container, contained)
    la, lb = contigs.length[pairs[:, 0]], contigs.length[pairs[:, 1]]
    inner = (pairs[:, 2] <= 0) & (pairs[:, 2] + lb >= la) & ~((pairs[:, 2] == 0) & (la == lb))
    back = np.where(pairs[:, 3] == 1, pairs[:, 2] + lb - la, -pairs[:, 2])
    pairs[inner, 0], pairs[inner, 1], pairs[inner, 2] = (
        pairs[inner, 1].copy(),
        pairs[inner, 0].copy(),
        back[inner],
    )
    first, near = L._neighbours(pairs, start)
    blocked = _ambiguous(seq, start, sample, first, near, float(eps), int(hang), bool(sample_rules))
    keep, inside = L._accept(pairs, start, sample, blocked)
    if not sample_rules:  # same-sample overlaps only vote on ends; links stay across samples
        keep &= sample[pairs[:, 0]] != sample[pairs[:, 1]]
        inside = int(
            (
                keep
                & (pairs[:, 2] >= 0)
                & (pairs[:, 2] + contigs.length[pairs[:, 1]] <= contigs.length[pairs[:, 0]])
            ).sum()
        )
    links = pairs[keep]
    first, near = L._neighbours(links, start)
    length = contigs.length
    order = np.lexsort((np.arange(n), -length))
    piece, offset, reverse, span, conflicts = L._layout(order, start, first, near)
    rank = np.lexsort((np.arange(len(span)), -span))
    number = np.empty(len(span), dtype=np.int64)
    number[rank] = np.arange(len(span))
    piece = number[piece]
    stats = {
        "contigs": n,
        "overlaps": len(pairs),
        "overlaps_with_edits": int((rows[:, 5] > 0).sum()),
        "ambiguous_ends": int(blocked.sum()),
        "links": len(links),
        "containments": int(inside),
        "layout_conflicts": int(conflicts),
        "pieces": len(span),
        "pieces_of_several_contigs": int((np.bincount(piece) > 1).sum()),
    }
    return L.Pieces(piece, offset, reverse, span[rank], stats)
