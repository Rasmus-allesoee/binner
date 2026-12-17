"""Cross-sample linking: pieces of genomes that no single sample covers (E065).

Purpose. In multi-split data each sample is assembled alone. A genome at 1-2x coverage breaks
at different random places in each sample, so its contigs are too short to bin in any of
them, but another sample's contig often spans the gap. This module merges the contigs of
all samples along unambiguous exact overlaps into *pieces*: a virtual co-assembly. v0 then
bins the pieces that its per-sample bins leave unexplained (`binner.pipeline`, `pooled`).

Inputs: the concatenated assemblies (FASTA; every contig, whatever its length) and the
separator between sample and contig name. Truth-free and reference-free.

Method (`link`, exact: `eps` = 0, D045).
1. *Overlaps.* The first and last 31-mer of every contig are indexed. Where an end 31-mer of
   contig t lies in contig q (either strand), t is placed on q, and the overlap is kept if
   the two agree on every base of it and it is at least `min_overlap` long: a dovetail or a
   containment.
2. *Ambiguous ends.* The contigs that overlap a contig's end and reach beyond it must tell
   one story. The end is ambiguous if two of them disagree on a base beyond it (within
   `COMPARE` bases), if two come from one sample, or if one comes from the contig's own
   sample: an assembler would have merged two contigs of one genome there, so the sequence
   is shared by two genomes or repeated.
3. *Links.* A dovetail links two contigs if both ends it joins are unambiguous, a
   containment (across samples) if the contained contig's ends are; an end that coincides
   with the container's needs nothing. The links' connected components are the pieces.
4. *Layout.* Each piece is laid out breadth first from its longest contig along its links.

Tolerant linking (`eps` > 0, E066). A real assembler's contigs carry errors, and two contigs
of one genome from two samples rarely agree on every base (CAMI II's reads: about 2% apart).
The same decisions are then made with sequences compared up to a rate of edits `eps`:
1. *Seeds.* `SEEDS` 31-mers per contig end, every `STEP` bases from it, so that an error near
   the end does not hide the overlap.
2. *Verification.* Each placement of a seed's contig on a scanned contig is verified once by
   a greedy banded alignment (substitutions, indels up to `BAND` bases). The overlap is kept
   if it runs from an end to an end, is at least `min_overlap` long, and has at most
   `eps` x its length edits; edits within `hang` bases of a contig end are not counted.
3. *Ambiguous ends.* Two contigs reaching over an end disagree if their sequences beyond it
   differ by more than `eps`. Contigs of the end's own sample, and two of one sample, only
   vote in that test, and links are made across samples only: on real assemblies a sample's
   contigs overlap their graph neighbours at most branch points (E066).
4. *Links and layout* as above; offsets are those at each overlap's start.
`tolerance` sets `eps` per run, truth-free: `scale` times the 10th percentile of the
divergence of cross-sample containments found by `calibrate`. On error-free contigs that
percentile is 0 (a quarter or more of containments are exact), so `link` is the exact one.

Outputs: `Pieces`: per contig its piece, offset and strand, per piece its length; pieces are
numbered by length, longest first. `sequences` writes out chosen pieces, `depth` gives each
piece its depth in every sample.

Scale: CAMI II marine's 18 million contigs (10.4 Gbp) need about 25 GB and a few minutes on
16 threads. The compiled loops are numba; E065's Rust prototype gives the same pieces.
Tolerant linking of marine's real assembly (4.6 million contigs) takes about 6 minutes on 16
vCPUs, calibration included.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from numba import config as numba_config
from numba import njit, prange, set_num_threads

K = 31
MASK = np.uint64((1 << (2 * K)) - 1)
TOP = np.uint64(2 * (K - 1))
COMPARE = 10_000  # bases beyond an end that the contigs reaching over it must agree on
ONE, TWO, SIX = np.uint64(1), np.uint64(2), np.uint64(6)
LOW6 = np.uint64(63)

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _pair in enumerate((b"Aa", b"Cc", b"Gg", b"Tt")):
    for _b in _pair:
        _CODE[_b] = _i


@dataclass
class Contigs:
    """Every contig of the input, in FASTA order."""

    names: list[str]
    sample: np.ndarray  # int32 code per contig, in order of first appearance
    start: np.ndarray  # int64, n + 1: contig i's bases are seq[start[i]:start[i + 1]]
    seq: np.ndarray  # uint8: 0-3 for A, C, G, T; 4 for any other base

    @property
    def length(self) -> np.ndarray:
        return np.diff(self.start)


@dataclass
class Pieces:
    piece: np.ndarray  # int64 per contig
    offset: np.ndarray  # int64 per contig: where it starts in its piece
    reverse: np.ndarray  # bool per contig
    span: np.ndarray  # int64 per piece: its length in bp
    stats: dict = field(default_factory=dict)


def read_contigs(path: str | Path, separator: str) -> Contigs:
    """Read the whole FASTA (gzip allowed) as base codes, with each contig's sample."""
    names: list[str] = []
    codes: dict[str, int] = {}
    sample: list[int] = []
    parts: list[np.ndarray] = []
    starts: list[np.ndarray] = []
    size, rest = 0, b""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as fh:
        while True:
            block = fh.read(1 << 25)
            if block:
                block = rest + block
                cut = block.rfind(b"\n") + 1
                block, rest = block[:cut], block[cut:]
                if not block:
                    continue
            else:
                block, rest = rest + b"\n" if rest else b"", b""
                if not block:
                    break
            raw = np.frombuffer(block, dtype=np.uint8)
            ends = np.flatnonzero(raw == 10)
            begins = np.concatenate([[0], ends[:-1] + 1])
            header = raw[begins] == 62  # '>'
            keep = (raw != 10) & (raw != 13)
            for b, e in zip(begins[header].tolist(), ends[header].tolist(), strict=True):
                name = block[b + 1 : e].split()[0].decode()
                if separator not in name:
                    raise ValueError(f"contig {name!r} has no sample separator {separator!r}")
                names.append(name)
                sample.append(codes.setdefault(name.split(separator, 1)[0], len(codes)))
                keep[b:e] = False
            before = np.concatenate([[0], np.cumsum(keep)])
            starts.append(before[begins[header]] + size)
            size += int(before[-1])
            parts.append(_CODE[raw[keep]])
    if not names:
        raise ValueError(f"{path}: no contigs")
    start = np.concatenate([*starts, [size]]).astype(np.int64)
    return Contigs(names, np.array(sample, dtype=np.int32), start, np.concatenate(parts))


# --- 1. overlaps ---------------------------------------------------------------------------


@njit(cache=True)
def _mix(x):
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


@njit(parallel=True, cache=True)
def _end_kmers(seq, start):
    """Canonical code, strand (1: forward) and validity of each contig's first and last 31-mer."""
    n = len(start) - 1
    key = np.zeros(2 * n, dtype=np.uint64)
    forward = np.zeros(2 * n, dtype=np.uint8)
    valid = np.zeros(2 * n, dtype=np.uint8)
    for i in prange(n):
        if start[i + 1] - start[i] < K:
            continue
        for e in range(2):
            at = start[i] if e == 0 else start[i + 1] - K
            f, r, ok = np.uint64(0), np.uint64(0), True
            for j in range(K):
                b = seq[at + j]
                if b > 3:
                    ok = False
                    break
                f = (f << TWO) | np.uint64(b)
                r |= np.uint64(3 - b) << np.uint64(2 * j)
            if ok:
                key[2 * i + e] = min(f, r)
                forward[2 * i + e] = f <= r
                valid[2 * i + e] = 1
    return key, forward, valid


@njit(cache=True)
def _build_filter(keys, bits):
    """A bit per hash prefix: most 31-mers of the assemblies are rejected by one lookup."""
    words = np.zeros(1 << max(bits - 6, 0), dtype=np.uint64)
    shift = np.uint64(64 - bits)
    for k in keys:
        h = _mix(k) >> shift
        words[h >> SIX] |= ONE << (h & LOW6)
    return words


@njit(cache=True)
def _base(seq, lo, hi, rc, p):
    """Base p of the contig seq[lo:hi], read on the reverse strand if rc."""
    if rc:
        b = seq[hi - 1 - p]
        return 3 - b if b < 4 else b
    return seq[lo + p]


@njit(cache=True)
def _scan(q, seq, start, keys, entry, forward, words, bits, min_overlap, out, at):
    """Overlaps of contig q with the contigs whose end 31-mers it holds, each pair once.

    Counts them, and writes (q, t, offset of t in q, strand) from row `at` of `out` on if
    `at` >= 0.
    """
    s0, s1 = start[q], start[q + 1]
    lq = s1 - s0
    shift = np.uint64(64 - bits)
    f, r, run, found = np.uint64(0), np.uint64(0), 0, 0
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
        h = _mix(key) >> shift
        if not (words[h >> SIX] >> (h & LOW6)) & ONE:
            continue
        j = np.searchsorted(keys, key)
        while j < len(keys) and keys[j] == key:
            e = entry[j]
            j += 1
            t, suffix = e >> 1, (e & 1) == 1
            if t == q:
                continue
            t0, t1 = start[t], start[t + 1]
            lt = t1 - t0
            rc = (forward[e] == 1) != (f <= r)
            offset = p + 1 - K - (lt - K if suffix != rc else 0)
            lo, hi = max(offset, 0), min(offset + lt, lq)
            if hi - lo < min_overlap:
                continue
            inside, holds = offset >= 0 and offset + lt <= lq, offset <= 0 and offset + lt >= lq
            # Every overlap is met two or four times: keep one meeting.
            if inside and holds:  # the same span
                keep = q < t and not suffix
            elif holds:  # met as a containment when t is scanned
                keep = False
            elif inside:  # met by both ends of t
                keep = not suffix
            else:  # a dovetail, met once from each side
                keep = q < t
            if not keep:
                continue
            same = True
            for x in range(lo, hi):
                c = seq[s0 + x]
                if c > 3 or c != _base(seq, t0, t1, rc, x - offset):
                    same = False
                    break
            if same:
                if at >= 0:
                    out[at + found, 0], out[at + found, 1] = q, t
                    out[at + found, 2], out[at + found, 3] = offset, rc
                found += 1
    return found


@njit(parallel=True, cache=True)
def _overlaps(seq, start, keys, entry, forward, words, bits, min_overlap):
    n = len(start) - 1
    nothing = np.zeros((0, 4), dtype=np.int64)
    count = np.zeros(n + 1, dtype=np.int64)
    for q in prange(n):
        count[q + 1] = _scan(q, seq, start, keys, entry, forward, words, bits, min_overlap,
                             nothing, -1)  # fmt: skip
    at = np.cumsum(count)
    out = np.empty((at[n], 4), dtype=np.int64)
    for q in prange(n):
        if count[q + 1]:
            _scan(q, seq, start, keys, entry, forward, words, bits, min_overlap, out, at[q])
    return out


# --- 2-3. ambiguous ends and links ------------------------------------------------------------


@njit(cache=True)
def _neighbours(pairs, start):
    """Both directions of every overlap, per contig: (other, its offset in this one, strand)."""
    n = len(start) - 1
    first = np.zeros(n + 1, dtype=np.int64)
    for k in range(len(pairs)):
        first[pairs[k, 0] + 1] += 1
        first[pairs[k, 1] + 1] += 1
    first = np.cumsum(first)
    fill = first.copy()
    near = np.empty((2 * len(pairs), 3), dtype=np.int64)
    for k in range(len(pairs)):
        q, t, offset, rc = pairs[k, 0], pairs[k, 1], pairs[k, 2], pairs[k, 3]
        lq, lt = start[q + 1] - start[q], start[t + 1] - start[t]
        near[fill[q], 0], near[fill[q], 1], near[fill[q], 2] = t, offset, rc
        fill[q] += 1
        back = offset + lt - lq if rc else -offset
        near[fill[t], 0], near[fill[t], 1], near[fill[t], 2] = q, back, rc
        fill[t] += 1
    return first, near


@njit(cache=True)
def _is_ambiguous(i, right, seq, start, sample, first, near):
    li = start[i + 1] - start[i]
    far, reach = -1, 0
    for a in range(first[i], first[i + 1]):
        j, offset = near[a, 0], near[a, 1]
        beyond = offset + start[j + 1] - start[j] - li if right else -offset
        if beyond <= 0:
            continue
        if sample[j] == sample[i]:
            return True
        for b in range(first[i], a):
            o, off = near[b, 0], near[b, 1]
            e = off + start[o + 1] - start[o] - li if right else -off
            if e > 0 and sample[o] == sample[j]:
                return True
        if beyond > reach:
            far, reach = a, beyond
    if far < 0:
        return False
    f, foff, frc = near[far, 0], near[far, 1], near[far, 2] == 1
    for a in range(first[i], first[i + 1]):
        j, offset, rc = near[a, 0], near[a, 1], near[a, 2] == 1
        beyond = offset + start[j + 1] - start[j] - li if right else -offset
        if beyond <= 0 or a == far:
            continue
        for d in range(min(beyond, reach, COMPARE)):
            p = li + d if right else -1 - d
            x = _base(seq, start[j], start[j + 1], rc, p - offset)
            if x != _base(seq, start[f], start[f + 1], frc, p - foff):
                return True
    return False


@njit(parallel=True, cache=True)
def _ambiguous(seq, start, sample, first, near):
    n = len(start) - 1
    out = np.zeros((n, 2), dtype=np.bool_)
    for i in prange(n):
        if first[i + 1] > first[i]:
            out[i, 0] = _is_ambiguous(i, False, seq, start, sample, first, near)
            out[i, 1] = _is_ambiguous(i, True, seq, start, sample, first, near)
    return out


@njit(cache=True)
def _accept(pairs, start, sample, blocked):
    keep = np.zeros(len(pairs), dtype=np.bool_)
    inside = 0
    for k in range(len(pairs)):
        q, t, offset, rc = pairs[k, 0], pairs[k, 1], pairs[k, 2], pairs[k, 3]
        lq, lt = start[q + 1] - start[q], start[t + 1] - start[t]
        left, right = (1, 0) if rc else (0, 1)  # t's ends that point left and right on q
        if offset >= 0 and offset + lt <= lq:
            keep[k] = (
                (offset == 0 or not blocked[t, left])
                and (offset + lt == lq or not blocked[t, right])
                and sample[q] != sample[t]
            )
            inside += keep[k]
        elif offset > 0:
            keep[k] = not blocked[q, 1] and not blocked[t, left]
        else:
            keep[k] = not blocked[q, 0] and not blocked[t, right]
    return keep, inside


# --- 4. layout ------------------------------------------------------------------------------


@njit(cache=True)
def _layout(order, start, first, near):
    n = len(start) - 1
    piece = np.full(n, -1, dtype=np.int64)
    offset = np.zeros(n, dtype=np.int64)
    reverse = np.zeros(n, dtype=np.bool_)
    low, span = np.zeros(n, dtype=np.int64), np.zeros(n, dtype=np.int64)
    queue = np.empty(n, dtype=np.int64)
    count = conflicts = 0
    for s in order:
        if piece[s] >= 0:
            continue
        piece[s] = count
        queue[0] = s
        head, tail, lo, hi = 0, 1, 0, start[s + 1] - start[s]
        while head < tail:
            i = queue[head]
            head += 1
            li = start[i + 1] - start[i]
            for a in range(first[i], first[i + 1]):
                j, off, rc = near[a, 0], near[a, 1], near[a, 2] == 1
                lj = start[j + 1] - start[j]
                at = offset[i] + li - off - lj if reverse[i] else offset[i] + off
                strand = reverse[i] != rc
                if piece[j] < 0:
                    piece[j], offset[j], reverse[j] = count, at, strand
                    queue[tail] = j
                    tail += 1
                    lo, hi = min(lo, at), max(hi, at + lj)
                elif offset[j] != at or reverse[j] != strand:
                    conflicts += 1
        low[count], span[count] = lo, hi - lo
        count += 1
    for i in range(n):
        offset[i] -= low[piece[i]]
    return piece, offset, reverse, span[:count].copy(), conflicts


def _filter_bits(keys: np.ndarray) -> int:
    return int(np.clip(int(np.ceil(np.log2(max(len(keys), 1) * 128))), 10, 36))


def link(
    contigs: Contigs,
    min_overlap: int = K,
    threads: int | None = None,
    eps: float = 0.0,
    hang: int | None = None,
) -> Pieces:
    """Merge the contigs of all samples into pieces (module docstring).

    `eps` = 0 links on exact overlaps (D045); `eps` > 0 tolerates that rate of edits (E066),
    not counting edits within `hang` bases of a contig end (default `HANG`).
    """
    if min_overlap < K:
        raise ValueError(f"min_overlap must be at least {K}")
    if not 0 <= eps < 1:
        raise ValueError(f"eps must be in [0, 1), not {eps}")
    if threads:
        set_num_threads(min(threads, numba_config.NUMBA_NUM_THREADS))
    if eps > 0:
        return _link_tolerant(contigs, min_overlap, eps, HANG if hang is None else hang)
    seq, start, sample = contigs.seq, contigs.start, contigs.sample
    key, forward, valid = _end_kmers(seq, start)
    entry = np.flatnonzero(valid)
    entry = entry[np.argsort(key[entry], kind="stable")]
    keys = key[entry]
    bits = _filter_bits(keys)
    words = _build_filter(keys, bits)
    pairs = _overlaps(seq, start, keys, entry, forward, words, bits, min_overlap)
    del key, keys, entry, words
    first, near = _neighbours(pairs, start)
    blocked = _ambiguous(seq, start, sample, first, near)
    keep, inside = _accept(pairs, start, sample, blocked)
    del first, near
    stats = {"overlaps": len(pairs), "ambiguous_ends": int(blocked.sum())}
    return _pieces(contigs, pairs[keep], int(inside), stats)


def _pieces(contigs: Contigs, links: np.ndarray, inside: int, stats: dict) -> Pieces:
    """Lay out the pieces that the accepted links make; number them longest first."""
    start = contigs.start
    n = len(contigs.sample)
    first, near = _neighbours(links, start)
    order = np.lexsort((np.arange(n), -contigs.length))
    piece, offset, reverse, span, conflicts = _layout(order, start, first, near)
    rank = np.lexsort((np.arange(len(span)), -span))
    number = np.empty(len(span), dtype=np.int64)
    number[rank] = np.arange(len(span))
    piece = number[piece]
    stats = {
        "contigs": n,
        **stats,
        "links": len(links),
        "containments": inside,
        "layout_conflicts": int(conflicts),
        "pieces": len(span),
        "pieces_of_several_contigs": int((np.bincount(piece) > 1).sum()),
    }
    return Pieces(piece, offset, reverse, span[rank], stats)


# --- tolerant linking (E066) ------------------------------------------------------------------

SEEDS, STEP = 8, 16  # seeds per contig end, every STEP bases from it
BAND, LOOK = 8, 12  # longest indel; bases looked ahead to choose a substitution or an indel
HANG = 10  # bases at a contig end whose edits are not counted
TABLE = 1 << 16  # hash set of placements per parallel task
TASKS = 4096  # parallel tasks over the contigs


@njit(cache=True)
def _budget(eps, n):
    """Edits allowed over n compared bases."""
    return int(eps * n)


@njit(parallel=True, cache=True)
def _seed_kmers(seq, start):
    """Up to SEEDS canonical 31-mers per contig end: code, strand, validity, position."""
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
def _shift(seq, a0, a1, arc, b0, b1, brc, i, j, stop_a, stop_b, step):
    """At a difference: the shift (d, side) whose next LOOK bases agree best.

    d = 0 is a substitution; otherwise an indel of d bases in a (side 0) or b (side 1).
    `step` is +1 walking forward, -1 walking back (then stops are exclusive lower bounds).
    """
    best, best_d, best_side = -1, 0, 0
    for d in range(BAND + 1):
        for side in range(2 if d else 1):
            score = 0
            for k in range(LOOK):
                u = i + step * ((d if side == 0 else 0) + k + (1 if d == 0 else 0))
                v = j + step * ((d if side == 1 else 0) + k + (1 if d == 0 else 0))
                if (step > 0 and (u >= stop_a or v >= stop_b)) or (
                    step < 0 and (u <= stop_a or v <= stop_b)
                ):
                    break
                xu = _base(seq, a0, a1, arc, u)
                if xu < 4 and xu == _base(seq, b0, b1, brc, v):
                    score += 1
            if score > best:
                best, best_d, best_side = score, d, side
    return best_d, best_side


@njit(cache=True)
def _walk(seq, start, a, b, rc, ia, ib, stop_a, stop_b, limit, hang):
    """Greedy banded alignment of a (forward) and b (strand rc) from (ia, ib).

    Walks until stop_a in a or stop_b in b (exclusive). Returns (end in a, end in b, edits
    counted); edits within `hang` bases of the start or of either stop are not counted. Stops
    early once the counted edits exceed `limit`.
    """
    a0, a1, b0, b1 = start[a], start[a + 1], start[b], start[b + 1]
    i, j, edits = ia, ib, 0
    while i < stop_a and j < stop_b:
        x = seq[a0 + i]
        y = _base(seq, b0, b1, rc, j)
        if x == y and x < 4:
            i += 1
            j += 1
            continue
        d, side = _shift(seq, a0, a1, False, b0, b1, rc, i, j, stop_a, stop_b, 1)
        if not ((i - ia < hang) or (stop_a - i <= hang) or (stop_b - j <= hang)):
            edits += 1
            if edits > limit:
                return i, j, edits
        if d == 0:
            i += 1
            j += 1
        elif side == 0:
            i += d
        else:
            j += d
    return i, j, edits


@njit(cache=True)
def _scan_tolerant(q, seq, start, keys, entry, forward, pos, words, bits, min_overlap, eps, hang,
                   table, used, out, at):  # fmt: skip
    """Verified overlaps of q with the contigs whose seeds it holds; written from row `at` of
    `out` (q, t, offset of t in q at the overlap's start, strand, length, edits) if at >= 0.

    Each placement (contig, strand, offset bucket of 2 x BAND bases) is verified once per q:
    `table` is a hash set of placements and `used` lists its filled slots, so that both are
    emptied after q. If half the table fills, it is emptied early and a placement may be
    verified twice; `_unique` removes duplicates.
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
        h = _mix(key) >> shift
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
            slot = np.int64(_mix(np.uint64(packed)) % np.uint64(size))
            while table[slot] != -1 and table[slot] != packed:
                slot = (slot + 1) % size
            if table[slot] == packed:
                continue
            if 2 * filled >= size:  # empty the set early
                for u in range(filled):
                    table[used[u]] = -1
                filled = 0
                slot = np.int64(_mix(np.uint64(packed)) % np.uint64(size))
            table[slot] = packed
            used[filled] = slot
            filled += 1
            ia, ib = (offset, 0) if offset >= 0 else (0, -offset)
            span = min(lq - ia, lt - ib)
            i_, j_, edits = _walk(seq, start, q, t, rc, ia, ib, lq, lt, _budget(eps, span), hang)
            n = i_ - ia
            if (i_ < lq and j_ < lt) or n < min_overlap or edits > _budget(eps, n):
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
def _overlaps_of(queries, seq, start, keys, entry, forward, pos, words, bits, min_overlap, eps,
                 hang):  # fmt: skip
    """`_scan_tolerant`'s rows for every listed query contig, in parallel tasks."""
    m = len(queries)
    chunk = max(1, (m + TASKS - 1) // TASKS)
    chunks = (m + chunk - 1) // chunk
    count = np.zeros(m + 1, dtype=np.int64)
    nothing = np.zeros((0, 6), dtype=np.int64)
    for c in prange(chunks):
        table = np.full(TABLE, -1, dtype=np.int64)
        used = np.empty(TABLE // 2 + 1, dtype=np.int64)
        for k in range(c * chunk, min(m, (c + 1) * chunk)):
            count[k + 1] = _scan_tolerant(queries[k], seq, start, keys, entry, forward, pos,
                                          words, bits, min_overlap, eps, hang, table, used,
                                          nothing, -1)  # fmt: skip
    at = np.cumsum(count)
    out = np.empty((at[m], 6), dtype=np.int64)
    for c in prange(chunks):
        table = np.full(TABLE, -1, dtype=np.int64)
        used = np.empty(TABLE // 2 + 1, dtype=np.int64)
        for k in range(c * chunk, min(m, (c + 1) * chunk)):
            if count[k + 1]:
                _scan_tolerant(queries[k], seq, start, keys, entry, forward, pos, words, bits,
                               min_overlap, eps, hang, table, used, out, at[k])  # fmt: skip
    return out


@njit(parallel=True, cache=True)
def _as_pairs(out, start):
    """Rows (q, t, offset, strand, ...) rewritten as (a, b, offset of b in a, ...) with a < b."""
    for k in prange(len(out)):
        q, t = out[k, 0], out[k, 1]
        if q > t:
            lq, lt = start[q + 1] - start[q], start[t + 1] - start[t]
            o = out[k, 2]
            out[k, 0], out[k, 1] = t, q
            out[k, 2] = o + lt - lq if out[k, 3] else -o
    return out


def _unique(rows: np.ndarray) -> np.ndarray:
    """One overlap per pair and strand within BAND bases of offset."""
    if not len(rows):
        return rows
    pair = (rows[:, 0] << 27) ^ (rows[:, 1] << 1) ^ rows[:, 3]  # a, b < 2**26
    order = np.argsort(rows[:, 2], kind="stable")
    order = order[np.argsort(pair[order], kind="stable")]
    c = rows[order]
    same = (c[1:, 0] == c[:-1, 0]) & (c[1:, 1] == c[:-1, 1]) & (c[1:, 3] == c[:-1, 3])
    near = same & (np.abs(c[1:, 2] - c[:-1, 2]) <= BAND)
    return c[np.concatenate([[True], ~near])]


@njit(cache=True)
def _differ(seq, start, j, joff, jrc, f, foff, frc, li, right, n, eps, hang):
    """Do contigs j and f, placed on contig i (length li), disagree over n bases beyond its end?

    Their sequences beyond the end are walked together, as in verification; edits within
    `hang` bases of where either walk stops are not counted.
    """
    a0, a1, b0, b1 = start[j], start[j + 1], start[f], start[f + 1]
    step = 1 if right else -1
    if right:
        i_, j_ = li - joff, li - foff
        stop_a, stop_b = min(a1 - a0, i_ + n), min(b1 - b0, j_ + n)
    else:
        i_, j_ = -joff - 1, -foff - 1
        stop_a, stop_b = max(-1, i_ - n), max(-1, j_ - n)
    edits = 0
    while (i_ < stop_a and j_ < stop_b) if right else (i_ > stop_a and j_ > stop_b):
        x = _base(seq, a0, a1, jrc, i_)
        y = _base(seq, b0, b1, frc, j_)
        if x == y and x < 4:
            i_ += step
            j_ += step
            continue
        if abs(stop_a - i_) > hang and abs(stop_b - j_) > hang:
            edits += 1
            if edits > _budget(eps, n):
                return True
        d, side = _shift(seq, a0, a1, jrc, b0, b1, frc, i_, j_, stop_a, stop_b, step)
        if d == 0:
            i_ += step
            j_ += step
        elif side == 0:
            i_ += step * d
        else:
            j_ += step * d
    return False


@njit(cache=True)
def _is_ambiguous_tolerant(i, right, seq, start, first, near, eps, hang):
    """Two contigs reaching more than `hang` bases over i's end differ by more than eps."""
    li = start[i + 1] - start[i]
    far, reach = -1, 0
    for a in range(first[i], first[i + 1]):
        j, offset = near[a, 0], near[a, 1]
        beyond = offset + start[j + 1] - start[j] - li if right else -offset
        if beyond > max(hang, reach):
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
def _ambiguous_tolerant(seq, start, first, near, eps, hang):
    n = len(start) - 1
    out = np.zeros((n, 2), dtype=np.bool_)
    for i in prange(n):
        if first[i + 1] > first[i]:
            out[i, 0] = _is_ambiguous_tolerant(i, False, seq, start, first, near, eps, hang)
            out[i, 1] = _is_ambiguous_tolerant(i, True, seq, start, first, near, eps, hang)
    return out


def _seed_index(contigs: Contigs, min_length: int = 0, max_length: int | None = None):
    """Seeds of contigs within the length range, sorted, with their filter."""
    key, forward, valid, pos = _seed_kmers(contigs.seq, contigs.start)
    ok = valid.astype(bool)
    if min_length or max_length is not None:
        owner = contigs.length[np.arange(len(valid)) // (2 * SEEDS)]
        ok &= owner >= min_length
        if max_length is not None:
            ok &= owner <= max_length
    entry = np.flatnonzero(ok)
    entry = entry[np.argsort(key[entry], kind="stable")]
    keys = key[entry]
    bits = _filter_bits(keys)
    return keys, entry, forward, pos, _build_filter(keys, bits), bits


def _link_tolerant(contigs: Contigs, min_overlap: int, eps: float, hang: int) -> Pieces:
    seq, start, sample = contigs.seq, contigs.start, contigs.sample
    n = len(sample)
    if n >= 1 << 26:
        raise ValueError("tolerant linking takes fewer than 2**26 contigs")
    keys, entry, forward, pos, words, bits = _seed_index(contigs)
    every = np.arange(n, dtype=np.int64)
    rows = _overlaps_of(every, seq, start, keys, entry, forward, pos, words, bits, min_overlap,
                        float(eps), int(hang))  # fmt: skip
    rows = _unique(_as_pairs(rows, start))
    del keys, entry, forward, pos, words
    pairs = rows[:, :4].copy()
    # The decisions expect a containment as (container, contained).
    la, lb = contigs.length[pairs[:, 0]], contigs.length[pairs[:, 1]]
    inner = (pairs[:, 2] <= 0) & (pairs[:, 2] + lb >= la) & ~((pairs[:, 2] == 0) & (la == lb))
    back = np.where(pairs[:, 3] == 1, pairs[:, 2] + lb - la, -pairs[:, 2])
    pairs[inner, 0], pairs[inner, 1], pairs[inner, 2] = (
        pairs[inner, 1].copy(),
        pairs[inner, 0].copy(),
        back[inner],
    )
    first, near = _neighbours(pairs, start)
    blocked = _ambiguous_tolerant(seq, start, first, near, float(eps), int(hang))
    del first, near
    keep, _ = _accept(pairs, start, sample, blocked)
    keep &= sample[pairs[:, 0]] != sample[pairs[:, 1]]  # links across samples only
    length = contigs.length
    inside = keep & (pairs[:, 2] >= 0) & (pairs[:, 2] + length[pairs[:, 1]] <= length[pairs[:, 0]])
    stats = {
        "eps": float(eps),
        "overlaps": len(pairs),
        "overlaps_with_edits": int((rows[:, 5] > 0).sum()),
        "ambiguous_ends": int(blocked.sum()),
    }
    return _pieces(contigs, pairs[keep], int(inside.sum()), stats)


def calibrate(contigs: Contigs, threads: int | None = None, *, emax: float = 0.10,
              queries: int = 20_000, seed: int = 0, min_length: int = 300,
              max_length: int = 3000, hang: int = HANG) -> dict:  # fmt: skip
    """Truth-free: how far apart contigs of one locus from two samples are, in this input.

    Up to `queries` random contigs of at least `min_length` bp are scanned at tolerance `emax`
    for contigs of `min_length` to `max_length` bp (only theirs are indexed, which bounds each
    verification). Those of other samples found inside them give the divergence (edits per
    base) quantiles and the share without any edit; quantiles are NaN without containments.
    """
    if threads:
        set_num_threads(min(threads, numba_config.NUMBA_NUM_THREADS))
    seq, start, sample, length = contigs.seq, contigs.start, contigs.sample, contigs.length
    keys, entry, forward, pos, words, bits = _seed_index(contigs, min_length, max_length)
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


def tolerance(contigs: Contigs, scale: float, threads: int | None = None) -> tuple[float, dict]:
    """eps for `link`: `scale` x the 10th percentile of `calibrate`'s divergence (0 if none)."""
    if scale <= 0:
        return 0.0, {}
    record = calibrate(contigs, threads=threads)
    q10 = record["q10"]
    eps = float(scale * q10) if q10 == q10 else 0.0  # no containments: exact linking
    return min(eps, 0.5), record | {"eps": min(eps, 0.5)}


# --- what the binner needs from the pieces ------------------------------------------------------


@njit(cache=True)
def _write(seq, start, members, offset, reverse, out):
    """Lay the members' bases into `out`, the longest last so that it wins (they agree)."""
    letters = np.array([65, 67, 71, 84, 78], dtype=np.uint8)
    for i in members[::-1]:
        lo, hi = start[i], start[i + 1]
        for p in range(hi - lo):
            out[offset[i] + p] = letters[_base(seq, lo, hi, reverse[i], p)]


def sequences(contigs: Contigs, pieces: Pieces, chosen: np.ndarray) -> list[str]:
    """The sequence of each chosen piece (an index array)."""
    order = np.lexsort((-contigs.length, pieces.piece))
    first = np.searchsorted(pieces.piece[order], np.arange(len(pieces.span) + 1))
    out = []
    for p in chosen:
        text = np.full(pieces.span[p], 78, dtype=np.uint8)
        members = order[first[p] : first[p + 1]]
        _write(contigs.seq, contigs.start, members, pieces.offset, pieces.reverse, text)
        out.append(text.tobytes().decode("ascii"))
    return out


def depth(contigs: Contigs, pieces: Pieces, rows: np.ndarray, plain: Iterable[int]) -> np.ndarray:
    """Each piece's depth per column, from its contigs' depth rows (contigs x columns).

    Plain columns (`plain`: their indices) split a read over every contig it ties for, so a
    piece's bases are the sum of its contigs' and go over its own length. The other columns
    hold per-assembly EM depth, where each assembly gives its own estimate of the same
    quantity: they are averaged over the piece's contigs, weighted by length.
    """
    k = len(pieces.span)
    length = contigs.length.astype(np.float64)
    total = np.bincount(pieces.piece, length, k)
    plain = set(plain)
    out = np.empty((k, rows.shape[1]))
    for c in range(rows.shape[1]):
        over = pieces.span if c in plain else total
        out[:, c] = np.bincount(pieces.piece, length * rows[:, c], k) / over
    return out
