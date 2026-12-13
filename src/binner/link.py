"""Cross-sample linking: pieces of genomes that no single sample covers (E065).

Purpose. In multi-split data each sample is assembled alone. A genome at 1-2x coverage breaks
at different random places in each sample, so its contigs are too short to bin in any of
them, but another sample's contig often spans the gap. This module merges the contigs of
all samples along unambiguous exact overlaps into *pieces*: a virtual co-assembly. v0 then
bins the pieces that its per-sample bins leave unexplained (`binner.pipeline`, `pooled`).

Inputs: the concatenated assemblies (FASTA; every contig, whatever its length) and the
separator between sample and contig name. Truth-free and reference-free.

Method (`link`).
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

Outputs: `Pieces`: per contig its piece, offset and strand, per piece its length; pieces are
numbered by length, longest first. `sequences` writes out chosen pieces, `depth` gives each
piece its depth in every sample.

Scale: CAMI II marine's 18 million contigs (10.4 Gbp) need about 25 GB and a few minutes on
16 threads. The compiled loops are numba; E065's Rust prototype gives the same pieces.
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


def link(contigs: Contigs, min_overlap: int = K, threads: int | None = None) -> Pieces:
    """Merge the contigs of all samples into pieces (module docstring)."""
    if min_overlap < K:
        raise ValueError(f"min_overlap must be at least {K}")
    if threads:
        set_num_threads(min(threads, numba_config.NUMBA_NUM_THREADS))
    seq, start, sample = contigs.seq, contigs.start, contigs.sample
    n = len(sample)
    key, forward, valid = _end_kmers(seq, start)
    entry = np.flatnonzero(valid)
    entry = entry[np.argsort(key[entry], kind="stable")]
    keys = key[entry]
    bits = int(np.clip(int(np.ceil(np.log2(max(len(keys), 1) * 128))), 10, 36))
    words = _build_filter(keys, bits)
    pairs = _overlaps(seq, start, keys, entry, forward, words, bits, min_overlap)
    del key, keys, entry, words
    first, near = _neighbours(pairs, start)
    blocked = _ambiguous(seq, start, sample, first, near)
    keep, inside = _accept(pairs, start, sample, blocked)
    del first, near
    links = pairs[keep]
    first, near = _neighbours(links, start)
    length = contigs.length
    order = np.lexsort((np.arange(n), -length))
    piece, offset, reverse, span, conflicts = _layout(order, start, first, near)
    rank = np.lexsort((np.arange(len(span)), -span))
    number = np.empty(len(span), dtype=np.int64)
    number[rank] = np.arange(len(span))
    piece = number[piece]
    stats = {
        "contigs": n,
        "overlaps": len(pairs),
        "ambiguous_ends": int(blocked.sum()),
        "links": len(links),
        "containments": int(inside),
        "layout_conflicts": int(conflicts),
        "pieces": len(span),
        "pieces_of_several_contigs": int((np.bincount(piece) > 1).sum()),
    }
    return Pieces(piece, offset, reverse, span[rank], stats)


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
