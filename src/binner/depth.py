"""Per-sample depth from a stock mapper's SAM: tied placements and per-assembly EM (E060).

Purpose. On multi-split data (several samples' assemblies concatenated, each sample's
reads mapped once to the concatenation) v0's working depth has two columns per sample
(D037):
- *plain*: each read's bases split 1/n over the n placements tied for its best score
  (strobealign `--aemb`'s depth, the dataset cards' depth);
- *asm-em*: every assembly holding a tied placement receives the read's full bases, split
  among that assembly's placements by EM on the contigs' abundances (E058's `asm-em`).

This module makes both from SAM with secondary alignments, with ties by alignment score
(the AS tag), so stock tools suffice:

    strobealign -p -U -N -1 --st 1.0 -M 100 concat.fa reads.fq.gz \\
        | binner depth sample --name S0 --out-prefix depth/S0

Stage 1, `sam_classes`: SAM -> equivalence classes.
- A template's records must be consecutive (same QNAME), as mappers write them.
  Unmapped (FLAG 0x4) and supplementary (0x800) records are ignored.
- A placement is a mate-1 record with the mate-2 record it names (RNEXT/PNEXT both ways),
  or one mapped mate with no mapped partner; a single-end read's record is a placement.
- A placement's score is the sum of its mates' AS (0 where absent). The template keeps
  the placements with the best score.
- Bases are read lengths: the SEQ length of the mate's primary record, else the query
  length of its CIGAR.
- If every kept placement has both mates in one assembly (the contig name's prefix before
  the separator), the template is one pair class (placements `(c1, c2)`, bases
  `(b1, b2)`). Otherwise each mate is a single-read class over its own kept placements
  (`(c, c)`, bases `(b, 0)`), as strobealign's `--aemb` does for reads it does not pair.
- Templates with the same sorted placements share a class; their bases add up.

Halves (E072, `--halves`): each contig's first `len // 2` bases and the rest, as SemiBin2's
`split_contigs`. While classes are made, each kept placement's mate adds its share of the
template's bases (exactly as plain depth splits them) to the half holding the mate's alignment
midpoint (POS plus half the CIGAR's reference length). The two halves' bases add up to the
plain depth's. They replace a second mapping to a FASTA of halves (SemiBin2's route, E047).

Stage 2, `depth_columns`: classes -> plain and asm-em depth (bases per bp).
- plain: a class's bases split 1/n over all its placements.
- asm-em (E058): the placements grouped by assembly; each group receives the class's full
  bases. A one-placement group is fixed. Inside larger groups a placement's share is
  proportional to sqrt(theta(c1) * theta(c2)), theta being the contig's bases per bp (an
  even split if all are 0). EM starts at the per-assembly 1/n split and stops when the
  bases it moves change by less than `tolerance` x all bases between two iterations (half
  the L1 difference), or after `max_iterations`. Each assembly is one parallel task on its
  own block of contigs, so the result does not depend on the thread count.

File contracts.
- Classes file (gzipped TSV, E057's format, read by E058's Rust `asm-em`): one class per
  line, `b1<TAB>b2<TAB>c1,c2,c1,c2,...` with contig indices in the SAM header's order.
- Sample depth file (TSV): `contig_id<TAB><name><TAB><name>_asm_em`, header order.
- Statistics (JSON): templates, records, kept placements per template (a histogram, to
  see when the mapper's cap binds), split templates, contig count and a digest of the
  contig names.
- `merge_tables` writes the D037 layout: `contig_id`, every sample's plain column, then
  every sample's asm-em column.

The SAM is parsed in chunks by numba-compiled code; a sample of 600 million records takes
minutes, not hours.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO

import numba
import numpy as np
from numba import njit, prange, types
from numba.typed import Dict

_FNV_OFFSET = np.uint64(0xCBF29CE484222325)
_FNV_PRIME = np.uint64(0x100000001B3)
_MIX1 = np.uint64(0xBF58476D1CE4E5B9)
_MIX2 = np.uint64(0x94D049BB133111EB)
_GOLDEN = np.uint64(0x9E3779B97F4A7C15)
_SHIFT32 = np.uint64(32)
_LOW32 = np.uint64(0xFFFFFFFF)
_BYTE = np.uint64(0xFF)
_KEY_TYPE = types.UniTuple(types.uint64, 2)
HIST_BINS = 257  # kept placements per template: 0..255, then 256 for 256 or more

# Indices into the parser's state vector.
_N_CLASSES, _N_PL, _TEMPLATES, _RECORDS, _UNMAPPED_T, _SPLIT_T = 0, 1, 2, 3, 4, 5
_DROPPED, _NO_AS, _SINGLE_T, _KEPT = 6, 7, 8, 9
_STATE = 10


# --- hashing and number parsing (numba) ---------------------------------------------------


@njit(cache=True)
def _hash_bytes(buf, start, end):
    """FNV-1a (64-bit) of buf[start:end]."""
    h = _FNV_OFFSET
    for i in range(start, end):
        h ^= np.uint64(buf[i])
        h *= _FNV_PRIME
    return h


@njit(cache=True)
def _hash_names(buf, offsets):
    out = np.empty(len(offsets) - 1, dtype=np.uint64)
    for k in range(len(offsets) - 1):
        out[k] = _hash_bytes(buf, offsets[k], offsets[k + 1])
    return out


@njit(cache=True)
def _mix(x):
    x ^= x >> np.uint64(30)
    x *= _MIX1
    x ^= x >> np.uint64(27)
    x *= _MIX2
    x ^= x >> np.uint64(31)
    return x


@njit(cache=True)
def _hash_keys(keys, m):
    """Two independent 64-bit hashes of keys[:m] (a 128-bit class key)."""
    h1 = _FNV_OFFSET
    h2 = _GOLDEN ^ np.uint64(m)
    for i in range(m):
        k = np.uint64(keys[i])
        for b in range(8):
            h1 ^= (k >> np.uint64(8 * b)) & _BYTE
            h1 *= _FNV_PRIME
        h2 = _mix(h2 ^ k) + _GOLDEN
    return h1, h2


@njit(cache=True)
def _parse_int(buf, start, end):
    v = 0
    neg = False
    i = start
    if i < end and buf[i] == 45:  # '-'
        neg = True
        i += 1
    while i < end:
        v = v * 10 + (buf[i] - 48)
        i += 1
    return -v if neg else v


@njit(cache=True)
def _cigar_query_length(buf, start, end):
    """Query length of a CIGAR: the lengths of its M, I, S, = and X operations."""
    total = 0
    n = 0
    for i in range(start, end):
        c = buf[i]
        if 48 <= c <= 57:
            n = n * 10 + (c - 48)
        else:
            if c == 77 or c == 73 or c == 83 or c == 61 or c == 88:  # M I S = X
                total += n
            n = 0
    return total


@njit(cache=True)
def _cigar_ref_length(buf, start, end):
    """Reference length of a CIGAR: the lengths of its M, D, N, = and X operations."""
    total = 0
    n = 0
    for i in range(start, end):
        c = buf[i]
        if 48 <= c <= 57:
            n = n * 10 + (c - 48)
        else:
            if c == 77 or c == 68 or c == 78 or c == 61 or c == 88:  # M D N = X
                total += n
            n = 0
    return total


@njit(cache=True)
def _add_halves(rec, rs, cs, count, bases, cut, half_b):
    """Add bases / count to the half (of contig cs[i]) holding record rs[i]'s midpoint."""
    for i in range(count):
        c = cs[i]
        if c >= 0:
            h = 0 if rec[rs[i], _F_MID] < cut[c] else 1
            half_b[c, h] += bases / count


@njit(cache=True)
def _build_name_table(hashes):
    """Open-addressing table of the contig names' hashes: (slot hashes, slot indices).

    Returns a table of size 0 if two names share a hash.
    """
    size = 1
    while size < 2 * len(hashes):
        size *= 2
    slot_hash = np.zeros(size, dtype=np.uint64)
    slot_index = np.full(size, -1, dtype=np.int64)
    mask = np.uint64(size - 1)
    for i in range(len(hashes)):
        j = hashes[i] & mask
        while slot_index[j] >= 0:
            if slot_hash[j] == hashes[i]:
                return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=np.int64)
            j = (j + np.uint64(1)) & mask
        slot_hash[j] = hashes[i]
        slot_index[j] = i
    return slot_hash, slot_index


@njit(cache=True)
def _lookup(buf, start, end, slot_hash, slot_index):
    """Contig index of the name buf[start:end]; -1 for '*', -2 for '=', -3 if unknown."""
    if end - start == 1:
        if buf[start] == 42:  # '*'
            return -1
        if buf[start] == 61:  # '='
            return -2
    h = _hash_bytes(buf, start, end)
    mask = np.uint64(len(slot_hash) - 1)
    j = h & mask
    while slot_index[j] >= 0:
        if slot_hash[j] == h:
            return slot_index[j]
        j = (j + np.uint64(1)) & mask
    return -3


# --- templates -> classes (numba) ----------------------------------------------------------

# Record fields in the per-template scratch array.
_F_FLAG, _F_REF, _F_POS, _F_NEXT, _F_PNEXT, _F_AS, _F_QLEN, _F_HAS_AS, _F_MID = range(9)
_N_FIELDS = 9


@njit(cache=True)
def _add_class(keys, m, b1, b2, table, cls_b, cls_start, pl, state):
    keys_sorted = np.sort(keys[:m])
    h = _hash_keys(keys_sorted, m)
    if h in table:
        cid = table[h]
    else:
        cid = state[_N_CLASSES]
        table[h] = cid
        start = state[_N_PL]
        cls_start[cid] = start
        for i in range(m):
            pl[start + i] = keys_sorted[i]
        state[_N_PL] = start + m
        cls_start[cid + 1] = start + m
        cls_b[cid, 0] = 0.0
        cls_b[cid, 1] = 0.0
        state[_N_CLASSES] = cid + 1
    cls_b[cid, 0] += b1
    cls_b[cid, 1] += b2


@njit(cache=True)
def _finish_template(rec, k, asm, table, cls_b, cls_start, pl, state, hist, scratch, cut,
                     half_b):  # fmt: skip
    """Turn one template's records rec[:k] into classes (see the module docstring)."""
    state[_TEMPLATES] += 1
    len1 = 0
    len2 = 0
    paired = False
    for r in range(k):
        flag = rec[r, _F_FLAG]
        if flag & 1:
            paired = True
        mate2 = (flag & 0x80) != 0
        if not flag & 0x900:  # primary: not secondary, not supplementary
            if mate2:
                if len2 == 0:
                    len2 = rec[r, _F_QLEN]
            elif len1 == 0:
                len1 = rec[r, _F_QLEN]
    for r in range(k):  # no primary length (other mappers): any record's query length
        mate2 = (rec[r, _F_FLAG] & 0x80) != 0
        if mate2 and len2 == 0:
            len2 = rec[r, _F_QLEN]
        elif not mate2 and len1 == 0:
            len1 = rec[r, _F_QLEN]
    # Placements: (score, c1, c2) with -1 for a missing mate.
    used = scratch[0]
    score = scratch[1]
    c1s = scratch[2]
    c2s = scratch[3]
    r1s = scratch[5]  # each placement's records (E072's halves)
    r2s = scratch[6]
    for r in range(k):
        used[r] = 0
    n = 0
    for r in range(k):
        flag = rec[r, _F_FLAG]
        if flag & 0x804 or flag & 0x80:  # unmapped, supplementary or mate 2
            continue
        partner = -1
        if paired and not flag & 0x8:
            nxt = rec[r, _F_NEXT]
            if nxt == -2:
                nxt = rec[r, _F_REF]
            j0 = r + 1
            for t in range(k + 1):
                j = j0 if t == 0 else t - 1
                if j >= k or (t > 0 and j == j0):
                    continue
                fj = rec[j, _F_FLAG]
                if not fj & 0x80 or fj & 0x804 or used[j]:
                    continue
                nj = rec[j, _F_NEXT]
                if nj == -2:
                    nj = rec[j, _F_REF]
                if (rec[j, _F_REF] == nxt and rec[j, _F_POS] == rec[r, _F_PNEXT]
                        and nj == rec[r, _F_REF] and rec[j, _F_PNEXT] == rec[r, _F_POS]):
                    partner = j
                    break
        if partner >= 0:
            used[partner] = 1
            score[n] = rec[r, _F_AS] + rec[partner, _F_AS]
            c1s[n] = rec[r, _F_REF]
            c2s[n] = rec[partner, _F_REF]
        else:
            score[n] = rec[r, _F_AS]
            c1s[n] = rec[r, _F_REF]
            c2s[n] = -1
        r1s[n] = r
        r2s[n] = partner
        n += 1
    for r in range(k):
        flag = rec[r, _F_FLAG]
        if flag & 0x80 and not flag & 0x804 and not used[r]:
            score[n] = rec[r, _F_AS]
            c1s[n] = -1
            c2s[n] = rec[r, _F_REF]
            r1s[n] = -1
            r2s[n] = r
            n += 1
    if n == 0:
        state[_UNMAPPED_T] += 1
        hist[0] += 1
        return
    best = score[0]
    for i in range(1, n):
        if score[i] > best:
            best = score[i]
    m = 0
    pair_class = True
    for i in range(n):
        if score[i] == best:
            c1s[m] = c1s[i]
            c2s[m] = c2s[i]
            r1s[m] = r1s[i]
            r2s[m] = r2s[i]
            if c1s[m] < 0 or c2s[m] < 0 or asm[c1s[m]] != asm[c2s[m]]:
                pair_class = False
            m += 1
    state[_DROPPED] += n - m
    state[_KEPT] += m
    hist[min(m, HIST_BINS - 1)] += 1
    keys = scratch[4]
    if half_b.shape[0] > 0:  # E072: each mate's share to the half holding its midpoint
        if pair_class:
            _add_halves(rec, r1s, c1s, m, float(len1), cut, half_b)
            _add_halves(rec, r2s, c2s, m, float(len2), cut, half_b)
        else:
            for side in range(2):
                q = 0
                for i in range(m):
                    if (c1s[i] if side == 0 else c2s[i]) >= 0:
                        q += 1
                if q > 0:
                    if side == 0:
                        _add_halves(rec, r1s, c1s, m, float(len1) * m / q, cut, half_b)
                    else:
                        _add_halves(rec, r2s, c2s, m, float(len2) * m / q, cut, half_b)
    if pair_class:
        for i in range(m):
            keys[i] = (c1s[i] << 32) | c2s[i]
        _add_class(keys, m, float(len1), float(len2), table, cls_b, cls_start, pl, state)
        return
    if paired:
        state[_SPLIT_T] += 1
    else:
        state[_SINGLE_T] += 1
    for side in range(2):
        q = 0
        for i in range(m):
            c = c1s[i] if side == 0 else c2s[i]
            if c >= 0:
                keys[q] = (c << 32) | c
                q += 1
        if q > 0:
            b = len1 if side == 0 else len2
            _add_class(keys, q, float(b), 0.0, table, cls_b, cls_start, pl, state)


@njit(cache=True)
def _template_cut(buf, end):
    """Start of the last template among the complete lines buf[:end] (end follows a newline)."""
    # The last line's start.
    i = end - 2
    while i >= 0 and buf[i] != 10:
        i -= 1
    last = i + 1
    q_end = last
    while q_end < end and buf[q_end] != 9 and buf[q_end] != 10:
        q_end += 1
    qlen = q_end - last
    cut = last
    while cut > 0:
        j = cut - 2
        while j >= 0 and buf[j] != 10:
            j -= 1
        start = j + 1
        same = start + qlen < end and buf[start + qlen] == 9
        if same:
            for t in range(qlen):
                if buf[start + t] != buf[last + t]:
                    same = False
                    break
        if not same:
            break
        cut = start
    return cut


@njit(cache=True)
def _parse_chunk(buf, end, name_hash, name_index, asm, table, cls_b, cls_start, pl, state,
                 hist, rec, scratch, cut, half_b):  # fmt: skip
    """Parse the SAM lines buf[:end] (whole templates) into classes; returns an error code.

    0: fine; 1: an RNAME or RNEXT not in the header (state[_RECORDS] is its record);
    2: a line with fewer than 11 fields.
    """
    tabs = np.empty(12, dtype=np.int64)
    pos = 0
    k = 0  # records of the current template
    q_start = -1
    q_len = 0
    while pos < end:
        # One pass over the line (buf[end - 1] is a newline): its first 12 tabs and its end.
        # Tab and newline are the only bytes <= 10 in SAM text, so one test per byte.
        nt = 0
        i = pos
        while True:
            c = buf[i]
            if c <= 10:
                if c == 10:
                    break
                if c == 9:
                    if nt < 12:
                        tabs[nt] = i
                    nt += 1
            i += 1
        line_end = i
        if line_end == pos or buf[pos] == 64:  # empty or header line
            pos = line_end + 1
            continue
        if nt < 10:
            return 2
        if nt < 11:
            tabs[10] = line_end
        if nt < 12:
            tabs[11] = line_end
        # Template boundary: a different QNAME.
        ql = tabs[0] - pos
        same = q_start >= 0 and ql == q_len
        if same:
            for t in range(ql):
                if buf[pos + t] != buf[q_start + t]:
                    same = False
                    break
        if not same:
            if k > 0:
                _finish_template(rec, k, asm, table, cls_b, cls_start, pl, state, hist, scratch,
                                 cut, half_b)  # fmt: skip
            k = 0
            q_start = pos
            q_len = ql
        if k >= rec.shape[0]:
            return 3
        state[_RECORDS] += 1
        flag = _parse_int(buf, pos + ql + 1, tabs[1])
        ref = _lookup(buf, tabs[1] + 1, tabs[2], name_hash, name_index)
        nxt = _lookup(buf, tabs[5] + 1, tabs[6], name_hash, name_index)
        if (ref == -3 or nxt == -3) and not flag & 0x4:
            return 1
        rec[k, _F_FLAG] = flag
        rec[k, _F_REF] = ref
        rec[k, _F_POS] = _parse_int(buf, tabs[2] + 1, tabs[3])
        rec[k, _F_NEXT] = nxt
        rec[k, _F_PNEXT] = _parse_int(buf, tabs[6] + 1, tabs[7])
        seq_len = tabs[9] - tabs[8] - 1
        if seq_len == 1 and buf[tabs[8] + 1] == 42:  # '*'
            rec[k, _F_QLEN] = _cigar_query_length(buf, tabs[4] + 1, tabs[5])
        else:
            rec[k, _F_QLEN] = seq_len
        if half_b.shape[0] > 0:  # the alignment's midpoint, 0-based on the reference
            span = _cigar_ref_length(buf, tabs[4] + 1, tabs[5])
            rec[k, _F_MID] = rec[k, _F_POS] - 1 + span // 2
        # Tags: the AS:i: value.
        a = 0
        has = 0
        t = tabs[10] + 1
        while t < line_end:
            e = t
            while e < line_end and buf[e] != 9:
                e += 1
            if (e - t > 5 and buf[t] == 65 and buf[t + 1] == 83 and buf[t + 2] == 58
                    and buf[t + 3] == 105 and buf[t + 4] == 58):  # AS:i:
                a = _parse_int(buf, t + 5, e)
                has = 1
                break
            t = e + 1
        if not has and not flag & 0x4:
            state[_NO_AS] += 1
        rec[k, _F_AS] = a
        rec[k, _F_HAS_AS] = has
        k += 1
        pos = line_end + 1
    if k > 0:
        _finish_template(rec, k, asm, table, cls_b, cls_start, pl, state, hist, scratch, cut,
                         half_b)  # fmt: skip
    return 0


# --- the classes -------------------------------------------------------------------------


@dataclass
class Classes:
    """One sample's equivalence classes over a reference's contigs (header order)."""

    names: list[str]
    lengths: np.ndarray  # int64, per contig
    assembly: np.ndarray  # int32, per contig: the assembly (name prefix) index
    bases: np.ndarray  # (n_classes, 2) float64: mate-1 and mate-2 bases
    start: np.ndarray  # int64, n_classes + 1: class k holds placements start[k]:start[k+1]
    c1: np.ndarray  # int32, per placement
    c2: np.ndarray  # int32, per placement
    stats: dict = field(default_factory=dict)
    half_bases: np.ndarray | None = None  # (n_contigs, 2) float64 with halves (E072)


def names_digest(names: Sequence[str]) -> str:
    """sha256 of the contig names joined by newlines (to check that inputs share a reference)."""
    h = hashlib.sha256()
    for name in names:
        h.update(name.encode())
        h.update(b"\n")
    return h.hexdigest()


def assembly_codes(names: Sequence[str], separator: str | None) -> np.ndarray:
    """Each contig's assembly index (int32): its name's prefix before the separator.

    Without a separator, every contig is in one assembly. Assemblies must be contiguous
    blocks of the reference (per-assembly EM runs one block per task).
    """
    codes = np.zeros(len(names), dtype=np.int32)
    if not separator:
        return codes
    seen: dict[str, int] = {}
    previous = None
    for i, name in enumerate(names):
        prefix = name.split(separator, 1)[0]
        if prefix != previous:
            if prefix in seen:
                raise ValueError(f"assembly {prefix!r} is not one block of the reference "
                                 f"(contig {name!r})")  # fmt: skip
            seen[prefix] = len(seen)
            previous = prefix
        codes[i] = seen[prefix]
    return codes


def _read_header(stream: BinaryIO) -> tuple[list[str], list[int], bytes]:
    names: list[str] = []
    lengths: list[int] = []
    while True:
        line = stream.readline()
        if not line.startswith(b"@"):
            return names, lengths, line
        if line.startswith(b"@SQ"):
            sn = ln = None
            for f in line.rstrip(b"\r\n").split(b"\t")[1:]:
                if f.startswith(b"SN:"):
                    sn = f[3:].decode()
                elif f.startswith(b"LN:"):
                    ln = int(f[3:])
            if sn is None or ln is None:
                raise ValueError(f"@SQ line without SN or LN: {line[:80]!r}")
            names.append(sn)
            lengths.append(ln)


def sam_classes(stream: BinaryIO, separator: str | None = "C",
                chunk_bytes: int = 1 << 26, halves: bool = False) -> Classes:  # fmt: skip
    """Equivalence classes of one sample's SAM (stage 1; see the module docstring).

    With `halves`, also each contig's bases per half (`Classes.half_bases`, E072).
    """
    names, lengths, first = _read_header(stream)
    if not names:
        raise ValueError("the SAM has no @SQ header lines")
    if len(set(names)) != len(names):
        raise ValueError("duplicate @SQ names in the SAM header")
    asm = assembly_codes(names, separator)
    encoded = [n.encode() for n in names]
    offsets = np.zeros(len(encoded) + 1, dtype=np.int64)
    np.cumsum([len(e) for e in encoded], out=offsets[1:])
    hashes = _hash_names(np.frombuffer(b"".join(encoded), dtype=np.uint8), offsets)
    name_hash, name_index = _build_name_table(hashes)
    if len(name_hash) == 0:
        raise ValueError("two contig names share a 64-bit hash; rename the contigs")

    table = Dict.empty(key_type=_KEY_TYPE, value_type=types.int64)
    cls_b = np.zeros((1 << 16, 2), dtype=np.float64)
    cls_start = np.zeros((1 << 16) + 1, dtype=np.int64)
    pl = np.zeros(1 << 18, dtype=np.int64)
    state = np.zeros(_STATE, dtype=np.int64)
    hist = np.zeros(HIST_BINS, dtype=np.int64)
    rec = np.zeros((1 << 12, _N_FIELDS), dtype=np.int64)
    scratch = np.zeros((7, 1 << 12), dtype=np.int64)
    half_cut = np.asarray(lengths, dtype=np.int64) // 2  # a half's first base: SemiBin2's split
    half_b = np.zeros((len(names) if halves else 0, 2), dtype=np.float64)
    carry = first if not first.startswith(b"@") else b""
    eof = False
    while not eof:
        block = stream.read(chunk_bytes)
        eof = not block
        buf = carry + block
        if not buf:
            break
        if eof:
            if not buf.endswith(b"\n"):
                buf += b"\n"
            arr = np.frombuffer(buf, dtype=np.uint8)
            cut = len(buf)
        else:
            last_nl = buf.rfind(b"\n")
            if last_nl < 0:
                carry = buf
                continue
            arr = np.frombuffer(buf, dtype=np.uint8)
            cut = _template_cut(arr, last_nl + 1)
            if cut == 0:  # one template fills the buffer: read more
                carry = buf
                continue
        lines = int(np.count_nonzero(arr[:cut] == 10))
        need_c = int(state[_N_CLASSES]) + 2 * lines + 1
        if need_c >= len(cls_b):
            size = max(need_c + 1, 2 * len(cls_b))
            cls_b = np.concatenate([cls_b, np.zeros((size - len(cls_b), 2))])
            cls_start = np.concatenate([cls_start, np.zeros(size + 1 - len(cls_start), np.int64)])
        need_p = int(state[_N_PL]) + 2 * lines
        if need_p >= len(pl):
            pl = np.concatenate([pl, np.zeros(max(need_p + 1, 2 * len(pl)) - len(pl), np.int64)])
        if lines > rec.shape[0]:  # a template can be as long as the chunk
            rec = np.zeros((lines, _N_FIELDS), dtype=np.int64)
            scratch = np.zeros((7, 2 * lines), dtype=np.int64)
        err = _parse_chunk(arr, cut, name_hash, name_index, asm, table, cls_b, cls_start, pl,
                           state, hist, rec, scratch, half_cut, half_b)  # fmt: skip
        if err == 1:
            raise ValueError(f"SAM record {state[_RECORDS]}: a reference name not in the header")
        if err == 2:
            raise ValueError("a SAM line with fewer than 11 fields")
        if err:
            raise RuntimeError(f"SAM parser error {err}")
        carry = buf[cut:]
    nc, npl = int(state[_N_CLASSES]), int(state[_N_PL])
    keys = pl[:npl]
    stats = {
        "contigs": len(names),
        "names_sha256": names_digest(names),
        "assemblies": int(asm.max()) + 1,
        "records": int(state[_RECORDS]),
        "templates": int(state[_TEMPLATES]),
        "unmapped_templates": int(state[_UNMAPPED_T]),
        "split_templates": int(state[_SPLIT_T]),
        "single_end_templates": int(state[_SINGLE_T]),
        "kept_placements": int(state[_KEPT]),
        "dropped_lower_score": int(state[_DROPPED]),
        "mapped_records_without_AS": int(state[_NO_AS]),
        "classes": nc,
        "class_placements": npl,
        "bases": float(cls_b[:nc].sum()),
        "kept_per_template": {str(i): int(v) for i, v in enumerate(hist) if v},
    }  # fmt: skip
    return Classes(names, np.asarray(lengths, dtype=np.int64), asm, cls_b[:nc].copy(),
                   cls_start[: nc + 1].copy(), (keys >> 32).astype(np.int32),
                   (keys & 0xFFFFFFFF).astype(np.int32), stats,
                   half_b if halves else None)  # fmt: skip


# --- classes files -----------------------------------------------------------------------


@njit(cache=True)
def _write_int(out, p, v):
    if v == 0:
        out[p] = 48
        return p + 1
    if v < 0:
        out[p] = 45
        p += 1
        v = -v
    n = 0
    t = v
    while t > 0:
        t //= 10
        n += 1
    for i in range(n - 1, -1, -1):
        out[p + i] = 48 + v % 10
        v //= 10
    return p + n


@njit(cache=True)
def _format_classes(bases, start, c1, c2, lo, hi, out):
    p = 0
    for k in range(lo, hi):
        p = _write_int(out, p, np.int64(bases[k, 0]))
        out[p] = 9
        p = _write_int(out, p + 1, np.int64(bases[k, 1]))
        out[p] = 9
        p += 1
        for j in range(start[k], start[k + 1]):
            if j > start[k]:
                out[p] = 44
                p += 1
            p = _write_int(out, p, c1[j])
            out[p] = 44
            p = _write_int(out, p + 1, c2[j])
        out[p] = 10
        p += 1
    return p


def write_classes(path: str | Path, classes: Classes, compresslevel: int = 3) -> None:
    """Write the classes file (gzipped TSV, E057's format; bases are whole read lengths)."""
    if np.any(classes.bases != np.round(classes.bases)):
        raise ValueError("class bases must be whole numbers to be written")
    n = len(classes.bases)
    with gzip.open(path, "wb", compresslevel=compresslevel) as out:
        lo = 0
        while lo < n:
            hi = min(n, lo + 200_000)
            places = int(classes.start[hi] - classes.start[lo])
            buf = np.empty(48 * (hi - lo) + 24 * places + 16, dtype=np.uint8)
            p = _format_classes(classes.bases, classes.start, classes.c1, classes.c2, lo, hi, buf)
            out.write(buf[:p].tobytes())
            lo = hi


@njit(cache=True)
def _parse_classes(buf, bases, start, c1, c2):
    """Parse classes lines; returns (classes, placements) or (-line, -1) on a bad line."""
    pos = 0
    end = len(buf)
    k = 0
    npl = 0
    start[0] = 0
    while pos < end:
        if buf[pos] == 10:
            pos += 1
            continue
        for f in range(2):  # the two base counts (digits, optional fraction)
            v = 0.0
            scale = 0.0
            while pos < end and buf[pos] != 9:
                c = buf[pos]
                if c == 46:
                    scale = 1.0
                elif 48 <= c <= 57:
                    if scale > 0.0:
                        scale /= 10.0
                        v += (c - 48) * scale
                    else:
                        v = v * 10.0 + (c - 48)
                else:
                    return -(k + 1), -1
                pos += 1
            bases[k, f] = v
            pos += 1
        side = 0
        n = 0
        while pos < end and buf[pos] != 10:
            c = buf[pos]
            if c == 44:
                if side == 0:
                    c1[npl] = n
                else:
                    c2[npl] = n
                    npl += 1
                side = 1 - side
                n = 0
            elif 48 <= c <= 57:
                n = n * 10 + (c - 48)
            else:
                return -(k + 1), -1
            pos += 1
        if side != 1:
            return -(k + 1), -1
        c2[npl] = n
        npl += 1
        pos += 1
        k += 1
        start[k] = npl
    return k, npl


def read_classes(path: str | Path, names: Sequence[str], lengths: np.ndarray,
                 separator: str | None = "C") -> Classes:  # fmt: skip
    """Read a classes file over the given reference (its names and lengths, in order)."""
    with gzip.open(path, "rb") as fh:
        data = fh.read()
    buf = np.frombuffer(data, dtype=np.uint8)
    lines = int(np.count_nonzero(buf == 10)) + 1
    commas = int(np.count_nonzero(buf == 44))
    bases = np.zeros((lines, 2), dtype=np.float64)
    start = np.zeros(lines + 1, dtype=np.int64)
    c1 = np.zeros(commas // 2 + lines, dtype=np.int32)
    c2 = np.zeros(commas // 2 + lines, dtype=np.int32)
    k, npl = _parse_classes(buf, bases, start, c1, c2)
    if npl < 0:
        raise ValueError(f"{path}: bad classes line {-k}")
    if npl and max(int(c1[:npl].max()), int(c2[:npl].max())) >= len(names):
        raise ValueError(f"{path}: a contig index beyond the reference's {len(names)} contigs")
    return Classes(list(names), np.asarray(lengths, dtype=np.int64),
                   assembly_codes(names, separator), bases[:k].copy(), start[: k + 1].copy(),
                   c1[:npl].copy(), c2[:npl].copy())  # fmt: skip


# --- stage 2: depth columns (numba) --------------------------------------------------------


@njit(cache=True)
def _prepare(bases, start, c1, c2, asm, n_asm, n_contigs):
    """plain, per-assembly split and fixed bases, and the EM groups laid out per assembly.

    Returns plain, split, fixed, total and the groups, assembly-major: group g holds
    placements g_start[g]:g_start[g + 1] of gc1/gc2 and bases g_b[g]; assembly a holds
    groups grp_off[a]:grp_off[a + 1]. Pairs never span assemblies (checked by the caller).
    """
    plain = np.zeros(n_contigs)
    split = np.zeros(n_contigs)
    fixed = np.zeros(n_contigs)
    total = 0.0
    n_cls = len(bases)
    # Pass 1: count EM groups and placements per assembly.
    grp_count = np.zeros(n_asm, dtype=np.int64)
    pl_count = np.zeros(n_asm, dtype=np.int64)
    for k in range(n_cls):
        s, e = start[k], start[k + 1]
        n_all = e - s
        b1, b2 = bases[k, 0], bases[k, 1]
        for j in range(s, e):
            plain[c1[j]] += b1 / n_all
            plain[c2[j]] += b2 / n_all
        i = s
        while i < e:
            a = asm[c1[i]]
            j = i + 1
            while j < e and asm[c1[j]] == a:
                j += 1
            total += b1 + b2
            m = j - i
            if m == 1:
                fixed[c1[i]] += b1
                fixed[c2[i]] += b2
                split[c1[i]] += b1
                split[c2[i]] += b2
            else:
                grp_count[a] += 1
                pl_count[a] += m
                for t in range(i, j):
                    split[c1[t]] += b1 / m
                    split[c2[t]] += b2 / m
            i = j
    grp_off = np.zeros(n_asm + 1, dtype=np.int64)
    pl_off = np.zeros(n_asm + 1, dtype=np.int64)
    for a in range(n_asm):
        grp_off[a + 1] = grp_off[a] + grp_count[a]
        pl_off[a + 1] = pl_off[a] + pl_count[a]
    g_start = np.zeros(grp_off[n_asm] + 1, dtype=np.int64)
    g_b = np.zeros((grp_off[n_asm], 2))
    gc1 = np.zeros(pl_off[n_asm], dtype=np.int32)
    gc2 = np.zeros(pl_off[n_asm], dtype=np.int32)
    gfill = grp_off[:-1].copy()
    pfill = pl_off[:-1].copy()
    # Pass 2: fill, in file order within each assembly (as E058's asm-em).
    for k in range(n_cls):
        s, e = start[k], start[k + 1]
        i = s
        while i < e:
            a = asm[c1[i]]
            j = i + 1
            while j < e and asm[c1[j]] == a:
                j += 1
            if j - i > 1:
                g = gfill[a]
                g_start[g] = pfill[a]
                g_b[g, 0] = bases[k, 0]
                g_b[g, 1] = bases[k, 1]
                for t in range(i, j):
                    gc1[pfill[a]] = c1[t]
                    gc2[pfill[a]] = c2[t]
                    pfill[a] += 1
                gfill[a] += 1
            i = j
    # Groups are contiguous across assemblies, so the last one ends at the sentinel.
    g_start[grp_off[n_asm]] = pl_off[n_asm]
    return plain, split, fixed, total, g_start, g_b, gc1, gc2, grp_off


@njit(cache=True, parallel=True)
def _em(split, fixed, lengths, first, g_start, g_b, gc1, gc2, grp_off, total, max_iter, tol):
    n = len(lengths)
    n_asm = len(first) - 1
    theta = np.zeros(n)
    for c in range(n):
        theta[c] = split[c] / lengths[c] if lengths[c] > 0 else 0.0
    moved = np.zeros(n)
    prev = np.zeros(n)
    have_prev = False
    last_change = np.nan
    partial = np.zeros(n_asm)
    w = np.zeros(len(gc1))  # each placement's weight; placements belong to one assembly
    for it in range(1, max_iter + 1):
        for a in prange(n_asm):
            for c in range(first[a], first[a + 1]):
                moved[c] = 0.0
            for g in range(grp_off[a], grp_off[a + 1]):
                s = g_start[g]
                e = g_start[g + 1]
                wsum = 0.0
                for j in range(s, e):
                    w[j] = np.sqrt(theta[gc1[j]] * theta[gc2[j]])
                    wsum += w[j]
                b1 = g_b[g, 0]
                b2 = g_b[g, 1]
                if wsum > 0.0:
                    for j in range(s, e):
                        share = w[j] / wsum
                        moved[gc1[j]] += b1 * share
                        moved[gc2[j]] += b2 * share
                else:
                    even = 1.0 / (e - s)
                    for j in range(s, e):
                        moved[gc1[j]] += b1 * even
                        moved[gc2[j]] += b2 * even
        for a in prange(n_asm):
            acc = 0.0
            for c in range(first[a], first[a + 1]):
                theta[c] = (fixed[c] + moved[c]) / lengths[c] if lengths[c] > 0 else 0.0
                acc += abs(moved[c] - prev[c])
            partial[a] = acc
        if have_prev:
            change = 0.0
            for a in range(n_asm):
                change += partial[a]
            change /= 2.0
            last_change = change / total if total > 0 else 0.0
            if change < tol * total:
                return theta, it, last_change
        for c in range(n):
            prev[c] = moved[c]
        have_prev = True
    return theta, max_iter, last_change


@dataclass
class SampleDepth:
    """One sample's depth columns (bases per bp) over the reference's contigs."""

    plain: np.ndarray
    asm_split: np.ndarray
    asm_em: np.ndarray
    stats: dict


def depth_columns(classes: Classes, max_iterations: int = 1000, tolerance: float = 1e-6,
                  threads: int | None = None) -> SampleDepth:  # fmt: skip
    """Stage 2: plain, per-assembly split and per-assembly EM depth (module docstring)."""
    if threads:
        numba.set_num_threads(min(threads, numba.config.NUMBA_NUM_THREADS))
    asm = classes.assembly
    n = len(classes.names)
    n_asm = int(asm.max()) + 1 if n else 0
    first = np.searchsorted(asm, np.arange(n_asm + 1)).astype(np.int64)
    if n and np.any(np.diff(asm) < 0):
        raise ValueError("assemblies must be contiguous blocks of the reference")
    if np.any(asm[classes.c1] != asm[classes.c2]):
        raise ValueError("a pair class places its mates in two assemblies")
    plain, split, fixed, total, g_start, g_b, gc1, gc2, grp_off = _prepare(
        classes.bases, classes.start, classes.c1, classes.c2, asm, n_asm, n
    )
    lengths = classes.lengths.astype(np.float64)
    theta, iterations, last_change = _em(split, fixed, lengths, first, g_start, g_b, gc1, gc2,
                                         grp_off, total, max_iterations, tolerance)  # fmt: skip
    norm = np.maximum(lengths, 1.0)
    stats = {"em_groups": int(grp_off[-1]), "em_placements": int(len(gc1)),
             "iterations": int(iterations), "last_change": float(last_change),
             "max_iterations": max_iterations, "tolerance": tolerance}  # fmt: skip
    return SampleDepth(plain / norm, split / norm, theta, stats)


# --- tables ------------------------------------------------------------------------------


def write_sample_depth(path: str | Path, names: Sequence[str], name: str,
                       depth: SampleDepth) -> None:  # fmt: skip
    """`contig_id<TAB><name><TAB><name>_asm_em`, six decimals, the reference's order."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as out:
        out.write(f"contig_id\t{name}\t{name}_asm_em\n")
        for i in range(0, len(names), 100_000):
            rows = zip(names[i:i + 100_000], depth.plain[i:i + 100_000],
                       depth.asm_em[i:i + 100_000], strict=True)  # fmt: skip
            out.write("".join(f"{c}\t{p:.6f}\t{e:.6f}\n" for c, p, e in rows))


def half_depth(classes: Classes) -> tuple[np.ndarray, np.ndarray]:
    """Each contig's first-half and second-half plain depth (bases per bp of the half)."""
    if classes.half_bases is None:
        raise ValueError("these classes were read without halves")
    first = classes.lengths // 2
    second = classes.lengths - first
    b = classes.half_bases
    h1 = np.divide(b[:, 0], first, out=np.zeros(len(first)), where=first > 0)
    h2 = np.divide(b[:, 1], second, out=np.zeros(len(second)), where=second > 0)
    return h1, h2


def write_sample_halves(path: str | Path, names: Sequence[str], name: str,
                        h1: np.ndarray, h2: np.ndarray) -> None:  # fmt: skip
    """`contig_id<TAB><name>_h1<TAB><name>_h2`, six decimals, the reference's order."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as out:
        out.write(f"contig_id\t{name}_h1\t{name}_h2\n")
        for i in range(0, len(names), 100_000):
            rows = zip(names[i:i + 100_000], h1[i:i + 100_000], h2[i:i + 100_000], strict=True)
            out.write("".join(f"{c}\t{a:.6f}\t{b:.6f}\n" for c, a, b in rows))


def merge_halves(paths: Sequence[str | Path], out_path: str | Path) -> list[str]:
    """Merge sample halves files into one split depth table (`binner.encoder`'s input).

    Columns: `contig_id`, then each sample's `<name>_h1`, `<name>_h2`, in the files' order.
    Every file must list the same contigs in the same order.
    """
    if not paths:
        raise ValueError("no sample halves files")

    def opener(path):
        return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)

    handles = [opener(p) for p in paths]
    try:
        columns = []
        for p, fh in zip(paths, handles, strict=True):
            header = fh.readline().rstrip("\n").split("\t")
            if (len(header) != 3 or header[0] != "contig_id" or not header[1].endswith("_h1")
                    or header[2] != header[1][:-3] + "_h2"):  # fmt: skip
                raise ValueError(f"{p}: not a sample halves file")
            columns += header[1:]
        if len(set(columns)) != len(columns):
            raise ValueError("duplicate sample names")
        out_open = gzip.open if str(out_path).endswith(".gz") else open
        with out_open(out_path, "wt") as out:
            out.write("\t".join(["contig_id", *columns]) + "\n")
            buf: list[str] = []
            for row, lines in enumerate(zip(*handles, strict=True)):
                fields = [line.rstrip("\n").split("\t") for line in lines]
                name = fields[0][0]
                if any(f[0] != name or len(f) != 3 for f in fields):
                    raise ValueError(f"row {row + 2}: contigs differ between the files")
                buf.append("\t".join([name, *(v for f in fields for v in f[1:])]))
                if len(buf) == 100_000:
                    out.write("\n".join(buf) + "\n")
                    buf = []
            if buf:
                out.write("\n".join(buf) + "\n")
    finally:
        for fh in handles:
            fh.close()
    return columns


def merge_tables(paths: Sequence[str | Path], out_path: str | Path) -> list[str]:
    """Merge sample depth files into the D037 layout; returns the column names.

    Streams the files line by line (the values' text is kept as written). Every file
    must list the same contigs in the same order.
    """
    if not paths:
        raise ValueError("no sample depth files")

    def opener(path):
        return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)

    handles = [opener(p) for p in paths]
    try:
        plain_names, em_names = [], []
        for p, fh in zip(paths, handles, strict=True):
            header = fh.readline().rstrip("\n").split("\t")
            if len(header) != 3 or header[0] != "contig_id" or header[2] != f"{header[1]}_asm_em":
                raise ValueError(f"{p}: not a sample depth file")
            plain_names.append(header[1])
            em_names.append(header[2])
        if len(set(plain_names)) != len(plain_names):
            raise ValueError("duplicate sample names")
        columns = plain_names + em_names
        out_open = gzip.open if str(out_path).endswith(".gz") else open
        with out_open(out_path, "wt") as out:
            out.write("\t".join(["contig_id", *columns]) + "\n")
            buf: list[str] = []
            for row, lines in enumerate(zip(*handles, strict=True)):
                fields = [line.rstrip("\n").split("\t") for line in lines]
                name = fields[0][0]
                if any(f[0] != name or len(f) != 3 for f in fields):
                    raise ValueError(f"row {row + 2}: contigs differ between the files")
                buf.append("\t".join([name, *(f[1] for f in fields), *(f[2] for f in fields)]))
                if len(buf) == 100_000:
                    out.write("\n".join(buf) + "\n")
                    buf = []
            if buf:
                out.write("\n".join(buf) + "\n")
    finally:
        for fh in handles:
            fh.close()
    return columns


def run_sample(stream: BinaryIO, name: str, out_prefix: str | Path, separator: str | None,
               max_iterations: int = 1000, tolerance: float = 1e-6,
               threads: int | None = None, halves: bool = False) -> dict:  # fmt: skip
    """`binner depth sample`: SAM -> classes file, sample depth file and statistics.

    With `halves`, also PREFIX.halves.tsv.gz (each contig's two halves' plain depth, E072).
    """
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    classes = sam_classes(stream, separator, halves=halves)
    write_classes(f"{prefix}.classes.tsv.gz", classes)
    depth = depth_columns(classes, max_iterations, tolerance, threads)
    write_sample_depth(f"{prefix}.depth.tsv.gz", classes.names, name, depth)
    if halves:
        write_sample_halves(f"{prefix}.halves.tsv.gz", classes.names, name,
                            *half_depth(classes))  # fmt: skip
    stats = {"sample": name} | classes.stats | {"em": depth.stats}
    Path(f"{prefix}.json").write_text(json.dumps(stats, indent=1) + "\n")
    return stats
