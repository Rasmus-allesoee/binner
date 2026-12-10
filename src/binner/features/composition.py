"""Sequence-composition features: canonical k-mer frequencies.

A k-mer and its reverse complement are counted as one "canonical" k-mer, because
a contig can come from either DNA strand. For k=4 (tetranucleotides) this gives
136 features per contig. Windows containing a base other than A/C/G/T are skipped.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from functools import lru_cache

import numpy as np

_BASE_CODE = np.full(256, -1, dtype=np.int8)
for _i, _b in enumerate(b"ACGT"):
    _BASE_CODE[_b] = _i


@lru_cache(maxsize=8)
def canonical_index(k: int) -> tuple[np.ndarray, int]:
    """Return (lookup, n_canonical): lookup maps each 4**k k-mer code to its canonical index."""
    if not 1 <= k <= 8:
        raise ValueError("k must be between 1 and 8")
    n = 4**k
    codes = np.arange(n)
    digits = np.stack([(codes >> (2 * (k - 1 - j))) & 3 for j in range(k)], axis=1)
    rc_digits = 3 - digits[:, ::-1]
    weights = 4 ** np.arange(k - 1, -1, -1)
    rc_codes = rc_digits @ weights
    canonical = np.minimum(codes, rc_codes)
    _, lookup = np.unique(canonical, return_inverse=True)
    return lookup.astype(np.int64), int(lookup.max()) + 1


def kmer_counts(sequence: str, k: int = 4) -> np.ndarray:
    """Count canonical k-mers in one sequence; returns an int64 vector of length n_canonical."""
    lookup, n_canonical = canonical_index(k)
    codes = _BASE_CODE[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)].astype(np.int64)
    if codes.size < k:
        return np.zeros(n_canonical, dtype=np.int64)
    windows = np.lib.stride_tricks.sliding_window_view(codes, k)
    valid = (windows >= 0).all(axis=1)
    weights = 4 ** np.arange(k - 1, -1, -1)
    kmer_codes = windows[valid] @ weights
    return np.bincount(lookup[kmer_codes], minlength=n_canonical).astype(np.int64)


def kmer_count_matrix(
    sequences: Sequence[str], k: int = 4, chunk_bp: int = 20_000_000
) -> np.ndarray:
    """Canonical k-mer counts of many sequences at once, (n, n_canonical) int32.

    Equal to stacking `kmer_counts` row by row, but vectorized: sequences are joined (a
    separator byte that is not a base splits them) in chunks of about `chunk_bp`, and each
    window is attributed to the sequence it starts in.
    """
    lookup, n_canonical = canonical_index(k)
    n = len(sequences)
    out = np.zeros((n, n_canonical), dtype=np.int32)
    start = 0
    while start < n:
        end, bp = start, 0
        while end < n and (end == start or bp + len(sequences[end]) <= chunk_bp):
            bp += len(sequences[end]) + 1
            end += 1
        joined = "\n".join(sequences[start:end]).encode("ascii")
        codes = _BASE_CODE[np.frombuffer(joined, dtype=np.uint8)]
        if len(codes) >= k:
            m = len(codes) - k + 1
            code = np.zeros(m, dtype=np.int32)
            valid = np.ones(m, dtype=bool)
            for j in range(k):
                part = codes[j : j + m]
                valid &= part >= 0
                code = (code << 2) | np.maximum(part, 0).astype(np.int32)
            sizes = np.array([len(x) + 1 for x in sequences[start:end]], dtype=np.int64)
            owner = np.repeat(np.arange(end - start, dtype=np.int64), sizes)[:m]
            flat = owner[valid] * n_canonical + lookup[code[valid]]
            counts = np.bincount(flat, minlength=(end - start) * n_canonical)
            out[start:end] = counts.reshape(end - start, n_canonical)
        start = end
    return out


def kmer_frequencies(sequences: Iterable[str], k: int = 4, pseudocount: float = 1.0) -> np.ndarray:
    """Return an (n_sequences, n_canonical) float32 matrix of smoothed canonical k-mer frequencies.

    Each row sums to 1. The pseudocount keeps short or N-rich contigs away from
    exact zeros so that log-ratio style transforms stay finite.
    """
    if pseudocount < 0:
        raise ValueError("pseudocount must be non-negative")
    rows = [kmer_counts(seq, k) for seq in sequences]
    _, n_canonical = canonical_index(k)
    if not rows:
        return np.zeros((0, n_canonical), dtype=np.float32)
    counts = np.vstack(rows).astype(np.float64) + pseudocount
    totals = counts.sum(axis=1, keepdims=True)
    totals[totals == 0] = 1.0
    return (counts / totals).astype(np.float32)
