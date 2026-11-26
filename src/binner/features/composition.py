"""Sequence-composition features: canonical k-mer frequencies.

A k-mer and its reverse complement are counted as one "canonical" k-mer, because
a contig can come from either DNA strand. For k=4 (tetranucleotides) this gives
136 features per contig. Windows containing a base other than A/C/G/T are skipped.
"""

from __future__ import annotations

from collections.abc import Iterable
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
