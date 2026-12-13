"""Joining per-sample bins and pooled bins: which version of a genome each sample keeps (E065).

Purpose. v0 bins a multi-split input twice: per sample, and once over the cross-sample pieces
of `binner.link` (the pooled pass). Per-sample graphs separate strains better; the pooled
graph holds genomes that are too shallow in every single sample. This module decides,
sample by sample, which of the two a genome's contigs go to.

Inputs: per contig (every contig of the input) its per-sample bin and its pooled bin, or -1,
its sample code and length; per bin of either kind its marker quality, completeness - 5 x
contamination (percent); the smallest bin allowed (bp).

Method (`join`). Pooled bins are taken best quality first (then lower index), and each one
sample by sample. Its contigs in a sample are one version of a genome. The sample's bins that
it *touches* hold at least `TOUCH_BP` of the version's bp and `TOUCH_BIN` of their own in it.
- If bins hold less than half of the version's bp, or it touches none, it is a genome the
  sample's own graph did not find: its unbinned contigs become a bin.
- Otherwise it replaces the bins it touches if its quality is at least that of the best of
  them and it is at least as large as the largest. Their other contigs become unbinned.
- Otherwise the sample's bins stay, and the version is dropped.
A version or remainder smaller than the smallest bin allowed is never added.

E065 chose this on two sites. Adding a dropped version's unbinned contigs to the bin it
matches, or a replaced bin's leftovers to the new one, gained nothing or lost genomes.

Output: per contig whether it ends in its per-sample bin, its pooled bin or none, and one
record per version added.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

TOUCH_BIN = 0.1  # share of a bin's bp inside the version
TOUCH_BP = 0.02  # share of the version's bp inside the bin


@dataclass(frozen=True)
class Added:
    pooled: int  # the pooled bin
    sample: int
    contigs: int
    bp: int
    replaced: tuple[int, ...]  # the per-sample bins it replaced; empty if it is a new genome


def join(
    own: np.ndarray,
    pooled: np.ndarray,
    samples: np.ndarray,
    lengths: np.ndarray,
    own_quality: np.ndarray,
    pooled_quality: np.ndarray,
    min_bin_bp: int = 0,
) -> tuple[np.ndarray, np.ndarray, list[Added]]:
    """(per-sample bin or -1, pooled bin or -1, versions added) per contig; never both."""
    own = np.asarray(own, dtype=np.int64).copy()
    pooled = np.asarray(pooled, dtype=np.int64)
    bp = np.asarray(lengths, dtype=np.float64)
    n_own = len(own_quality)
    size = np.bincount(own[own >= 0], bp[own >= 0], n_own)
    by_bin = np.argsort(own, kind="stable")  # the members of every per-sample bin
    first = np.searchsorted(own[by_bin], np.arange(n_own + 1))
    start = own.copy()  # `own` changes below; by_bin refers to the state at the start
    out = np.full(len(own), -1, dtype=np.int64)
    added: list[Added] = []

    rows = np.flatnonzero(pooled >= 0)
    rank = np.empty(len(pooled_quality), dtype=np.int64)
    order = np.lexsort((np.arange(len(pooled_quality)), -np.asarray(pooled_quality)))
    rank[order] = np.arange(len(order))
    rows = rows[np.lexsort((rows, samples[rows], rank[pooled[rows]]))]
    cuts = np.flatnonzero(np.diff(pooled[rows]) | np.diff(samples[rows])) + 1
    for m in np.split(rows, cuts) if len(rows) else []:
        total = bp[m].sum()
        if total < min_bin_bp:
            continue
        p, sample = int(pooled[m[0]]), int(samples[m[0]])
        held = own[m] >= 0
        bins, inverse = np.unique(own[m][held], return_inverse=True)
        shared = np.bincount(inverse, bp[m][held], len(bins))
        touched = bins[(shared >= TOUCH_BIN * size[bins]) & (shared >= TOUCH_BP * total)]
        if not len(touched) or shared.sum() < 0.5 * total:
            m = m[~held]
            if bp[m].sum() < min_bin_bp or not len(m):
                continue
            replaced: tuple[int, ...] = ()
        elif pooled_quality[p] >= own_quality[touched].max() and total >= size[touched].max():
            for b in touched:
                members = by_bin[first[b] : first[b + 1]]
                own[members[start[members] == b]] = -1
            m = m[own[m] < 0]  # contigs of a sample's bin it does not touch stay there
            replaced = tuple(int(b) for b in touched)
        else:
            continue
        out[m] = p
        added.append(Added(p, sample, len(m), int(bp[m].sum()), replaced))
    return own, out, added
