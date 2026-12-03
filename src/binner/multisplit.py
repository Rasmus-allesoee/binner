"""Multi-split binning: keep candidate bins within one sample (E051).

Purpose: a multi-split dataset is several samples' assemblies concatenated, with
each sample's reads mapped once to the concatenation, and contig ids prefixed by
their sample (`S6C123`, separator "C"). A genome assembled in several samples
then has a copy in each. A bin that mixes those copies carries every marker
gene several times, which marker-based selection reads as contamination. So
candidates must be split by sample before they are scored, and each sample is
its own selection problem.

Two architectures (the owner's thesis; `Config.multisplit`):
- split-and-cluster: features over all samples, then a graph and its
  clusterings per sample (SemiBin2's `multi_easy_bin`);
- cluster-and-split: one graph and its clusterings over all samples, then every
  cluster split by sample (VAMB's multi-split mode).

Inputs: contig ids and the separator; Leiden label matrices (runs x contigs);
kNN edges; candidate pools. Outputs: per-contig sample codes, label matrices
whose clusters never span samples, same-sample edges, and the pool grouped by
sample. With one sample every function leaves its input as it is.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

MODES = ("off", "split-and-cluster", "cluster-and-split")


def sample_index(ids: Sequence[str], separator: str | None) -> tuple[np.ndarray, tuple[str, ...]]:
    """Each contig's sample code (int32) and the sample names, in order of first appearance.

    The sample is the id up to the first separator ("S6C123" -> "S6"), as in
    the harness, SemiBin2 and VAMB. Without a separator every contig is in one
    sample named "".
    """
    if not separator:
        return np.zeros(len(ids), dtype=np.int32), ("",)
    codes = np.empty(len(ids), dtype=np.int32)
    names: dict[str, int] = {}
    for i, contig in enumerate(ids):
        if separator not in contig:
            raise ValueError(f"contig {contig!r} has no sample separator {separator!r}")
        codes[i] = names.setdefault(contig.split(separator, 1)[0], len(names))
    return codes, tuple(names)


def split_labels(labels: np.ndarray, samples: np.ndarray) -> np.ndarray:
    """Cluster-and-split: every cluster of every run split by sample (compact int32 labels)."""
    n_samples = int(samples.max()) + 1 if len(samples) else 1
    if n_samples == 1:
        return labels
    out = np.empty(labels.shape, dtype=np.int32)
    for r, row in enumerate(labels):
        key = row.astype(np.int64) * n_samples + samples
        out[r] = np.unique(key, return_inverse=True)[1]
    return out


def stack_labels(parts: Sequence[tuple[np.ndarray, np.ndarray]], n_runs: int, n: int) -> np.ndarray:
    """Split-and-cluster: per-sample label matrices in one matrix without shared labels.

    `parts` holds (contig indices, labels of shape runs x len(indices)) per sample.
    The first sample keeps its labels as they are; each later sample is shifted
    past the largest label so far in that run.
    """
    out = np.zeros((n_runs, n), dtype=np.int32)
    offset = np.zeros(n_runs, dtype=np.int64)
    for idx, labels in parts:
        if not len(idx):
            continue
        out[:, idx] = labels + offset[:, None]
        offset += labels.max(axis=1).astype(np.int64) + 1
    return out


def same_sample_edges(
    u: np.ndarray, v: np.ndarray, d: np.ndarray, samples: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The edges whose two contigs come from one sample."""
    keep = samples[u] == samples[v]
    return u[keep], v[keep], d[keep]


def pool_by_sample(
    pool: Sequence[tuple[str, np.ndarray]], samples: np.ndarray, n_samples: int
) -> list[list[tuple[str, np.ndarray]]]:
    """The pool's candidates grouped by sample, each group in pool order."""
    parts: list[list[tuple[str, np.ndarray]]] = [[] for _ in range(n_samples)]
    for name, members in pool:
        found = samples[members]
        if (found != found[0]).any():
            raise ValueError(f"candidate {name} mixes samples {np.unique(found).tolist()}")
        parts[int(found[0])].append((name, members))
    return parts
