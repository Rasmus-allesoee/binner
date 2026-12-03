"""E050 prototype candidate generators (truth-free; experiment folder only).

- `leiden_extra`: the v0 Leiden grid rerun with another node-size model
  (unit or round(sqrt(length))), as candidates named `U<run>.<label>` or
  `Q<run>.<label>` (options A and B).
- `long_groups`: groups of mutually-near long contigs that share no marker
  family (option C). Single linkage over increasing feature distance on the
  mutual-k-nearest pairs among contigs of at least `min_bp`, with a cannot-link
  whenever the two groups carry a common family. Every union formed is a
  candidate `G<k>.<i>`.
- `split_candidates`: SemiBin2-style marker-guided splitting (option D). For a
  candidate, count the contigs carrying each marker family it holds; take the
  median of those counts (sorted ascending, element len // 2) and, on ties, the
  family with the shortest HMM. If that median is at least 2, the contigs
  carrying the family seed a length-weighted k-means on v0's features, with k
  their number. Each part is a candidate `K.<parent>.<part>`.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse

from binner.graph import leiden_grid
from binner.pipeline import candidate_pool


def leiden_extra(model, n, u, v, d, lengths, runs, seed, fixed, has_marker, threads):
    if model == "unit":
        sizes, prefix = np.ones(n, dtype=np.int64), "U"
    elif model == "sqrt":
        sizes, prefix = np.maximum(1, np.rint(np.sqrt(lengths))).astype(np.int64), "Q"
    else:
        raise ValueError(model)
    labels = leiden_grid(n, u, v, d, sizes, runs, seed=seed, fixed=fixed, threads=threads)
    return labels, prefix


def pool_from_labels(labels, has_marker, prefix):
    pool = candidate_pool(labels, has_marker, np.zeros(labels.shape[1], dtype=np.int64), 1)
    return [(prefix + name[1:], members) for name, members in pool if name.startswith("L")]


def long_groups(x, lengths, counts, min_bp: int, k: int | None, edges=None):
    """Unions formed by cannot-linked single linkage over mutual-k-nearest long contigs.

    With `edges` (u, v of the kNN graph), the candidate pairs are instead the
    graph's edges between two long contigs, and `k` only names the output.
    """
    long = np.flatnonzero(lengths >= min_bp)
    m = len(long)
    if m < 2:
        return []
    xl = x[long].astype(np.float64)
    sq = np.einsum("ij,ij->i", xl, xl)
    dist = np.maximum(sq[:, None] + sq[None, :] - 2.0 * xl @ xl.T, 0.0)
    np.fill_diagonal(dist, np.inf)
    if edges is not None:
        local = np.full(len(lengths), -1)
        local[long] = np.arange(m)
        a, b = local[edges[0]], local[edges[1]]
        both = (a >= 0) & (b >= 0)
        iu, ju = np.minimum(a[both], b[both]), np.maximum(a[both], b[both])
    else:
        kk = m - 1 if k is None else min(k, m - 1)
        nn = np.argsort(dist, axis=1, kind="stable")[:, :kk]
        near = np.zeros((m, m), dtype=bool)
        near[np.repeat(np.arange(m), kk), nn.ravel()] = True
        iu, ju = np.nonzero(np.triu(near & near.T, 1))
    order = np.lexsort((ju, iu, dist[iu, ju]))
    counts = counts.tocsr()
    fams = [set(counts[long[i]].indices.tolist()) for i in range(m)]
    root = list(range(m))
    members = {i: [i] for i in range(m)}

    def find(i: int) -> int:
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i

    out = []
    tag = "knn" if edges is not None else "all" if k is None else str(k)
    for t in order:
        a, b = find(int(iu[t])), find(int(ju[t]))
        if a == b or fams[a] & fams[b]:
            continue
        a, b = min(a, b), max(a, b)
        root[b] = a
        fams[a] |= fams[b]
        members[a] += members.pop(b)
        out.append((f"G{tag}.{len(out)}", np.sort(long[members[a]])))
    return out


def weighted_kmeans(xs: np.ndarray, w: np.ndarray, init: np.ndarray, max_iter: int = 100):
    xs = xs.astype(np.float64)
    centres = init.astype(np.float64).copy()
    k, m = len(centres), len(xs)
    xx = np.einsum("ij,ij->i", xs, xs)
    labels = None
    cols = np.arange(m)
    for _ in range(max_iter):
        d = xx[:, None] - 2.0 * xs @ centres.T + np.einsum("ij,ij->i", centres, centres)[None, :]
        new = d.argmin(axis=1)
        if labels is not None and np.array_equal(new, labels):
            break
        labels = new
        onehot = sparse.csr_matrix((w, (labels, cols)), shape=(k, m))
        mass = np.asarray(onehot.sum(axis=1)).ravel()
        sums = onehot @ xs
        keep = mass > 0
        centres[keep] = sums[keep] / mass[keep, None]
    return labels


def median_family_seeds(sub: sparse.csr_matrix, hmm_length: np.ndarray):
    """Local row indices of the contigs carrying the median family (or None)."""
    per_family = np.asarray((sub > 0).sum(axis=0)).ravel()
    present = np.flatnonzero(per_family)
    if not len(present):
        return None
    ordered = np.sort(per_family[present])
    median = ordered[len(ordered) // 2]
    if median < 2:
        return None
    tied = present[per_family[present] == median]
    chosen = tied[np.argmin(hmm_length[tied])]
    return np.flatnonzero(np.asarray(sub[:, chosen].todense()).ravel() > 0)


def split_candidates(pool, x, counts, lengths, hmm_length):
    """Marker-guided k-means parts of every candidate whose median family is duplicated."""
    counts = counts.tocsr()
    seen: set[bytes] = set()
    out, n_split = [], 0
    for name, members in pool:
        members = np.unique(members)
        key = members.tobytes()
        if key in seen or len(members) < 3:
            continue
        seen.add(key)
        seeds = median_family_seeds(counts[members], hmm_length)
        if seeds is None or len(seeds) >= len(members):
            continue
        n_split += 1
        labels = weighted_kmeans(x[members], lengths[members].astype(np.float64), x[members[seeds]])
        for j in range(len(seeds)):
            part = members[labels == j]
            if part.size:
                out.append((f"K.{name}.{j}", part))
    return out, n_split
