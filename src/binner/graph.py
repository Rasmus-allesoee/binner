"""Contig graphs and graph clustering: exact kNN and a grid of Leiden runs.

Purpose: turn per-contig feature vectors into many clusterings, from coarse to
fine, so that a selector can pick the best bin for each genome. The design is
COMEBin 1.1.0's Leiden grid (`cluster.py`, `leiden_grid.py`), adapted:
- neighbours are exact (COMEBin uses an approximate HNSW index);
- the kNN graph is made undirected and keeps each pair once (COMEBin keeps an
  edge only when the source index is larger, which drops some one-sided pairs);
- edge bandwidths are relative to the median neighbour distance, because our
  features are not on a unit sphere as COMEBin's embeddings are.

Inputs: a float feature matrix (contigs x dimensions), contig sizes (bp) as
node sizes, and the grid (edge percentile, bandwidth, resolution).
Method, for each grid point:
- keep edges whose squared distance is at most that percentile of all edge
  distances;
- weight each kept edge exp(-d / (bandwidth * median d));
- run Leiden with the RBER quality function (a random graph with the same
  density is the null model), node size = contig length, until no improvement,
  with a fixed random seed. Optionally some nodes keep their own community
  (COMEBin fixes marker seed contigs this way, so two seeds never merge).
Output: an (n_runs, n_contigs) int32 label matrix. Results do not depend on the
number of worker processes.
"""

from __future__ import annotations

import multiprocessing
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class LeidenRun:
    """One grid point: edge percentile kept (0-100], relative bandwidth, resolution."""

    percentile: float
    bandwidth: float
    resolution: float

    def __post_init__(self) -> None:
        if not 0 < self.percentile <= 100:
            raise ValueError("percentile must be in (0, 100]")
        if self.bandwidth <= 0 or self.resolution <= 0:
            raise ValueError("bandwidth and resolution must be positive")


def knn(
    x: np.ndarray, k: int, *, threads: int = 1, chunk_rows: int | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Exact k nearest neighbours by Euclidean distance, excluding each row itself.

    Returns (indices, squared distances), both (n, k), sorted by distance then
    index. Distances are computed in float64 in row chunks.
    """
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    if not 1 <= k < n:
        raise ValueError(f"k must be between 1 and n - 1 (n = {n})")
    norms = np.einsum("ij,ij->i", x, x)
    rows = chunk_rows or max(1, int(2e7 // n))
    starts = list(range(0, n, rows))
    out_idx = np.empty((n, k), dtype=np.int64)
    out_d = np.empty((n, k), dtype=np.float32)

    def one(start: int) -> None:
        stop = min(start + rows, n)
        d = norms[start:stop, None] + norms[None, :] - 2.0 * (x[start:stop] @ x.T)
        np.maximum(d, 0.0, out=d)
        d[np.arange(stop - start), np.arange(start, stop)] = np.inf  # never your own neighbour
        part = np.argpartition(d, k - 1, axis=1)[:, :k]
        part_d = np.take_along_axis(d, part, axis=1)
        order = np.lexsort((part, part_d), axis=1)
        out_idx[start:stop] = np.take_along_axis(part, order, axis=1)
        out_d[start:stop] = np.take_along_axis(part_d, order, axis=1)

    if threads <= 1:
        for s in starts:
            one(s)
    else:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            list(pool.map(one, starts))
    return out_idx, out_d


def knn_edges(indices: np.ndarray, sqdist: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Undirected edges (u < v, each pair once, sorted) and their squared distances."""
    n, k = indices.shape
    src = np.repeat(np.arange(n, dtype=np.int64), k)
    dst = indices.reshape(-1).astype(np.int64)
    d = sqdist.reshape(-1).astype(np.float64)
    u, v = np.minimum(src, dst), np.maximum(src, dst)
    key = u * n + v
    order = np.lexsort((d, key))
    key, u, v, d = key[order], u[order], v[order], d[order]
    first = np.ones(len(key), dtype=bool)
    first[1:] = key[1:] != key[:-1]
    return u[first], v[first], d[first]


# Worker state for the Leiden runs, built once per process.
_STATE: dict = {}


def _init(n, u, v, d, node_sizes, fixed, seed) -> None:
    _STATE.clear()
    _STATE.update(
        n=n,
        u=u,
        v=v,
        d=d,
        scale=float(np.median(d)) if len(d) else 1.0,
        node_sizes=[int(s) for s in node_sizes],
        fixed=None if fixed is None else [bool(f) for f in fixed],
        seed=seed,
        graphs={},
    )


def _graph(percentile: float):
    import igraph

    graphs = _STATE["graphs"]
    if percentile not in graphs:
        d = _STATE["d"]
        keep = d <= np.percentile(d, percentile) if len(d) else np.zeros(0, dtype=bool)
        edges = np.column_stack([_STATE["u"][keep], _STATE["v"][keep]])
        graph = igraph.Graph(n=_STATE["n"], edges=edges.tolist(), directed=False)
        graphs[percentile] = (graph, d[keep], set())
    return graphs[percentile]


def _run(run: LeidenRun) -> np.ndarray:
    import leidenalg

    graph, dist, weighted = _graph(run.percentile)
    attr = f"w{run.bandwidth!r}"
    if attr not in weighted:
        graph.es[attr] = np.exp(-dist / (run.bandwidth * _STATE["scale"])).tolist()
        weighted.add(attr)
    partition = leidenalg.RBERVertexPartition(
        graph,
        weights=attr,
        node_sizes=_STATE["node_sizes"],
        resolution_parameter=run.resolution,
    )
    optimiser = leidenalg.Optimiser()
    optimiser.consider_comms = leidenalg.ALL_NEIGH_COMMS
    optimiser.refine_consider_comms = leidenalg.ALL_NEIGH_COMMS
    optimiser.set_rng_seed(_STATE["seed"])
    if _STATE["fixed"] is None:
        optimiser.optimise_partition(partition, n_iterations=-1)
    else:
        optimiser.optimise_partition(
            partition, n_iterations=-1, is_membership_fixed=_STATE["fixed"]
        )
    return np.asarray(partition.membership, dtype=np.int32)


def leiden_grid(
    n: int,
    u: np.ndarray,
    v: np.ndarray,
    d: np.ndarray,
    node_sizes: np.ndarray,
    runs: list[LeidenRun],
    *,
    seed: int = 0,
    fixed: np.ndarray | None = None,
    threads: int = 1,
) -> np.ndarray:
    """Run Leiden at every grid point; returns an (n_runs, n) int32 label matrix."""
    if len(node_sizes) != n or (fixed is not None and len(fixed) != n):
        raise ValueError("node_sizes and fixed must have one entry per node")
    args = (n, u, v, d, node_sizes, fixed, seed)
    if threads <= 1 or len(runs) <= 1:
        _init(*args)
        labels = [_run(r) for r in runs]
    else:
        # Grid points that share a percentile share a graph, so give each worker a
        # contiguous block of the (percentile-sorted) grid.
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(
            max_workers=min(threads, len(runs)),
            mp_context=context,
            initializer=_init,
            initargs=args,
        ) as pool:
            labels = list(pool.map(_run, runs, chunksize=max(1, len(runs) // (4 * threads))))
    if not labels:
        return np.zeros((0, n), dtype=np.int32)
    return np.vstack(labels)
