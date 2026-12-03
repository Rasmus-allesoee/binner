"""The graph stage: exact kNN, undirected edges and the Leiden grid."""

from __future__ import annotations

import numpy as np
import pytest

from binner.graph import LeidenRun, knn, knn_edges, leiden_grid, leiden_workers


def blobs(n_per: int = 60, dim: int = 5, seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    centres = np.array([[0.0] * dim, [10.0] * dim, [-10.0] + [0.0] * (dim - 1)])
    x = np.vstack([c + rng.normal(size=(n_per, dim)) for c in centres]).astype(np.float32)
    return x, np.repeat(np.arange(3), n_per)


def test_knn_is_exact_and_excludes_self():
    x = np.array([[0.0], [1.0], [3.0], [7.0], [12.0]], dtype=np.float32)
    idx, d2 = knn(x, 2)
    assert idx.tolist() == [[1, 2], [0, 2], [1, 0], [2, 4], [3, 2]]
    assert d2[0].tolist() == [1.0, 9.0]


def test_knn_with_duplicate_rows_still_excludes_self():
    x = np.zeros((4, 3), dtype=np.float32)
    idx, d2 = knn(x, 3)
    for i in range(4):
        assert i not in idx[i] and sorted(idx[i]) == sorted(set(range(4)) - {i})
    assert not d2.any()


def test_knn_threads_and_chunks_agree():
    x, _ = blobs()
    a = knn(x, 7, threads=1)
    b = knn(x, 7, threads=2, chunk_rows=13)
    assert np.array_equal(a[0], b[0]) and np.allclose(a[1], b[1])


def test_knn_edges_are_undirected_and_unique():
    idx = np.array([[1, 2], [0, 2], [1, 0]])
    d2 = np.array([[1.0, 4.0], [1.0, 2.0], [2.0, 4.0]], dtype=np.float32)
    u, v, d = knn_edges(idx, d2)
    assert list(zip(u.tolist(), v.tolist(), d.tolist(), strict=True)) == [
        (0, 1, 1.0),
        (0, 2, 4.0),
        (1, 2, 2.0),
    ]


def test_leiden_recovers_separated_groups():
    # RBER's penalty grows with node size (bp), so the resolution that keeps a group
    # whole depends on scale; 0.05 suits this toy graph of 5 kb nodes.
    x, truth = blobs()
    u, v, d = knn_edges(*knn(x, 10))
    sizes = np.full(len(x), 5000)
    runs = [LeidenRun(100, 1.0, 0.05), LeidenRun(50, 0.5, 0.05)]
    labels = leiden_grid(len(x), u, v, d, sizes, runs, seed=1)
    assert labels.shape == (2, len(x))
    # With every edge kept, each group is exactly one community.
    for g in range(3):
        assert len(set(labels[0][truth == g])) == 1
    assert len(set(labels[0])) == 3
    # Keeping only the closer half of the edges can leave a node isolated (its own
    # community), but no community ever spans two groups.
    for row in labels:
        for label in set(row):
            assert len(set(truth[row == label])) == 1


def test_higher_resolution_gives_more_communities():
    x, _ = blobs()
    u, v, d = knn_edges(*knn(x, 10))
    sizes = np.full(len(x), 5000)
    runs = [LeidenRun(100, 1.0, r) for r in (0.05, 5.0, 500.0)]
    counts = [len(set(row)) for row in leiden_grid(len(x), u, v, d, sizes, runs, seed=1)]
    assert counts[0] <= counts[1] <= counts[2] and counts[2] > counts[0]


def test_fixed_nodes_never_share_a_community():
    x, truth = blobs()
    u, v, d = knn_edges(*knn(x, 10))
    sizes = np.full(len(x), 5000)
    fixed = np.zeros(len(x), dtype=bool)
    fixed[[0, 1]] = True  # two nodes of the same group
    (row,) = leiden_grid(len(x), u, v, d, sizes, [LeidenRun(100, 1.0, 0.05)], seed=1, fixed=fixed)
    assert row[0] != row[1]
    assert set(row[truth == 1]) == {row[60]}  # the other groups are untouched


def test_leiden_is_deterministic_across_processes():
    x, _ = blobs()
    u, v, d = knn_edges(*knn(x, 10))
    sizes = np.full(len(x), 5000)
    runs = [LeidenRun(p, b, r) for p in (50, 100) for b in (0.5, 2.0) for r in (0.05, 5.0)]
    one = leiden_grid(len(x), u, v, d, sizes, runs, seed=3, threads=1)
    two = leiden_grid(len(x), u, v, d, sizes, runs, seed=3, threads=2)
    assert np.array_equal(one, two)


def test_leiden_run_validates():
    with pytest.raises(ValueError):
        LeidenRun(0, 1.0, 1.0)
    with pytest.raises(ValueError):
        LeidenRun(50, 0.0, 1.0)


def test_leiden_workers_are_capped_by_memory():
    # Each worker holds one graph: about 150 bytes per edge at its peak (E051).
    assert leiden_workers(1_000, n_runs=96, threads=8, memory_bytes=64e9) == 8
    assert leiden_workers(1_000, n_runs=4, threads=8, memory_bytes=64e9) == 4
    # Cluster-and-split on all of Oral: about 43 million edges on a 128 GB VM.
    oral = leiden_workers(43_000_000, n_runs=96, threads=32, memory_bytes=128e9)
    assert 4 <= oral < 32
    assert leiden_workers(10**12, n_runs=96, threads=32, memory_bytes=1e9) == 1
