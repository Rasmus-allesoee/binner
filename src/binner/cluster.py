"""Clustering methods that turn per-contig features into bins.

`hdbscan_bins` is a deliberately simple *floor* baseline: standardized
composition and abundance features clustered with HDBSCAN. It exists so the
pipeline and benchmark harness work end to end and so every real method has a
transparent reference to beat. It is not the product algorithm.
"""

from __future__ import annotations

import numpy as np
from sklearn.cluster import HDBSCAN


def standardize(x: np.ndarray) -> np.ndarray:
    """Zero-mean, unit-variance columns; constant columns become zero."""
    x = np.asarray(x, dtype=np.float64)
    std = x.std(axis=0)
    std[std == 0] = 1.0
    return (x - x.mean(axis=0)) / std


def hdbscan_bins(features: np.ndarray, min_cluster_size: int = 10) -> np.ndarray:
    """Cluster rows of `features`; returns integer labels, with -1 for unclustered rows."""
    if len(features) < max(2, min_cluster_size):
        return np.full(len(features), -1, dtype=np.int64)
    model = HDBSCAN(min_cluster_size=min_cluster_size, copy=True)
    return model.fit_predict(features).astype(np.int64)
