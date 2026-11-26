"""Abundance features from per-sample read depth.

Contigs from the same genome should have similar depth in every sample, so the
depth profile across samples is the second main binning signal after composition.
"""

from __future__ import annotations

import numpy as np

TRANSFORMS = ("log1p", "relative", "none")


def abundance_features(depth: np.ndarray, transform: str = "log1p") -> np.ndarray:
    """Transform an (n_contigs, n_samples) depth matrix into float32 features.

    - "log1p": log(1 + depth), which compresses the wide dynamic range of depth.
    - "relative": each sample column divided by its total, so that samples
      sequenced at different depths become comparable.
    - "none": depth unchanged.
    """
    if depth.ndim != 2:
        raise ValueError("depth must be a 2-D (contigs x samples) array")
    if transform == "log1p":
        out = np.log1p(depth)
    elif transform == "relative":
        totals = depth.sum(axis=0, keepdims=True)
        totals[totals == 0] = 1.0
        out = depth / totals
    elif transform == "none":
        out = depth
    else:
        raise ValueError(f"unknown abundance transform {transform!r}; choose from {TRANSFORMS}")
    return np.asarray(out, dtype=np.float32)
