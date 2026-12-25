"""E076: the own-sample depth gate (iteration 6), shared by trec76 and real76.

A contig may join a bin only if its own-sample log depth deviates from the bin's bp-weighted
median by no more than the 95th percentile of the bin's own members' deviations (deviations in
units of the bin's spread, as rec76's `depth_abs_z`). Per bin, no labels.
"""

from __future__ import annotations

import numpy as np

from rec76 import wmedian


def member_q95(run, keys) -> np.ndarray:
    q = np.zeros(len(keys))
    for b, k in enumerate(keys):
        idx = run.pieces[k]
        w = run.lengths[idx].astype(float)
        w /= w.sum()
        own = run.logdepth[idx, run.own_col[idx]]
        m = wmedian(own, w)
        s = wmedian(np.abs(own - m), w) + 0.05
        q[b] = np.percentile(np.abs(own - m) / s, 95)
    return q


def depth_ok(run, keys, p: np.ndarray, abs_z: np.ndarray) -> np.ndarray:
    return abs_z <= member_q95(run, keys)[p]
