"""E074: where the cleaner is limited on Oral real (truth only to diagnose).

Usage: python diag74.py
With a perfect scorer (truth ranks foreign and unknown contigs first), what do the policies give
by truth: P-check judged by checkm2-counts, P-check with a removed-bp guard, and removal of
exactly the truth-flagged contigs (the ceiling)? This separates the scorer's limit from the
policy's. Writes diag74-oral.json.
"""

from __future__ import annotations

import json

import numpy as np

import lib74 as L
from cm2 import CheckM2
from reach74 import MIN_BIN_BP, MODELS, score_pieces, truth_eval

run = L.load("oral")
model = CheckM2(MODELS, threads=4)
pieces = {k: v for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
base = score_pieces(model, run, pieces)


def truth_flag(idx):
    g = run.genome[idx]
    known = g >= 0
    if not known.any():
        return np.zeros(len(idx), bool)
    main = np.argmax(np.bincount(g[known], weights=run.lengths[idx][known]))
    return g != main  # foreign or unknown


out = {}
for guard in (None, 1.0, 0.5):
    newp = dict(pieces)
    for key, idx in pieces.items():
        c0, k0, _ = base[key]
        if c0 <= 50:
            continue
        flag = truth_flag(idx)
        order = np.argsort(~flag, kind="stable")  # flagged first, then the rest
        cum = np.cumsum(run.lengths[idx][order])
        limit = int(np.searchsorted(cum, 0.30 * cum[-1]))
        ms = list(range(1, min(limit, 60) + 1))
        if not ms:
            continue
        subsets = [np.sort(idx[order[m:]]) for m in ms]
        comp, cont, _ = model.score(L.membership_of(run, subsets), run.ann)
        removed = 100 * (cum[np.array(ms) - 1] / cum[-1])
        q = comp - 5 * cont
        ok = q >= c0 - 5 * k0 + 1
        if guard is not None:  # contamination must fall by at least `guard` x the removed bp share
            ok &= (k0 - cont) >= guard * removed
        if ok.any():
            j = int(np.argmax(np.where(ok, q, -1e9)))
            newp[key] = subsets[j]
    merged = dict(run.pieces)
    merged.update(newp)
    out[f"perfect_scorer_check_guard_{guard}"] = truth_eval(run, merged)
merged = dict(run.pieces)
merged.update({k: v[~truth_flag(v)] for k, v in pieces.items()})
out["remove_exactly_flagged"] = truth_eval(run, merged)
out["before"] = truth_eval(run, run.pieces)
print(json.dumps(out, indent=1))
L.save_json(out, L.HERE / "diag74-oral.json")
