"""E074: is real contamination separable with lib74's features at all? (Oral real, truth)

Usage: python diag74b.py
A supervised upper bound: LightGBM on lib74's features with truth labels (flagged = a known
genome other than the piece's main one, or unknown), five folds grouped by piece, over the
pieces checkm2-counts rates over 50% complete. Reports the cross-validated AUC, and the truth
NC when each piece drops the contigs its out-of-fold score puts at or above t, for a sweep of
t (the best t is an oracle choice). Writes diag74b-oral.json.
"""

from __future__ import annotations

import json

import lightgbm as lgb
import numpy as np
from sklearn.metrics import roc_auc_score

import lib74 as L
from cm2 import CheckM2
from reach74 import MIN_BIN_BP, MODELS, score_pieces, truth_eval

run = L.load("oral")
model = CheckM2(MODELS, threads=4)
pieces = {k: v for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
base = score_pieces(model, run, pieces)
nn = np.load(L.SCRATCH / "oral" / "knn20.npy")
clean = [v for k, v in pieces.items() if base[k][0] > 90 and base[k][1] < 2]
sc = L.single_copy_kos(run, clean)
keys = [k for k in pieces if base[k][0] > 50]
X, y, grp, foreign = [], [], [], []
for gi, k in enumerate(keys):
    idx = pieces[k]
    g = run.genome[idx]
    known = g >= 0
    if not known.any():
        continue
    main = np.argmax(np.bincount(g[known], weights=run.lengths[idx][known]))
    X.append(L.features(run, idx, nn, sc))
    y.append(g != main)
    foreign.append(known & (g != main))
    grp.append(np.full(len(idx), gi))
X, y, grp, foreign = np.vstack(X), np.concatenate(y), np.concatenate(grp), np.concatenate(foreign)
rng = np.random.default_rng(0)
fold_of = rng.integers(0, 5, len(keys))[grp]
oof = np.zeros(len(y))
for f in range(5):
    tr, te = fold_of != f, fold_of == f
    m = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=40,
                           subsample=0.8, subsample_freq=1, colsample_bytree=0.8, verbose=-1)
    m.fit(X[tr], y[tr])
    oof[te] = m.predict_proba(X[te])[:, 1]
known_or_flag = foreign | ~y  # foreign vs main, unknown excluded
out = {"contigs": int(len(y)), "flagged": int(y.sum()), "foreign": int(foreign.sum()),
       "auc_flagged": float(roc_auc_score(y, oof)),
       "auc_foreign_vs_main": float(roc_auc_score(foreign[known_or_flag], oof[known_or_flag]))}
sweep = {}
for t in (0.3, 0.5, 0.7, 0.8, 0.9):
    newp = dict(run.pieces)
    for gi, k in enumerate(keys):
        sel = grp == gi
        if sel.any():
            newp[k] = pieces[k][oof[sel] < t]
    sweep[str(t)] = truth_eval(run, newp)
out["truth_by_threshold"] = sweep
out["before"] = truth_eval(run, run.pieces)
print(json.dumps(out, indent=1))
L.save_json(out, L.HERE / "diag74b-oral.json")
