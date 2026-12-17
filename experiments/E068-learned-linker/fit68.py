"""E068 step 3a: oracle classifiers of cross-sample overlaps (truth labels, out of fold by genome).

Reads cands68.py's feature file. Rows with a truth class (both contigs labelled) train and are
scored; every cross-sample row gets an out-of-fold probability of joining one genome. Folds
are grouped by genome (`group`: the genome of the first labelled contig), so a row is scored
by a model that never saw its genome: the product's model will be applied to genomes v0 has
not binned. Rows with neither contig labelled go to a fold by a hash of their index.

Models: gradient boosting (sklearn's HistGradientBoostingClassifier) on every feature;
logistic regression on standardised features; divergence alone (as a score) for reference.
Ablation (one grouped 80/20 split): boosting on growing sets of feature blocks.

Usage: python fit68.py FEATURES_NPZ OUT_PREFIX [--folds 5] [--train-max 1500000]
Output: OUT_PREFIX-probs.npz (p_gbm, p_lr per cross-sample row) and OUT_PREFIX-fit.json.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score

BLOCKS = {
    "alignment": ("log_n", "counted", "divergence", "div_over_q10", "subs_share",
                  "indels_per_kb", "indel_bp_per_event", "in_hang", "clusters_per_kb",
                  "edits_per_cluster", "max50", "first50", "last50", "middle_per_kb",
                  "longest_exact_share"),
    "geometry": ("contained", "log_la", "log_lb", "log_min_len", "reach_a", "reach_b", "flush"),
    "context": ("over_a", "over_b", "own_a", "own_b", "samples_a", "samples_b", "log_deg_a",
                "log_deg_b", "support", "support_share"),
    "depth": ("log_own_a", "log_own_b", "own_log_ratio", "g_stat", "g_per_df", "df",
              "mean_abs_log", "profile_corr", "presence_disagree"),
    "composition": ("tnf_l1", "gc_diff"),
}  # fmt: skip
LENGTHS = ((31, 100), (100, 300), (300, 1000), (1000, 10**9))


def gbm(seed: int = 0) -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(max_iter=300, learning_rate=0.1, max_leaf_nodes=63,
                                          min_samples_leaf=200, l2_regularization=1.0,
                                          early_stopping=True, validation_fraction=0.1,
                                          n_iter_no_change=20, random_state=seed)  # fmt: skip


def folds_of(group: np.ndarray, k: int, seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    g = np.unique(group[group >= 0])
    fold_of_group = dict(zip(g.tolist(), rng.integers(0, k, len(g)).tolist(), strict=True))
    out = np.array([fold_of_group.get(x, -1) for x in group.tolist()], dtype=np.int64)
    none = out < 0
    out[none] = (np.flatnonzero(none) * 2654435761 % 2**32) % k
    return out


def scores(y: np.ndarray, p: np.ndarray, n: np.ndarray) -> dict:
    out = {"auc": round(float(roc_auc_score(y, p)), 4),
           "ap": round(float(average_precision_score(y, p)), 4)}  # fmt: skip
    for lo, hi in LENGTHS:
        m = (n >= lo) & (n < hi)
        if m.sum() > 100 and 0 < y[m].mean() < 1:
            out[f"auc_{lo}"] = round(float(roc_auc_score(y[m], p[m])), 4)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("features")
    ap.add_argument("out")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--train-max", type=int, default=1_500_000)
    a = ap.parse_args()
    z = np.load(a.features)
    X, names, y, group = z["X"], [str(x) for x in z["names"]], z["y"], z["group"]
    n = np.exp(X[:, names.index("log_n")])
    col = {k: i for i, k in enumerate(names)}
    lab = y >= 0
    fold = folds_of(group, a.folds)
    rng = np.random.default_rng(1)
    report: dict = {"rows": len(y), "labelled": int(lab.sum()), "same_share": round(float(y[lab].mean()), 4)}
    t0 = time.time()

    p_gbm = np.zeros(len(y), dtype=np.float32)
    p_lr = np.zeros(len(y), dtype=np.float32)
    iters = []
    for f in range(a.folds):
        tr = np.flatnonzero(lab & (fold != f))
        if len(tr) > a.train_max:
            tr = np.sort(rng.choice(tr, a.train_max, replace=False))
        te = fold == f
        m = gbm(f).fit(X[tr], y[tr])
        iters.append(int(m.n_iter_))
        p_gbm[te] = m.predict_proba(X[te])[:, 1]
        mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-6
        lr = LogisticRegression(max_iter=300, C=1.0).fit((X[tr] - mu) / sd, y[tr])
        p_lr[te] = lr.predict_proba((X[te] - mu) / sd)[:, 1]
        print(json.dumps({"fold": f, "train": len(tr), "iters": iters[-1],
                          "seconds": round(time.time() - t0)}), flush=True)  # fmt: skip
    report["gbm_iters"] = iters
    yl, nl = y[lab], n[lab]
    report["oof"] = {
        "gbm": scores(yl, p_gbm[lab], nl),
        "logistic": scores(yl, p_lr[lab], nl),
        "divergence": scores(yl, -X[lab, col["divergence"]], nl),
    }
    print(json.dumps(report["oof"]), flush=True)

    # ablation: growing blocks, one grouped split (fold 0 held out)
    tr = np.flatnonzero(lab & (fold != 0))
    if len(tr) > a.train_max:
        tr = np.sort(rng.choice(tr, a.train_max, replace=False))
    te = np.flatnonzero(lab & (fold == 0))
    used: list[int] = []
    report["ablation"] = {}
    for block, keys in BLOCKS.items():
        used += [col[k] for k in keys]
        m = gbm(0).fit(X[np.ix_(tr, used)], y[tr])
        p = m.predict_proba(X[np.ix_(te, used)])[:, 1]
        report["ablation"][f"+{block}"] = scores(y[te], p, n[te])
        print(json.dumps({block: report["ablation"][f"+{block}"]}), flush=True)
    for block, keys in BLOCKS.items():  # each block alone
        idx = [col[k] for k in keys]
        m = gbm(0).fit(X[np.ix_(tr, idx)], y[tr])
        p = m.predict_proba(X[np.ix_(te, idx)])[:, 1]
        report["ablation"][f"only_{block}"] = scores(y[te], p, n[te])
    report["seconds"] = round(time.time() - t0)
    out = Path(a.out)
    np.savez(out.with_name(out.name + "-probs.npz"), p_gbm=p_gbm, p_lr=p_lr, fold=fold)
    out.with_name(out.name + "-fit.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({"ablation": report["ablation"]}), flush=True)


if __name__ == "__main__":
    main()
