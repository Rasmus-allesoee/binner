"""E068 step 4a: truth-free training labels for the learned linker, from v0's per-sample bins.

v0's per-sample result (each bin lies in one sample) is what the pooled pass receives. A
cross-sample candidate overlap between contigs of two *confident* bins (marker completeness
>= --min-comp, contamination <= --max-cont) is labelled
- 1 if the two bins match: each is the other's best partner in the other's sample, by the
  total length of candidate overlaps between their contigs (mutual best);
- 0 if they do not match.
Truth (the features file's `y`) only measures how right these labels are. A gradient-boosting
model is then fitted on the self-labels and scored against truth on every labelled row; its
probabilities are written in fit68.py's format (`p_gbm`) for arms68.py.

Usage: python self68.py CONTIGS CANDS_NPZ FEATURES_NPZ BINS_TSV SELECTION_TSV OUT_PREFIX
       [--min-comp 30] [--max-cont 5] [--drop FEATURE,...]
"""

from __future__ import annotations

import argparse
import gzip
import json
import time
from pathlib import Path

import numpy as np
from fit68 import gbm, scores


def names_of(fasta: str) -> list[str]:
    opener = gzip.open if fasta.endswith(".gz") else open
    with opener(fasta, "rt") as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def best_partner(x: np.ndarray, y: np.ndarray, w: np.ndarray, samp_y: np.ndarray) -> dict:
    """For each (bin x, sample of y): the y with the largest total weight."""
    key = np.stack([x, samp_y, y], axis=1)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    tot = np.bincount(inv.ravel(), w)
    order = np.lexsort((-tot, uniq[:, 1], uniq[:, 0]))
    best = {}
    for k in order:
        xs = (int(uniq[k, 0]), int(uniq[k, 1]))
        if xs not in best:
            best[xs] = int(uniq[k, 2])
    return best


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("contigs")
    ap.add_argument("cands")
    ap.add_argument("features")
    ap.add_argument("bins")
    ap.add_argument("selection")
    ap.add_argument("out")
    ap.add_argument("--min-comp", type=float, default=30.0)
    ap.add_argument("--max-cont", type=float, default=5.0)
    ap.add_argument("--drop", default="")
    ap.add_argument("--train-max", type=int, default=1_500_000)
    a = ap.parse_args()
    t0 = time.time()
    names = names_of(a.contigs)
    where = {c: i for i, c in enumerate(names)}
    sel = [r.split("\t") for r in Path(a.selection).read_text().splitlines()[1:]]
    good = {r[0] for r in sel if float(r[6]) >= a.min_comp and float(r[7]) <= a.max_cont}
    code = {b: i for i, b in enumerate(sorted({r[0] for r in sel}))}
    bin_of = np.full(len(names), -1, dtype=np.int64)
    conf = np.zeros(len(code), dtype=bool)
    for b in good:
        conf[code[b]] = True
    for line in Path(a.bins).read_text().splitlines()[1:]:
        c, b = line.split("\t")
        if b in code and c in where:
            bin_of[where[c]] = code[b]
    c = np.load(a.cands)
    pairs, cross, sample = c["pairs"], c["cross"], c["sample"]
    cp = pairs[c["cross"]]
    f = np.load(a.features)
    X, fnames, y = f["X"], [str(x) for x in f["names"]], f["y"]
    n = np.exp(X[:, fnames.index("log_n")])
    ba, bb = bin_of[cp[:, 0]], bin_of[cp[:, 1]]
    both = (ba >= 0) & (bb >= 0)
    both[both] &= conf[ba[both]] & conf[bb[both]]
    i = np.flatnonzero(both)
    sa, sb = sample[cp[i, 0]], sample[cp[i, 1]]
    best_ab = best_partner(ba[i], bb[i], n[i], sb)
    best_ba = best_partner(bb[i], ba[i], n[i], sa)
    match = np.array([best_ab.get((int(x), int(s))) == int(yb) and best_ba.get((int(yb), int(t))) == int(x)
                      for x, yb, s, t in zip(ba[i], bb[i], sb, sa, strict=True)])  # fmt: skip
    label = np.full(len(cp), -1, dtype=np.int8)
    label[i] = match.astype(np.int8)
    tl = (label >= 0) & (y >= 0)
    report = {
        "confident_bins": int(conf.sum()),
        "bins": len(code),
        "self_labelled": int((label >= 0).sum()),
        "self_positive": int((label == 1).sum()),
        "positive_precision_vs_truth": round(float((y[tl & (label == 1)] == 1).mean()), 4),
        "negative_precision_vs_truth": round(float((y[tl & (label == 0)] == 0).mean()), 4),
        "truth_labelled_among_self": int(tl.sum()),
        "self_label_min_len_quantiles": [
            float(x) for x in np.quantile(np.exp(X[label >= 0, fnames.index("log_min_len")]), [0.1, 0.5, 0.9])
        ],
        "all_min_len_quantiles": [
            float(x) for x in np.quantile(np.exp(X[:, fnames.index("log_min_len")]), [0.1, 0.5, 0.9])
        ],
    }  # fmt: skip
    print(json.dumps(report), flush=True)
    drop = [fnames.index(k) for k in a.drop.split(",") if k]
    keep = [j for j in range(X.shape[1]) if j not in drop]
    tr = np.flatnonzero(label >= 0)
    rng = np.random.default_rng(0)
    if len(tr) > a.train_max:
        tr = np.sort(rng.choice(tr, a.train_max, replace=False))
    m = gbm(0).fit(X[np.ix_(tr, keep)], label[tr])
    p = np.zeros(len(y), dtype=np.float32)
    for s in range(0, len(y), 2_000_000):
        p[s : s + 2_000_000] = m.predict_proba(X[s : s + 2_000_000][:, keep])[:, 1]
    lab = y >= 0
    report["vs_truth_all"] = scores(y[lab], p[lab], n[lab])
    outside = lab & (label < 0)
    report["vs_truth_outside_self"] = scores(y[outside], p[outside], n[outside])
    report["seconds"] = round(time.time() - t0)
    out = Path(a.out)
    np.savez(out.with_name(out.name + "-probs.npz"), p_gbm=p, p_lr=p, label=label)
    out.with_name(out.name + "-self.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()
