"""E067: can composition or depth tell apart the genomes a binning merged? (truth oracle)

For each lost real genome g and its main contaminant h in g's best bin (merged67's rows),
the bin's contigs of g and of h in that sample are separated by a logistic regression on
- `tnf`: canonical tetranucleotide frequencies (136, log with a pseudocount);
- `depth`: log depth in every column of the depth file (v0's `sam` columns);
- `both`.
Scores are out-of-fold (5-fold, stratified) AUCs, overall and by contig length. This is an
oracle of what the features hold: the labels come from truth and the model is fitted inside
the bin, so it is an upper bound for any truth-free use of the same features.

Usage: python sep67.py CONTIGS SEPARATOR TRUTH DEPTH MERGED_JSON ARM BINS
"""

from __future__ import annotations

import gzip
import json
import sys
from itertools import product
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from binner import link
from binner.io import read_bins

HERE = Path(__file__).resolve().parent
KMERS = ["".join(p) for p in product("ACGT", repeat=4)]
COMP = str.maketrans("ACGT", "TGCA")
CANON = sorted({min(k, k.translate(COMP)[::-1]) for k in KMERS})
TO_CANON = np.array([CANON.index(min(k, k.translate(COMP)[::-1])) for k in KMERS])
LENGTHS = ((0, 1000), (1000, 2500), (2500, 5000), (5000, 10**9))


def tnf(seq: np.ndarray) -> np.ndarray:
    s = seq.astype(np.int64)
    ok = (s[:-3] < 4) & (s[1:-2] < 4) & (s[2:-1] < 4) & (s[3:] < 4)
    idx = (s[:-3] * 64 + s[1:-2] * 16 + s[2:-1] * 4 + s[3:])[ok]
    c = np.bincount(TO_CANON[idx], minlength=len(CANON)).astype(float) + 0.5
    return np.log(c / c.sum())


def main(contigs_path, sep, truth_path, depth_path, merged_json, arm, bins_path) -> None:
    rows = json.loads(Path(merged_json).read_text())[arm]["rows"]
    bins = read_bins(bins_path)
    want = {}
    for r in rows:
        want[(r["bin"], r["sample"])] = (r["genome"], r["contaminant"])
    genome = {}
    with open(truth_path) as fh:
        fh.readline()
        for line in fh:
            c, g, _ = line.rstrip("\n").split("\t")
            genome[c] = g
    chosen = {}
    for c, b in bins.items():
        s = c.split(sep, 1)[0]
        pair = want.get((b, s))
        if pair and genome.get(c) in pair:
            chosen[c] = (b, s, int(genome[c] == pair[0]))
    contigs = link.read_contigs(contigs_path, sep)
    pos = {c: i for i, c in enumerate(contigs.names) if c in chosen}
    depth = {}
    with gzip.open(depth_path, "rt") as fh:
        fh.readline()
        for line in fh:
            c, rest = line.split("\t", 1)
            if c in chosen:
                depth[c] = np.log(np.array(rest.split(), dtype=float) + 0.01)
    per_bin = {}
    for c, (b, s, y) in chosen.items():
        i = pos[c]
        seq = contigs.seq[contigs.start[i]:contigs.start[i + 1]]
        per_bin.setdefault((b, s), []).append((c, y, len(seq), tnf(seq), depth[c]))
    out_rows, pooled = [], {f: {"y": [], "p": [], "len": [], "w": []} for f in ("tnf", "depth", "both")}
    for (b, s), items in per_bin.items():
        y = np.array([x[1] for x in items])
        n_min = min(y.sum(), len(y) - y.sum())
        if n_min < 5:
            continue
        L = np.array([x[2] for x in items])
        X = {"tnf": np.array([x[3] for x in items]), "depth": np.array([x[4] for x in items])}
        X["both"] = np.hstack([X["tnf"], X["depth"]])
        res = {"bin": b, "sample": s, "contigs_g": int(y.sum()), "contigs_h": int(len(y) - y.sum())}
        folds = StratifiedKFold(n_splits=min(5, int(n_min)), shuffle=True, random_state=0)
        for f, Xf in X.items():
            p = np.zeros(len(y))
            for tr, te in folds.split(Xf, y):
                m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))
                m.fit(Xf[tr], y[tr])
                p[te] = m.predict_proba(Xf[te])[:, 1]
            res[f"auc_{f}"] = round(float(roc_auc_score(y, p)), 3)
            pooled[f]["y"] += y.tolist()
            pooled[f]["p"] += p.tolist()
            pooled[f]["len"] += L.tolist()
        out_rows.append(res)
    summary = {"bins": len(out_rows)}
    for f in ("tnf", "depth", "both"):
        aucs = [r[f"auc_{f}"] for r in out_rows]
        summary[f"median_auc_{f}"] = round(float(np.median(aucs)), 3)
        summary[f"bins_auc_{f}_ge_0.95"] = sum(a >= 0.95 for a in aucs)
    summary["by_length"] = {}
    # by length: out-of-fold scores pooled over bins (each bin's model is fitted inside it)
    for f in ("tnf", "depth", "both"):
        y = np.array(pooled[f]["y"])
        p = np.array(pooled[f]["p"])
        L = np.array(pooled[f]["len"])
        for lo, hi in LENGTHS:
            m = (L >= lo) & (L < hi)
            if m.sum() > 20 and 0 < y[m].mean() < 1:
                summary["by_length"][f"{f} {lo}-{hi}"] = {
                    "contigs": int(m.sum()), "auc": round(float(roc_auc_score(y[m], p[m])), 3)}
    print(json.dumps(summary, indent=1))
    for r in out_rows:
        print(r)
    (HERE / f"sep67-{arm}.json").write_text(json.dumps({"summary": summary, "bins": out_rows}, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
