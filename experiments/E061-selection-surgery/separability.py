"""E061: can v0's features separate a contaminated candidate at all? (truth, dev sites only)

For each "contaminated" copy of step 1's diagnosis (its best-covering candidate and its
target copy), three truth-assisted oracles ask how far a split could go in v0's
features (TNF + depth), TNF only and depth only:
- `knn`: leave-one-out k-nearest-neighbour vote (k = 10, bp-weighted) among the
  candidate's contigs, with every other contig's true label. The predicted target part
  is scored. This bounds any split that uses local structure in that space.
- `anchors`: only the marker-carrying contigs keep their true label (what a perfect
  marker-anchored assignment would give); every marker-free contig takes the
  bp-weighted vote of its 10 nearest anchors. This bounds a split that labels the
  marker contigs correctly and propagates by nearest neighbours.
- `linear`: a length-weighted logistic regression, trained and scored on the same
  contigs (an in-sample ceiling for a linear cut).

A part is NC if it holds > 90% of the target copy's bp and < 5% of other bp.

Usage: pixi run python experiments/E061-selection-surgery/separability.py SITE [--baseline sam]
Output: separability-<baseline>-<site>.json next to this script, and a summary.
"""

from __future__ import annotations

import argparse
import json
import time

import common as C
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import NearestNeighbors

K = 10


def part_quality(site, members, keep, j) -> dict:
    target = site.copy[members] == j
    bp = site.lengths[members].astype(np.float64)
    mine = bp[keep & target].sum()
    total = bp[keep].sum()
    q = {"completeness": float(mine / site.copy_bp[j]),
         "contamination": float(1 - mine / total) if total else 1.0}  # fmt: skip
    q["nc"] = C.is_nc(q)
    return {k: round(v, 4) if isinstance(v, float) else v for k, v in q.items()}


def vote(x_from, y_from, w_from, x_to, k, exclude_self=False) -> np.ndarray:
    kk = min(k + int(exclude_self), len(x_from))
    nn = NearestNeighbors(n_neighbors=kk).fit(x_from)
    _, idx = nn.kneighbors(x_to)
    if exclude_self:
        idx = idx[:, 1:]
    w = w_from[idx]
    return (w * y_from[idx]).sum(axis=1) > 0.5 * w.sum(axis=1)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("--baseline", default="sam", choices=sorted(C.BASELINES))
    a = p.parse_args()
    t0 = time.perf_counter()
    site = C.load(a.site, a.baseline)
    diag = json.loads((C.HERE / f"diagnose-{a.baseline}-{a.site}.json").read_text())
    by_name = {name: np.sort(np.asarray(m, dtype=np.int64)) for name, m in site.pool}
    copy_of = {tuple(pair): i for i, pair in enumerate(site.copies)}
    spaces = {"v0": np.hstack([site.tnf, site.dep]), "tnf": site.tnf, "depth": site.dep}
    has_marker = np.asarray(site.counts.sum(axis=1)).ravel() > 0
    rows = []
    for r in diag["contaminated"]:
        j = copy_of[tuple(r["pair"])]
        members = by_name[r["candidate"]]
        y = site.copy[members] == j
        w = np.log(site.lengths[members].astype(np.float64))  # damp long contigs in votes
        anchor = has_marker[members]
        row = {"pair": r["pair"], "candidate": r["candidate"],
               "contigs": len(members), "anchors": int(anchor.sum()),
               "whole": part_quality(site, members, np.ones(len(members), bool), j)}  # fmt: skip
        for space, x in spaces.items():
            f = x[members].astype(np.float64)
            res = {}
            res["knn"] = part_quality(site, members, vote(f, y, w, f, K, exclude_self=True), j)
            pred = y.copy()
            if anchor.any() and (~anchor).any():
                pred[~anchor] = vote(f[anchor], y[anchor], w[anchor], f[~anchor], K)
            res["anchors"] = part_quality(site, members, pred, j)
            if 0 < y.sum() < len(y):
                lr = LogisticRegression(C=10.0, max_iter=2000)
                lr.fit(f, y, sample_weight=site.lengths[members] / site.lengths[members].mean())
                res["linear"] = part_quality(site, members, lr.predict(f).astype(bool), j)
            row[space] = res
        rows.append(row)
        print(r["pair"], r["candidate"], len(members),
              {s: {o: (v["completeness"], v["contamination"]) for o, v in row[s].items()}
               for s in spaces}, flush=True)  # fmt: skip
    summary = {s: {o: sum(row[s].get(o, {}).get("nc", False) for row in rows)
                   for o in ("knn", "anchors", "linear")} for s in spaces}  # fmt: skip
    out = {"site": a.site, "baseline": a.baseline, "run": site.run.record["run_id"],
           "pairs": len(rows), "nc": summary, "rows": rows,
           "seconds": round(time.perf_counter() - t0)}  # fmt: skip
    print("NC parts", summary, flush=True)
    path = C.HERE / f"separability-{a.baseline}-{a.site}.json"
    path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
