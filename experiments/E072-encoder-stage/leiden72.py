"""E072: which Leiden runs supply a v0 run's selected NC and MQ bins (CheckM2-scored).

Usage: python leiden72.py RUN_DIR [OUT_JSON]
RUN_DIR holds the run's `binner/candidates.npz`, `binner/selection.tsv` and `metrics.json`
(binbench's CheckM2 metrics, rows per bin with `nc` and `mq`). Prints the selected bins per
percentile, bandwidth and resolution of the run that made them, and for every NC bin from a
percentile below 100 the best bp Jaccard with a cluster of a percentile-100 run.
"""

from __future__ import annotations

import collections
import csv
import json
import sys
from pathlib import Path

import numpy as np


def main() -> None:
    run = Path(sys.argv[1])
    z = np.load(run / "binner" / "candidates.npz")
    runs, labels, lengths = z["runs"], z["labels"], z["lengths"].astype(float)
    rows = json.loads((run / "metrics.json").read_text())["rows"]
    nc = {r["bin"].split("|")[0] for r in rows if r["nc"]}
    mq = {r["bin"].split("|")[0] for r in rows if r["mq"]}
    with open(run / "binner" / "selection.tsv") as fh:
        sel = list(csv.DictReader(fh, delimiter="\t"))
    counts = {k: collections.Counter() for k in ("nc", "mq", "all")}
    for axis, j in (("percentile", 0), ("bandwidth", 1), ("resolution", 2)):
        for r in sel:
            s = r["source"]
            src = runs[int(s[1:].split(".")[0])][j] if s.startswith("L") else None
            key = f"{axis}={src:g}" if src is not None else f"{axis}:{s.split('.')[0]}"
            counts["all"][key] += 1
            counts["nc"][key] += r["bin_id"] in nc
            counts["mq"][key] += r["bin_id"] in mq
    p100 = [k for k in range(len(runs)) if runs[k][0] == 100]
    jaccard = []
    for r in sel:
        s = r["source"]
        if not s.startswith("L") or r["bin_id"] not in nc:
            continue
        k, lab = map(int, s[1:].split("."))
        if runs[k][0] == 100:
            continue
        mem = np.flatnonzero(labels[k] == lab)
        w, best = lengths[mem].sum(), 0.0
        for k2 in p100:
            for l2 in np.unique(labels[k2][mem]):
                m2 = np.flatnonzero(labels[k2] == l2)
                inter = lengths[np.intersect1d(mem, m2)].sum()
                best = max(best, inter / (w + lengths[m2].sum() - inter))
        jaccard.append(round(float(best), 4))
    out = {k: dict(sorted(v.items())) for k, v in counts.items()}
    out["nc_below_p100_best_p100_jaccard"] = sorted(jaccard)
    text = json.dumps(out, indent=1)
    print(text)
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(text + "\n")


if __name__ == "__main__":
    main()
