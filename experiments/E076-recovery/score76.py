"""E076: score cohort bins with `checkm2-counts` (E074) on the Mac.

Bins are split by sample (pieces) as CheckM2 scores them; only contigs of at least 1 kb carry
gene annotation (scratch/e074/annot/cohort.npz), so smaller recruits are left out, as in E074.
Pieces of at least 200 kb count. Reported: NC, MQ, Q overall and per sample.

Usage: python score76.py BINS.tsv [NAME]   (appends to scratch/e076/score76.jsonl)
"""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from cm2 import Annotation, CheckM2, membership  # noqa: E402
from reach74 import MIN_BIN_BP, MODELS  # noqa: E402


def score(path: str, name: str) -> dict:
    ann = Annotation.load(L.SCRATCH / "annot" / "cohort.npz")
    index = {c: i for i, c in enumerate(ann.ids.tolist())}
    pieces = defaultdict(list)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            i = index.get(row["contig_id"])
            if i is not None:
                pieces[(row["bin_id"], L.sample_of(row["contig_id"]))].append(i)
    keys = [k for k, v in pieces.items() if ann.lengths[v].sum() >= MIN_BIN_BP]
    model = CheckM2(MODELS, threads=4)
    comp, cont, _ = model.score(membership([np.array(pieces[k]) for k in keys], len(ann.ids)), ann)
    nc = (comp > 90) & (cont < 5)
    mq = (comp > 50) & (cont < 10)
    q = np.where(mq, comp - 5 * cont, 0) / 100
    out = {"name": name, "bins": path, "nc": int(nc.sum()), "mq": int(mq.sum()), "q": round(float(q.sum()), 2)}
    for s in sorted({k[1] for k in keys}):
        m = np.array([k[1] == s for k in keys])
        out[s] = [int(nc[m].sum()), int(mq[m].sum()), round(float(q[m].sum()), 2)]
    return out


if __name__ == "__main__":
    r = score(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else sys.argv[1])
    print(json.dumps(r), flush=True)
    with open(L.ROOT / "scratch" / "e076" / "score76.jsonl", "a") as fh:
        fh.write(json.dumps(r) + "\n")
