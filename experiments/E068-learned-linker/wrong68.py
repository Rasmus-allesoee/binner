"""E068 diagnosis: which genomes the wrong candidate links join, and how well the oracle
classifier tells them apart from right links, by relation (CAMI's taxonomy).

For the labelled cross-sample candidates within the default's tolerance: the share of
other-genome pairs that are the same species, same genus or further apart, and the
out-of-fold AUC of the oracle classifier and of divergence for right links against each kind
of wrong link, by overlap length. Also: the share of wrong links that touch a hub (a contig
end with at least 5 other candidates reaching over it).

Usage: python wrong68.py LABELS_DIR CONTIGS CANDS FEATURES PROBS OUT_JSON
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))

import diagnose as D  # noqa: E402
from arms68 import EPS8  # noqa: E402
from self68 import names_of  # noqa: E402

from binbench.datasets import data_root  # noqa: E402


def main(labels: str, contigs: str, cands: str, features: str, probs: str, out: str) -> None:
    names = names_of(contigs)
    _, gnames, _ = D.read_labels(Path(labels), names)
    tax = {}
    with open(data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t"), strict=True))
            if r["site"] == "cami2-oral":
                tax[r["genome_id"]] = (r["species_taxid"], r["genus_taxid"])
    sp = np.array([tax.get(g, ("?", "?"))[0] for g in gnames])
    ge = np.array([tax.get(g, ("?", "?"))[1] for g in gnames])
    c = np.load(cands)
    rows, cross, genome = c["rows"], c["cross"], c["genome"]
    f = np.load(features)
    X, fn, y = f["X"], [str(x) for x in f["names"]], f["y"]
    p = np.load(probs)["p_gbm"]
    cp = c["pairs"][cross]
    within = rows[cross, 5] <= (EPS8 * rows[cross, 4]).astype(np.int64)
    ga, gb = genome[cp[:, 0]], genome[cp[:, 1]]
    lab = (y >= 0) & within
    rel = np.full(len(y), "", dtype=object)
    o = lab & (y == 0)
    rel[o] = np.where(sp[ga[o]] == sp[gb[o]], "same species",
                      np.where(ge[ga[o]] == ge[gb[o]], "same genus", "other genus"))  # fmt: skip
    n = np.exp(X[:, fn.index("log_n")])
    div = X[:, fn.index("divergence")]
    hub = np.maximum(X[:, fn.index("over_a")], X[:, fn.index("over_b")]) >= 6
    report: dict = {"wrong_within_default": int(o.sum()), "right_within_default": int((lab & (y == 1)).sum())}
    pos = lab & (y == 1)
    for kind in ("same species", "same genus", "other genus"):
        m = rel == kind
        row = {"pairs": int(m.sum()), "share": round(float(m.sum() / o.sum()), 4),
               "hub_share": round(float(hub[m].mean()), 4)}  # fmt: skip
        for lo, hi in ((31, 300), (300, 1000), (1000, 10**9)):
            mm, pp = m & (n >= lo) & (n < hi), pos & (n >= lo) & (n < hi)
            yy = np.concatenate([np.ones(pp.sum()), np.zeros(mm.sum())])
            row[f"auc_gbm_{lo}"] = round(float(roc_auc_score(yy, np.concatenate([p[pp], p[mm]]))), 4)
            row[f"auc_div_{lo}"] = round(float(roc_auc_score(yy, -np.concatenate([div[pp], div[mm]]))), 4)
        report[kind] = row
    report["right_hub_share"] = round(float(hub[pos].mean()), 4)
    Path(out).write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    main(*sys.argv[1:])
