"""E070, Q2: what the genus split does to each bin on a real cohort, scored by CheckM2.

Usage: python diag70.py BASE_BINS BASE_METRICS SPLIT_BINS SPLIT_METRICS TAXA CLASSIFICATIONS OUT

BASE_* is the default's run (bins.tsv and its CheckM2 metrics.json), SPLIT_* the split's
(tsplit70.py's bins, scored); TAXA the taxa file the split used (genus labels), and
CLASSIFICATIONS Metabuli's (scores and query lengths). Bins are per sample (separator "C"),
as CheckM2 scored them.

For every base bin the split changes: its CheckM2 before, its parts after (the part that keeps
the bin, the new bins of other genera, the bp that left), and its labels' novelty:
- share of the bin's bp labelled at genus and at species;
- the majority genus's share of the labelled bp, and the largest foreign genus's share;
- its kind: *mixture* if a foreign genus holds at least 5% of the labelled bp; *scatter* if
  the foreign genera together hold at least 5% but none alone does (E069's novel genomes);
  *trace* if they hold less than 5% together;
- Metabuli's score, bp-weighted, over classified bp (lower: farther from the reference).
Outcomes: NC kept, NC lost (no part NC), NC won (a part NC where the bin was not), the same for
MQ, and Q (over MQ parts, completeness - 5 x contamination) before and after. The rule's
question: are most lost NC bins scatter or trace (a coherence guard would have left them), or
mixtures (the split removed a coherent foreign group that CheckM2 counts as the genome's)? Also the cohort's novelty: label coverage and scores
over all scored base bins, against CAMI II's (E069: genus labels on 98% of bp, median species
score 0.90).
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import Counter, defaultdict

import numpy as np

from binbench.metrics import split_by_sample
from binner.io import read_bins

SEP = "C"
SHARE = 0.05  # of labelled bp: one foreign genus this large makes a mixture; all of them, scatter


def load_rows(path: str) -> dict[str, dict]:
    return {r["bin"]: r for r in json.load(open(path))["rows"]}


def q(row: dict | None) -> float:
    if not row or not row["mq"]:
        return 0.0
    return (row["completeness"] - 5 * row["contamination"]) / 100


def main(base_bins, base_metrics, split_bins, split_metrics, taxa, classifications, out) -> None:
    base = split_by_sample(read_bins(base_bins), SEP)
    after = split_by_sample(read_bins(split_bins), SEP)
    rows_b, rows_a = load_rows(base_metrics), load_rows(split_metrics)
    genus, species = {}, {}
    with gzip.open(taxa, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        gi, si = header.index("genus"), header.index("species")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[gi]:
                genus[f[0]] = f[gi]
            if si < len(f) and f[si]:
                species[f[0]] = f[si]
    score, length = {}, {}
    with gzip.open(classifications, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            length[f[1]] = int(f[3])
            if f[0] == "1":
                score[f[1]] = float(f[4])
    members: dict[str, list[str]] = defaultdict(list)
    for contig, label in base.items():
        members[label].append(contig)

    def kind(shares: list[float]) -> str:
        if not shares:
            return "unlabelled"
        if len(shares) > 1 and shares[1] >= SHARE:
            return "mixture"
        return "scatter" if 1 - shares[0] >= SHARE else "trace"

    def novelty(contigs: list[str]) -> dict:
        bp = [float(length.get(c, 0)) for c in contigs]  # plain floats: the report is JSON
        total = sum(bp) or 1.0
        g = defaultdict(float)
        for c, b in zip(contigs, bp, strict=True):
            if c in genus:
                g[genus[c]] += b
        labelled = sum(g.values())
        shares = sorted((v / labelled for v in g.values()), reverse=True) if labelled else []
        cls = [(score[c], b) for c, b in zip(contigs, bp, strict=True) if c in score]
        return {
            "bp_genus": round(labelled / total, 4),
            "bp_species": round(sum(b for c, b in zip(contigs, bp, strict=True) if c in species)
                                / total, 4),  # fmt: skip
            "genera": len(g),
            "majority": round(shares[0], 4) if shares else None,
            "largest_foreign": round(shares[1], 4) if len(shares) > 1 else 0.0,
            "kind": kind(shares),
            "score": round(sum(s * b for s, b in cls) / sum(b for _, b in cls), 4) if cls else None,
        }

    changed, counts = [], defaultdict(int)
    for label, contigs in members.items():
        moved = [c for c in contigs if after.get(c) != label]
        if not moved:
            continue
        before = rows_b.get(label)
        parts = sorted({after[c] for c in contigs if c in after})
        part_rows = [rows_a.get(p) for p in parts]
        nc_before = bool(before and before["nc"])
        nc_after = any(r and r["nc"] for r in part_rows)
        mq_before = bool(before and before["mq"])
        mq_after = any(r and r["mq"] for r in part_rows)
        outcome = ("nc_kept" if nc_after else "nc_lost") if nc_before else (
            "nc_won" if nc_after else "other")  # fmt: skip
        counts[outcome] += 1
        counts["mq_lost"] += mq_before and not mq_after
        counts["mq_won"] += mq_after and not mq_before
        changed.append(
            {
                "bin": label,
                "outcome": outcome,
                "before": before and {k: before[k] for k in ("bp", "completeness", "contamination")},
                "after": [r and {k: r[k] for k in ("bin", "bp", "completeness", "contamination")}
                          for r in part_rows],  # fmt: skip
                "bp_left": int(sum(length.get(c, 0) for c in contigs if c not in after)),
                "q_before": round(q(before), 4),
                "q_after": round(sum(q(r) for r in part_rows), 4),
                **novelty(contigs),
            }
        )
    lost = [c for c in changed if c["outcome"] == "nc_lost"]
    scored = [label for label in members if label in rows_b]
    nov = [novelty(members[label]) | {"nc": rows_b[label]["nc"]} for label in scored]

    def med(key, sel):
        vals = [n[key] for n in sel if n[key] is not None]
        return round(float(np.median(vals)), 4) if vals else None

    report = {
        "changed": len(changed),
        "counts": dict(counts),
        "nc_lost": len(lost),
        "nc_lost_by_kind": dict(Counter(c["kind"] for c in lost)),
        "changed_by_kind": dict(Counter(c["kind"] for c in changed)),
        "q_change": round(sum(c["q_after"] - c["q_before"] for c in changed), 4),
        "novelty_scored_bins": {
            sel_name: {k: med(k, sel) for k in ("bp_genus", "bp_species", "majority", "score")}
            | {"bins": len(sel), "kinds": dict(Counter(n["kind"] for n in sel))}
            for sel_name, sel in (("all", nov), ("nc", [n for n in nov if n["nc"]]))
        },
        "bins": changed,
    }
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps({k: v for k, v in report.items() if k != "bins"}, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:8])
