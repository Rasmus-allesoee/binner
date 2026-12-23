"""E074, diagnosis before the design: where the default's near misses on the real cohort come
from, without truth.

Usage:
  python near74.py RUN_DIR OUT_JSON

RUN_DIR holds a default run's `metrics.json` (CheckM2 per bin, by binbench) and the binner's
`bins.tsv`, `selection.tsv`, `recruits.tsv` and `candidates.npz` (the run's own outputs, copied
from the bucket). For each CheckM2 class (completeness > 90 / 70-90 against contamination < 5,
5-10, >= 10) it reports:
- how many bins, and how many came from the pooled pass;
- the selection's own marker estimate for the bins it picked (SemiBin2's 107 families, DAS
  Tool's quality): median completeness and contamination, and how many it saw as < 5%
  contaminated;
- the share of each bin's bp that recruitment added after selection.

A bin id is global; CheckM2 scores each bin's contigs per sample (`bin|sample`). The selection
picks per sample, so its row joins the CheckM2 row of the same bin id.
"""

from __future__ import annotations

import csv
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


def quality_class(completeness: float, contamination: float) -> str:
    """The completeness x contamination cell of the grid."""
    if completeness > 90:
        band = ">90"
    elif completeness > 70:
        band = "70-90"
    else:
        return "other"
    cont = "<5" if contamination < 5 else ("5-10" if contamination < 10 else ">=10")
    return f"{band}/{cont}"


def main(run_dir: Path, out_json: Path) -> None:
    metrics = json.loads((run_dir / "metrics.json").read_text())
    npz = np.load(run_dir / "candidates.npz")
    ids, lengths = npz["ids"], npz["lengths"]
    sample_of = npz["sample_names"][npz["samples"]]
    index = {c: i for i, c in enumerate(ids)}
    members: dict[tuple[str, str], list[int]] = defaultdict(list)
    with open(run_dir / "bins.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            i = index.get(row["contig_id"])
            if i is not None:
                members[(row["bin_id"], str(sample_of[i]))].append(i)
    with open(run_dir / "recruits.tsv") as fh:
        recruited = {row["contig_id"] for row in csv.DictReader(fh, delimiter="\t")}
    with open(run_dir / "selection.tsv") as fh:
        selection = {row["bin_id"]: row for row in csv.DictReader(fh, delimiter="\t")}

    classes: dict[str, list[dict]] = defaultdict(list)
    for row in metrics["rows"]:
        bin_id, sample = row["bin"].split("|")
        mem = members[(bin_id, sample)]
        bp = int(lengths[mem].sum())
        rec_bp = int(sum(lengths[i] for i in mem if ids[i] in recruited))
        sel = selection.get(bin_id)
        classes[quality_class(row["completeness"], row["contamination"])].append(
            {
                "pooled": bin_id.startswith("pooled"),
                "recruited_share": rec_bp / bp if bp else 0.0,
                "checkm2_contamination": row["contamination"],
                "marker_completeness": float(sel["completeness"]) if sel else None,
                "marker_contamination": float(sel["contamination"]) if sel else None,
            }
        )

    summary = {}
    for name, items in sorted(classes.items()):
        picked = [x for x in items if x["marker_contamination"] is not None]
        shares = [x["recruited_share"] for x in items]
        summary[name] = {
            "bins": len(items),
            "pooled": sum(x["pooled"] for x in items),
            "picked_by_selection": len(picked),
            "marker_completeness_median": (
                statistics.median(x["marker_completeness"] for x in picked) if picked else None
            ),
            "marker_contamination_median": (
                statistics.median(x["marker_contamination"] for x in picked) if picked else None
            ),
            "marker_sees_below_5": sum(x["marker_contamination"] < 5 for x in picked),
            "checkm2_contamination_median": statistics.median(
                x["checkm2_contamination"] for x in items
            ),
            "recruited_share_median": statistics.median(shares),
            "recruited_share_mean": sum(shares) / len(shares),
        }
    out = {"run_dir": str(run_dir), "classes": summary}
    out_json.write_text(json.dumps(out, indent=1) + "\n")
    for name, s in summary.items():
        print(name, json.dumps(s))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
