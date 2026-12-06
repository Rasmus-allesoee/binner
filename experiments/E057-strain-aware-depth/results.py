"""E057: what each depth variant's logged v0 run gains and loses against D032, by loss class.

Truth is used here only, to score bins and class pairs, on dev sites.

For one multi-split dev site: D032's logged run (label E053) and E057's logged runs
(E057-em, E057-em-beside, E057-oracle; the latest of each). Each run's bins are scored
with E054's `headroom.score` (the harness's evaluator); the genome-sample pairs a run
gains or loses against D032 are classed by D032's loss classes (E054's
`headroom.loss_classes`, as E056's `explore.py`: twin, contaminated, short-contig, ...).

Usage: pixi run python experiments/E057-strain-aware-depth/results.py SITE [--labels L ...]
           [--out NAME]
Output: results-<site>.json (or NAME-<site>.json) next to this script, and a summary on
stdout.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from binbench.datasets import load_registry
from binbench.runlog import read_runs
from binbench.truth import load_truth
from binner.io import read_bins

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LABELS = ("E057-em", "E057-em-beside", "E057-oracle")

_spec = importlib.util.spec_from_file_location(
    "e054_headroom", ROOT / "experiments" / "E054-taxonomy-headroom" / "headroom.py"
)
hr = importlib.util.module_from_spec(_spec)
sys.modules["e054_headroom"] = hr
_spec.loader.exec_module(hr)
d51 = hr.d51


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("--labels", nargs="+", default=list(LABELS))
    parser.add_argument("--out", default="results")
    args = parser.parse_args()
    ds = load_registry()[args.site]
    run = d51.Run(d51.latest(args.site, "E053"))
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    base_bins = read_bins(run.dir / "bins.tsv")
    base, base_pairs = hr.score(base_bins, truth, ds.protocol)
    taxa = defaultdict(dict)
    with open(hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == args.site:
                taxa[rec["genome_id"]] = {"species": rec["species_taxid"],
                                          "genus": rec["genus_taxid"]}  # fmt: skip
    classes, _, n_reach = hr.loss_classes(ds, run, run.pool(), base_pairs, truth, split_truth,
                                          origin, taxa)  # fmt: skip
    out = {"site": args.site, "base_run": run.record["run_id"], "base": base,
           "missed_pairs": dict(Counter(classes.values())), "reachable_pairs": n_reach}  # fmt: skip
    print(args.site, "D032", base, flush=True)
    for label in args.labels:
        runs = [r for r in read_runs() if r["dataset"] == args.site and r.get("label") == label]
        if not runs:
            print(f"{label}: no logged run")
            continue
        record = runs[-1]
        bins = read_bins(ROOT / "runs" / record["run_id"] / "binner" / "bins.tsv")
        numbers, pairs = hr.score(bins, truth, ds.protocol)
        if numbers["nc"] != record["metrics"]["nc"]:
            raise SystemExit(
                f"{label}: rescored NC {numbers['nc']} != logged {record['metrics']['nc']}"
            )
        numbers |= {
            "run": record["run_id"],
            "gained_pairs": dict(Counter(classes.get(p, "selected?") for p in pairs - base_pairs)),
            "lost_pairs": len(base_pairs - pairs),
            "binner_seconds": round(sum(record["binner_stats"]["seconds"].values())),
        }
        out[label] = numbers
        print(label, numbers, flush=True)
    (HERE / f"{args.out}-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
