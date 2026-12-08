"""E060 close-out: which of v0's missed genomes do the baseline binners recover, by loss class?

Truth is used here only, on dev sites. Nothing in this folder feeds `src/binner`.

For each multi-split dev site: v0's missed reachable genomes under the working depth
(E058's beside run), each with its most recoverable E054 loss class (E059's cached
`scratch/E059/<site>/classes.json`, made by `common._classes`). Each logged baseline
run (SemiBin2 with and without its marker reclustering, VAMB, MetaBAT2) is rescored with
E054's `headroom.score` (the harness's evaluator; it must reproduce the logged NC), and
its NC genomes are crossed with v0's missed genomes. This points E061 at the class where
another binner's mechanism already works.

Usage: pixi run python experiments/E060-alignment-score-depth/next_targets.py
Output: next-targets.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

from binbench.datasets import load_registry
from binbench.runlog import read_runs
from binbench.truth import load_truth
from binner.io import read_bins

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location(
    "e054_headroom", ROOT / "experiments" / "E054-taxonomy-headroom" / "headroom.py"
)
hr = importlib.util.module_from_spec(_spec)
sys.modules["e054_headroom"] = hr
_spec.loader.exec_module(hr)

ORDER = ["in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
         "long-contig"]  # fmt: skip
BASELINES = {
    "cami2-gastrointestinal": {"semibin2": "20261130T120351Z-ddeff6",
                               "semibin2-prerecluster": "20261130T120355Z-1ec935",
                               "vamb": "20261130T041644Z-114207",
                               "metabat2": "20261130T042405Z-30b16d"},
    "cami2-oral": {"semibin2": "20261130T070744Z-2ea7ca",
                   "semibin2-prerecluster": "20261130T070757Z-39854c",
                   "vamb": "20261129T153917Z-faf99f",
                   "metabat2": "20261129T142728Z-3bab50"},
    "cami2-skin": {"semibin2": "20261130T120413Z-0656dd",
                   "semibin2-prerecluster": "20261130T120421Z-8e97ef",
                   "vamb": "20261130T054737Z-4361ea",
                   "metabat2": "20261130T061137Z-7b58bd"},
}  # fmt: skip


def main() -> None:
    records = {r["run_id"]: r for r in read_runs()}
    registry = load_registry()
    out: dict = {"sites": {}}
    totals: dict[str, Counter] = {}
    for site, runs in BASELINES.items():
        ds = registry[site]
        cache = json.loads((ROOT / "scratch" / "E059" / site / "classes.json").read_text())
        classes = {tuple(k.split("\t")): v for k, v in cache["classes"].items()}
        recovered = {g for (_, g), v in classes.items() if v == "NC"}
        missed: dict[str, str] = {}
        for (_, g), v in classes.items():
            if g in recovered or v not in ORDER:
                continue
            if g not in missed or ORDER.index(v) < ORDER.index(missed[g]):
                missed[g] = v
        truth = load_truth(ds.path("truth"))
        entry = {"v0_run": cache["run"], "v0_nc": len(recovered), "missed": len(missed),
                 "missed_by_class": dict(Counter(missed.values())), "baselines": {}}  # fmt: skip
        for name, run_id in runs.items():
            bins = read_bins(ROOT / records[run_id]["bins"])  # the bins `binbench eval` scored
            numbers, pairs = hr.score(bins, truth, ds.protocol)
            if numbers["nc"] != records[run_id]["metrics"]["nc"]:
                raise SystemExit(f"{site} {name}: rescored NC {numbers['nc']} != logged")
            genomes = {g for _, g in pairs}
            gained = Counter(missed[g] for g in genomes if g in missed)
            totals.setdefault(name, Counter()).update(gained)
            entry["baselines"][name] = {"run_id": run_id, "nc": numbers["nc"],
                                        "nc_missed_by_v0": sum(gained.values()),
                                        "by_class": dict(gained),
                                        "v0_nc_it_misses": len(recovered - genomes)}  # fmt: skip
            print(site, name, entry["baselines"][name], flush=True)
        out["sites"][site] = entry
    out["totals"] = {k: dict(v) | {"all": sum(v.values())} for k, v in totals.items()}
    print(json.dumps(out["totals"], indent=1))
    (HERE / "next-targets.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
