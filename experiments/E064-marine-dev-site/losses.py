"""E064: the loss class of every genome a logged run misses (truth; experiments only).

For one multi-split dev site, a logged run (by label, for example `E064-default` or
`E063-learned`) and its site's `sam` run (whose candidate pool both share; E061's
`common.load`):
1. The run's bins, rescored with the harness's evaluator, must give its logged NC.
2. Every reachable genome copy (one genome in one sample whose contigs >= 1 kb hold more
   than 90% of it and at least 200 kb; E051) that no bin recovers gets E051/E054's class
   (E061's `loss_classes`): in the pool but not selected, twin, contaminated (the best
   covering candidate mixes it with another copy; twin when their 4-mer centres are
   within 0.25 of the copy's spread), or by the median length of its contigs >= 1 kb:
   long-contig (>= 100 kb), short-contig (< 10 kb) or mid-contig.
3. Every genome copy that is not reachable gets one of: `reachable from 500 bp` (its
   contigs >= 500 bp hold more than 90% and at least 200 kb), `under 200 kb` (the whole
   copy is smaller than the bin floor, so no binner can make it NC) or `sub-500 bp
   contigs` (the rest: too much of it sits in contigs under 500 bp).
4. Per distinct genome that no bin recovers in any sample: the most recoverable class
   of its copies, in the order of `ORDER` (the headline view; E054's `genome_class`).

With `--genomes TSV` (marine: `marine-genomes.tsv`), the missed genomes are also broken
down by CAMI's novelty category, by how many genomes their species holds, and by mean
abundance.

Usage: pixi run python experiments/E064-marine-dev-site/losses.py SITE LABEL [--genomes TSV]
Output: losses-<site>-<label>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location(
    "e061_common", ROOT / "experiments" / "E061-selection-surgery" / "common.py"
)
C = importlib.util.module_from_spec(_spec)
sys.modules["e061_common"] = C
_spec.loader.exec_module(C)

from binbench.datasets import runs_dir  # noqa: E402
from binbench.truth import UNKNOWN_GENOME  # noqa: E402
from binner.io import read_bins  # noqa: E402

# The human sites' `sam` runs record configs/default.yaml, which D041 and D043 changed;
# their digest is D032's configuration, kept as configs/e053.yaml (as E063's `base63`).
_latest = C.d51.latest


def _latest_d032(ds_id: str, label: str):
    from binner.pipeline import Config

    rec = _latest(ds_id, label)
    if rec and Config.from_yaml(rec["config"]["path"]).digest() != rec["config"]["digest"]:
        for alt in ("configs/e053.yaml", "configs/e063.yaml"):
            if Config.from_yaml(alt).digest() == rec["config"]["digest"]:
                return rec | {"config": rec["config"] | {"path": alt}}
    return rec


C.d51.latest = _latest_d032

REACHABLE = ("in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
             "long-contig")  # fmt: skip
UNREACHABLE = ("reachable from 500 bp", "sub-500 bp contigs", "under 200 kb")
ORDER = REACHABLE + UNREACHABLE


def copy_reach(site) -> dict[tuple[str, str], str]:
    """Every genome copy's reach class: `reachable`, or one of UNREACHABLE."""
    st, origin = site.split_truth, site.origin
    floor = site.ds.protocol["min_bin_bp"]
    bp500, bp1k = defaultdict(int), defaultdict(int)
    for contig, key in st.contig_genome.items():
        if key == UNKNOWN_GENOME:
            continue
        n = st.contig_length[contig]
        if n >= 500:
            bp500[key] += n
        if n >= 1000:
            bp1k[key] += n
    out = {}
    for key, size in st.genome_size.items():
        if key not in origin:
            continue
        if bp1k[key] > C.d51.NC_COMPLETENESS * size and bp1k[key] >= floor:
            out[origin[key]] = "reachable"
        elif size < floor:
            out[origin[key]] = "under 200 kb"
        elif bp500[key] > C.d51.NC_COMPLETENESS * size and bp500[key] >= floor:
            out[origin[key]] = "reachable from 500 bp"
        else:
            out[origin[key]] = "sub-500 bp contigs"
    return out


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("label")
    p.add_argument("--genomes", type=Path, help="per-genome table (marine-genomes.tsv)")
    a = p.parse_args()
    t0 = time.perf_counter()
    site = C.load(a.site, "sam")
    record = C.d51.latest(a.site, a.label)
    if record is None:
        raise SystemExit(f"{a.site}: no logged run labelled {a.label}")
    bins = read_bins(runs_dir() / record["run_id"] / "binner" / "bins.tsv")
    numbers, selected = C.score(site, bins)
    if numbers["nc"] != record["metrics"]["nc"]:
        raise SystemExit(f"rescored NC {numbers['nc']} != logged {record['metrics']['nc']}")
    classes = C.loss_classes(site, bins, f"E064-{a.label}")  # missed reachable copies; NC
    missed = {k: v for k, v in classes.items() if v != "NC"}
    reach = copy_reach(site)
    reachable = {k for k, v in reach.items() if v == "reachable"}
    if set(missed) != reachable - set(selected):
        raise SystemExit("missed reachable copies differ from E051's")
    # An unreachable copy can still be NC (recruitment from 500 bp).
    copies = {k: "NC" if k in selected else missed.get(k, v) for k, v in reach.items()}

    nc_genomes = {g for (_, g), c in copies.items() if c == "NC"}
    genome_class: dict[str, str] = {}
    for (_, g), c in copies.items():
        if g in nc_genomes:
            continue
        if g not in genome_class or ORDER.index(c) < ORDER.index(genome_class[g]):
            genome_class[g] = c
    by_class = Counter(genome_class.values())
    pairs = Counter(c for c in copies.values())
    out = {
        "site": a.site, "label": a.label, "run": record["run_id"],
        "sam_run": site.run.record["run_id"], "numbers": numbers,
        "genomes": len({g for _, g in copies}), "nc_genomes": len(nc_genomes),
        "missed_genomes": len(genome_class),
        "missed_by_class": {c: by_class.get(c, 0) for c in ORDER},
        "copies_by_class": {c: pairs.get(c, 0) for c in ("NC", *ORDER)},
    }  # fmt: skip
    if a.genomes:
        with open(a.genomes) as fh:
            info = {r["genome_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        samples = [f"S{n}" for n in range(10)]

        def band(g: str) -> str:
            mean = np.mean([float(info[g][s]) for s in samples]) if g in info else -1.0
            return ("< 0.01%" if mean < 0.01 else "0.01-0.05%" if mean < 0.05
                    else "0.05-0.2%" if mean < 0.2 else ">= 0.2%")  # fmt: skip

        def strains(g: str) -> str:
            n = int(info[g]["species_genomes"]) if g in info else 1
            return "1 genome in its species" if n == 1 else "2-5" if n <= 5 else "> 5"

        views = {"novelty": lambda g: info[g]["novelty"] if g in info else "?",
                 "abundance": band, "species genomes": strains}  # fmt: skip
        everyone = {g for _, g in copies}
        out["breakdown"] = {}
        for name, fn in views.items():
            table: dict[str, Counter] = defaultdict(Counter)
            for g in everyone:
                table[fn(g)]["genomes"] += 1
                table[fn(g)]["NC"] += g in nc_genomes
            for g, c in genome_class.items():
                table[fn(g)][c] += 1
            out["breakdown"][name] = {k: dict(v) for k, v in sorted(table.items())}
    path = HERE / f"losses-{a.site}-{a.label}.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(f"{a.site} {a.label} ({record['run_id']}): NC {numbers['nc']}, "
          f"{out['missed_genomes']} genomes missed, in {time.perf_counter() - t0:.0f} s")  # fmt: skip
    for c in ORDER:
        print(f"  {c:24s} {out['missed_by_class'][c]:5d} genomes, {pairs.get(c, 0):5d} copies")
    for name, table in out.get("breakdown", {}).items():
        print(f"  by {name}:")
        for key, row in table.items():
            missed = {c: n for c, n in row.items() if c not in ("genomes", "NC") and n}
            print(f"    {key:24s} {row['genomes']:4d} genomes, NC {row.get('NC', 0):4d}; {missed}")


if __name__ == "__main__":
    main()
