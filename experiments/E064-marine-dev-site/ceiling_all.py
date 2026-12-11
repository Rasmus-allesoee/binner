"""E064: perfect recruitment of unbinned contigs of any length into a run's bins (truth).

E062's `ceiling.py` stops at 500 bp, v0's recruitment floor. Here every unbinned contig
of a genome copy (one genome in one sample) whose length is at least the floor joins
that copy's largest bin among the bins whose majority copy it is (E059's oracle rule),
for floors of 1,000, 500 and 0 bp. A copy without such a bin gains nothing. The
difference between the 500 bp and 0 bp ceilings is what binning contigs under 500 bp
could add to the run's bins (E064's `sub-500 bp contigs` loss class). Scored by the
harness's evaluator (E054's `headroom.score`). The run's own bins, rescored, must give
its logged NC.

Usage: pixi run python experiments/E064-marine-dev-site/ceiling_all.py SITE LABEL
Output: ceiling-all-<site>-<label>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import importlib.util
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location(
    "e061_common", ROOT / "experiments" / "E061-selection-surgery" / "common.py"
)
C = importlib.util.module_from_spec(_spec)
sys.modules["e061_common"] = C
_spec.loader.exec_module(C)

from binbench.datasets import load_registry, runs_dir  # noqa: E402
from binbench.truth import UNKNOWN_GENOME, load_truth  # noqa: E402
from binner.io import read_bins  # noqa: E402

FLOORS = (1000, 500, 0)


def main(site: str, label: str) -> None:
    t0 = time.perf_counter()
    ds = load_registry()[site]
    record = C.d51.latest(site, label)
    if record is None:
        raise SystemExit(f"{site}: no logged run labelled {label}")
    bins = read_bins(runs_dir() / record["run_id"] / "binner" / "bins.tsv")
    truth = load_truth(ds.path("truth"))
    split, _ = truth.by_sample(C.d51.SEPARATOR)
    base, base_pairs = C.hr.score(bins, truth, ds.protocol)
    if base["nc"] != record["metrics"]["nc"]:
        raise SystemExit(f"rescored NC {base['nc']} != logged {record['metrics']['nc']}")
    majority: dict[str, Counter] = defaultdict(Counter)
    for contig, b in bins.items():
        key = split.contig_genome.get(contig, UNKNOWN_GENOME)
        if key != UNKNOWN_GENOME:
            majority[b][key] += split.contig_length[contig]
    best: dict[str, tuple[str, int]] = {}
    for b, counts in majority.items():
        key, bp = counts.most_common(1)[0]
        if key not in best or bp > best[key][1]:
            best[key] = (b, bp)
    out = {"site": site, "label": label, "run": record["run_id"], "base": base,
           "copies_with_bin": len(best)}  # fmt: skip
    print(f"{site} {label} ({record['run_id']}): NC {base['nc']}, {len(best)} copies have a bin")
    for floor in FLOORS:
        binning = dict(bins)
        added = bp = 0
        for contig, key in split.contig_genome.items():
            n = split.contig_length[contig]
            if contig in bins or key == UNKNOWN_GENOME or key not in best or n < floor:
                continue
            binning[contig] = best[key][0]
            added, bp = added + 1, bp + n
        numbers, pairs = C.hr.score(binning, truth, ds.protocol)
        gained = sorted({g for _, g in pairs} - {g for _, g in base_pairs})
        out[f">= {floor} bp"] = numbers | {"recruited_contigs": added, "recruited_bp": bp,
                                           "genomes_gained": len(gained)}  # fmt: skip
        print(f"  unbinned >= {floor:5d} bp: NC {numbers['nc']} (+{numbers['nc'] - base['nc']}), "
              f"purity {numbers['purity']}, {added} contigs, {bp / 1e6:.1f} Mb")  # fmt: skip
    (HERE / f"ceiling-all-{site}-{label}.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"  in {time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
