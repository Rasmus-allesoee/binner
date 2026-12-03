"""E050 loss classes: E049's lost genomes, one class each, fixed before any E050 run.

Truth is used here, on dev targets only. Nothing in this file feeds `src/binner`.

Sources: E049's `ceiling.json` (pool losses, headline universe "all") and
`selection_loss.json` (ceiling genomes that selection missed), plus the truth
for contig lengths. Classes:
- `long-contig`: never together (no candidate holds 90% of it) and the median
  of its eligible contigs (>= `min_contig_length`) is at least 100 kb;
- `short-contig`: never together, median eligible contig under 10 kb;
- `mid-contig`: never together, median in between (E049 reported none);
- `twin`: together but contaminated, and the genome it is most mixed with is a
  composition twin (TNF centres closer than a quarter of its spread);
- `contaminated`: together but contaminated, not a twin;
- `tie-break`: in the pool's ceiling but lost in selection, where the selected
  bin's source candidate did not outscore the genome's best NC candidate (so
  it won on DAS Tool's N50 tie-break, or on order);
- `marker-estimate`: lost in selection to a source candidate whose marker score
  was higher than every NC candidate of the genome.

Output: classes.json next to this script and a count table on stdout. Expected
counts (E049 note): long 16, short 31, twin 27, contaminated 13, tie-break 6,
marker-estimate 3.

Usage: pixi run python experiments/E050-pool-growth/classes.py
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.truth import load_truth

HERE = Path(__file__).resolve().parent
E049 = HERE.parent / "E049-v0-pipeline"
TARGETS = ("cami2-oral-mam-s6", "cami2-gastrointestinal-mam-s0", "cami2-skin-mam-s1")
MIN_CONTIG = 1000  # configs/v0.yaml
LONG_MEDIAN, SHORT_MEDIAN = 100_000, 10_000
EXPECTED = {
    "long-contig": 16,
    "short-contig": 31,
    "twin": 27,
    "contaminated": 13,
    "tie-break": 6,
    "marker-estimate": 3,
}


def main() -> None:
    ceiling = json.loads((E049 / "ceiling.json").read_text())
    selection = json.loads((E049 / "selection_loss.json").read_text())
    registry = load_registry()
    out: dict[str, dict] = {}
    for ds_id in TARGETS:
        ds = registry[ds_id]
        truth = load_truth(ds.path("truth"))
        lengths: dict[str, list[int]] = {}
        for contig, g in truth.contig_genome.items():
            if truth.contig_length[contig] >= MIN_CONTIG:
                lengths.setdefault(g, []).append(truth.contig_length[contig])
        pool = ceiling[ds_id]["all"]["pool_lost_genomes"]
        genomes: dict[str, dict] = {}
        for g, info in pool.items():
            median = float(np.median(lengths[g]))
            if info["cover"] > 0.9:
                cls = "twin" if info.get("composition_twin") else "contaminated"
            elif median >= LONG_MEDIAN:
                cls = "long-contig"
            elif median < SHORT_MEDIAN:
                cls = "short-contig"
            else:
                cls = "mid-contig"
            genomes[g] = {
                "class": cls,
                "median_contig": median,
                "contigs": len(lengths[g]),
                "e049_cover": info["cover"],
                "e049_pure": info["pure"],
            }
        for g, info in selection[ds_id]["lost"].items():
            cls = "marker-estimate" if info.get("source_outscores_best_nc") else "tie-break"
            genomes[g] = {"class": cls, "e049_source": info.get("source")}
        out[ds_id] = genomes
    (HERE / "classes.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    totals = Counter(i["class"] for g in out.values() for i in g.values())
    print("| Class | " + " | ".join(TARGETS) + " | Sum | E049 note |")
    print("| --- |" + " ---: |" * (len(TARGETS) + 2))
    for cls in [*EXPECTED, "mid-contig"]:
        row = [sum(i["class"] == cls for i in out[t].values()) for t in TARGETS]
        print(
            f"| {cls} | " + " | ".join(map(str, row)) + f" | {sum(row)} | {EXPECTED.get(cls, 0)} |"
        )
    mismatch = {c: (totals.get(c, 0), n) for c, n in EXPECTED.items() if totals.get(c, 0) != n}
    if mismatch or totals.get("mid-contig"):
        raise SystemExit(f"class counts differ from E049's note: {mismatch}")


if __name__ == "__main__":
    main()
