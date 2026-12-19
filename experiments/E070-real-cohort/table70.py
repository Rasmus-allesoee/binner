"""E070: the results table from the run log (CheckM2-scored runs on prjna820119-megahit).

Usage: python table70.py RUNS_JSONL [LABEL ...]

Per run: NC and MQ bins, Q (over MQ bins), bins scored, bp in scored bins and its share of the
assembly, the completeness-contamination grid's near misses (completeness > 90 at
contamination 5-10: *contaminated*; completeness 70-90 at contamination < 5: *incomplete*),
NC per sample, and the run time the record holds (the binner's stages, or the tool's wall time).
"""

from __future__ import annotations

import json
import sys

DATASET = "prjna820119-megahit"


def seconds(r: dict) -> float | None:
    stats = r.get("binner_stats") or {}
    if stats.get("seconds"):
        return round(sum(stats["seconds"].values()), 1)
    tool = r.get("tool") or {}
    return tool.get("wall_seconds")


def main(path: str, *labels: str) -> None:
    rows = [json.loads(x) for x in open(path)]
    rows = [r for r in rows if r.get("dataset") == DATASET and (not labels or r["label"] in labels)]
    last = {}
    for r in rows:
        last[r["label"]] = r
    print("| arm | run | NC | MQ | Q | bins | Mbp scored | share | near miss: contaminated | "
          "near miss: incomplete | seconds |")  # fmt: skip
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for label, r in last.items():
        m = r["metrics"]
        g = m["grid"]
        print(f"| {label} | {r['run_id']} | {m['nc']} | {m['mq']} | {m['quality_sum']:.1f} | "
              f"{m['bins_scored']} | {m['bp_scored'] / 1e6:.0f} | {m['assigned_fraction']:.1%} | "
              f"{g['>90']['5-10']} | {g['70-90']['<5']} | {seconds(r)} |")  # fmt: skip
    print()
    for label, r in last.items():
        print(label, "NC per sample:", r["metrics"]["nc_per_sample"])


if __name__ == "__main__":
    main(*sys.argv[1:])
