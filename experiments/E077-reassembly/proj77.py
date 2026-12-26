"""E077 speed round 2: project a probe config's stage time onto the cohort, as the note's rule says.

Usage:
  proj77.py PROBE_JSON COHORT_REASSEMBLE_JSON [--workers 16] [--rest-min 123] [--margin 1.1]

Written before the probe ran. For each config in the probe (A, the product, first): fit the
per-target SPAdes seconds linearly in the target's pairs (least squares on the probe's targets),
predict every cohort target the round-1 skip rule keeps (our markers' "before" < 96% complete or
> 2% contaminated), schedule them largest-first on the stage's workers (each job to the least
loaded worker), and add the cohort's measured mapping and marker seconds. A config's projection
passes if it is at most margin x the rest of the run. A's projection is printed as a calibration
(the cohort's own run used one pool per sample, so it took longer than one pool would).
"""

from __future__ import annotations

import argparse
import heapq
import json
from pathlib import Path

SKIP_COMPLETENESS, SKIP_CONTAMINATION = 96.0, 2.0  # round 1's rule, as in sim77.py


def fit(points: list[tuple[float, float]]) -> tuple[float, float]:
    """Least-squares intercept and slope of seconds on pairs."""
    n = len(points)
    mx = sum(p for p, _ in points) / n
    my = sum(s for _, s in points) / n
    sxx = sum((p - mx) ** 2 for p, _ in points)
    sxy = sum((p - mx) * (s - my) for p, s in points)
    slope = sxy / sxx if sxx else 0.0
    return my - slope * mx, slope


def makespan(jobs: list[float], workers: int) -> float:
    """Largest-first list scheduling: each job goes to the least loaded worker."""
    loads = [0.0] * workers
    heapq.heapify(loads)
    for s in sorted(jobs, reverse=True):
        heapq.heappush(loads, heapq.heappop(loads) + s)
    return max(loads)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("probe")
    ap.add_argument("cohort")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--rest-min", type=float, default=123.0)
    ap.add_argument("--margin", type=float, default=1.1)
    a = ap.parse_args()
    probe = json.loads(Path(a.probe).read_text())
    cohort = json.loads(Path(a.cohort).read_text())
    configs = list(probe["totals"])
    kept = {
        k: v["pairs"]
        for k, v in cohort["bins"].items()
        if not (v["before"][0] >= SKIP_COMPLETENESS and v["before"][1] <= SKIP_CONTAMINATION)
    }
    fixed = cohort["seconds"]["map"] + cohort["seconds"]["markers"]
    limit = a.margin * a.rest_min
    share = sum(kept.values()) / sum(v["pairs"] for v in cohort["bins"].values())
    print(f"cohort targets {len(cohort['bins'])}, kept by the skip rule {len(kept)} "
          f"({share:.0%} of pairs); "
          f"mapping + markers {fixed / 60:.1f} min; limit {limit:.1f} min")  # fmt: skip
    for name in configs:
        pts = [
            (t["pairs"], t[name]["seconds"])
            for t in probe["targets"].values()
            if name in t and t[name].get("seconds") is not None
        ]
        icpt, slope = fit(pts)
        pred = [max(1.0, icpt + slope * p) for p in kept.values()]
        full = [max(1.0, icpt + slope * v["pairs"]) for v in cohort["bins"].values()]
        stage = (makespan(pred, a.workers) + fixed) / 60
        stage_all = (makespan(full, a.workers) + fixed) / 60
        verdict = "passes" if stage <= limit else "misses"
        print(f"{name}: fit {icpt:.0f} s + {slope * 1e6:.0f} s per M pairs on {len(pts)} targets; "
              f"summed {sum(s for _, s in pts) / 3600:.1f} CPU-h; cohort stage with skip "
              f"{stage:.0f} min ({verdict}), without skip {stage_all:.0f} min")  # fmt: skip


if __name__ == "__main__":
    main()
