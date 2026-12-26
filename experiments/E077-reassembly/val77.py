"""E077: the validation's paired comparison (a reassembly run against its own bins before).

Usage: python val77.py RUN_JSONL PRE_JSONL [HELD_OUT_SAMPLES]
RUN_JSONL and PRE_JSONL are run-log lines (`binbench run` with reassembly, and `binbench eval`
of the same run's bins-assembled.tsv). Prints NC, MQ, Q (CheckM2) or NC, MQ, purity (truth)
for both, their difference, per-sample NC and, with a comma-separated list, the held-out
samples' totals; and the stage's statistics from the run's binner_stats.
"""

from __future__ import annotations

import json
import sys


def main(run_path: str, pre_path: str, held_out: str = "") -> None:
    run, pre = (json.loads(open(p).read().splitlines()[-1]) for p in (run_path, pre_path))
    m, p = run["metrics"], pre["metrics"]
    print(f"run {run['run_id']} ({run['label']}) against {pre['run_id']} ({pre['label']})")
    for key in ("nc", "mq", "quality_sum", "bp_weighted_purity", "assigned_fraction"):
        a, b = m.get(key), p.get(key)
        if a is None or b is None:
            continue
        print(f"  {key:20s} {b:>10} -> {a:>10}  ({a - b:+.4g})")
    per_a, per_b = m.get("nc_per_sample") or {}, p.get("nc_per_sample") or {}
    if per_a:
        print("  NC per sample:", {s: f"{per_b.get(s, 0)}->{per_a.get(s, 0)}" for s in sorted(per_a)})
        if held_out:
            hs = held_out.split(",")
            a, b = sum(per_a.get(s, 0) for s in hs), sum(per_b.get(s, 0) for s in hs)
            print(f"  held out {hs}: {b} -> {a} ({a - b:+d})")
    stats = run.get("binner_stats", {})
    r = stats.get("reassemble", {})
    seconds = stats.get("seconds", {})
    rest = sum(v for k, v in seconds.items() if k != "reassemble")
    print("  stage:", {k: r.get(k) for k in ("units", "eligible", "targets", "replaced")},
          "seconds", r.get("seconds"))  # fmt: skip
    print(f"  time: stage {seconds.get('reassemble', 0) / 60:.0f} min, rest {rest / 60:.0f} min")


if __name__ == "__main__":
    main(*sys.argv[1:])
