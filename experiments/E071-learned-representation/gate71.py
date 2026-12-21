"""E071: the probe's gate, per arm, from its CheckM2 metrics and its cand70 output.

Usage: python gate71.py TARGETS_JSON OUT_JSON LABEL=RUN_JSONL=METRICS_JSON[=CAND_JSON] ...

TARGETS_JSON is gate71-targets.json (E070's 27 clustering losses in the probe's samples).
RUN_JSONL is the arm's run-log line, METRICS_JSON its CheckM2 metrics, CAND_JSON cand70.py's
output for it against E070's SemiBin2 NC bins of those samples. A loss is *recovered in bins*
when it is not a cand70 target (one NC bin of the arm holds more than half of it), and
*recovered in the pool* when it is recovered in bins or cand70 found an NC candidate for it.
"""

from __future__ import annotations

import json
import sys


def main() -> None:
    targets = json.load(open(sys.argv[1]))
    losses = set(targets["clustering_losses"])
    samples = targets["samples"]
    out = {"losses": len(losses), "arms": {}}
    for arg in sys.argv[3:]:
        label, run_jsonl, metrics, *cand = arg.split("=")
        run = json.loads(open(run_jsonl).readline())
        rows = json.load(open(metrics))["rows"]
        m = run["metrics"]
        arm = {
            "run_id": run["run_id"],
            "nc": m["nc"],
            "mq": m["mq"],
            "q": round(m["quality_sum"], 1),
            "bins_scored": m["bins_scored"],
            "nc_per_sample": {s: sum(r["nc"] for r in rows if r["sample"] == s) for s in samples},
        }
        stats = run.get("binner_stats") or {}
        if stats:
            arm["bp_binned"] = stats.get("bp_binned")
            arm["seconds"] = round(sum(stats.get("seconds", {}).values()), 1)
        if cand:
            c = json.load(open(cand[0]))
            missed = {t["target"]: t["found"] for t in c["targets"]}
            in_bins = [t for t in losses if t not in missed]
            in_pool = [t for t in losses if t not in missed or missed[t]]
            arm["losses_recovered_in_bins"] = len(in_bins)
            arm["losses_recovered_in_pool"] = len(in_pool)
            arm["ref_nc_targets"] = c["summary"]["targets"]
            arm["ref_nc_candidate_in_pool"] = c["summary"]["nc_candidate_in_pool"]
        out["arms"][label] = arm
        print(label, json.dumps(arm), flush=True)
    json.dump(out, open(sys.argv[2], "w"), indent=1)


if __name__ == "__main__":
    main()
