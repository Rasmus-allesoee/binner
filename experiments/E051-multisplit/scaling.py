"""E051 scaling on the Mac: v0's multi-split modes on three Skin samples.

Input: a folder holding a subset of a multi-split site (`contigs.fna`,
`depth.tsv`, `truth.tsv`), made from samples S1, S13 and S15 of `cami2-skin`
(99,472 contigs of at least 1 kb).

The subset gets a dataset card (`cami2-skin-e051-subset`, multi-split
protocol) in a scratch workspace with its own registry, data root, run log
and run folders (`$BINNER_DATASETS`, `$BINNER_DATA`, `$BINNER_RESULTS`,
`$BINNER_RUNS`), so nothing reaches the repository's run log. Each config runs
as `binbench run` in a child process, while the summed resident memory of that
process and all its children (the Leiden workers) is sampled every 2 seconds.

Reported per config: the binner's stage timings, its peak memory per stage
(`peak_memory_mb`: the main process and its largest finished child), each
graph's size, Leiden workers and seconds, and the summed peak. The subset's
scores are a sanity check only (they choose nothing), and the scratch runs let
`diagnostics.py` be tested before the VM runs exist.

Usage: pixi run python experiments/E051-multisplit/scaling.py SUBSET_DIR [--configs ...]
Output: scaling.json next to this script, and Markdown on stdout.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import subprocess
import sys
import time
from pathlib import Path

import psutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def tree_rss(proc: psutil.Process) -> int:
    total = 0
    for p in [proc, *proc.children(recursive=True)]:
        with contextlib.suppress(psutil.NoSuchProcess):
            total += p.memory_info().rss
    return total


SUBSET_ID = "cami2-skin-e051-subset"
CARD = f"""id: {SUBSET_ID}
title: E051 scaling subset, CAMI II skin samples S1, S13 and S15 (multi-split)
role: dev
status: ready
kind: simulated
source: {{}}
history: E051 scaling on the Mac only; scratch, never in the repository's run log.
files: {{contigs: contigs.fna, depth: depth.tsv, truth: truth.tsv}}
protocol:
  {{min_bin_bp: 200000, min_contig_bp: 0, secondary_min_contig_bp: 2000, split_separator: C}}
"""


def workspace(work: Path, subset: Path) -> dict[str, str]:
    """A scratch registry, data root, run log and run folders; returns the environment."""
    for name in ("cards", "data", "results", "runs"):
        (work / name).mkdir(parents=True, exist_ok=True)
    (work / "cards" / f"{SUBSET_ID}.yaml").write_text(CARD)
    for link, target in ((work / "data" / SUBSET_ID, subset.resolve()),
                         (work / "data" / "refs", ROOT / "data" / "refs")):  # fmt: skip
        if not link.exists():
            link.symlink_to(target)
    return {
        "BINNER_DATASETS": str(work / "cards"),
        "BINNER_DATA": str(work / "data"),
        "BINNER_RESULTS": str(work / "results"),
        "BINNER_RUNS": str(work / "runs"),
    }


def run_one(config: str, env: dict[str, str], threads: int) -> dict:
    import os

    label = f"E051-{Path(config).stem.removeprefix('e051-')}"
    cmd = [
        sys.executable, "-c", "import sys; from binbench.cli import main; sys.exit(main())",
        "run", "--dataset", SUBSET_ID, "--config", config, "--label", label,
        "--threads", str(threads),
    ]  # fmt: skip
    start = time.time()
    proc = subprocess.Popen(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env={**os.environ, **env}
    )
    watched = psutil.Process(proc.pid)
    peak, trace = 0, []
    while proc.poll() is None:
        try:
            rss = tree_rss(watched)
        except psutil.NoSuchProcess:
            break
        peak = max(peak, rss)
        trace.append((round(time.time() - start, 1), round(rss / 1e9, 2)))
        time.sleep(2)
    _, stderr = proc.communicate()
    if proc.returncode:
        raise SystemExit(f"{config} failed:\n{stderr[-3000:]}")
    log = Path(env["BINNER_RESULTS"]) / "runs.jsonl"
    record = json.loads(log.read_text().splitlines()[-1])
    return {
        "config": config,
        "run_id": record["run_id"],
        "wall_seconds": round(time.time() - start, 1),
        "summed_peak_gb": round(peak / 1e9, 2),
        "memory_trace_gb": trace,
        "stats": record["binner_stats"],
        "metrics": {
            k: record["metrics"][k]
            for k in ("nc", "nc_genome_sample_pairs", "mq", "bp_weighted_purity")
        },  # fmt: skip
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("subset", type=Path)
    parser.add_argument(
        "--configs", nargs="*", default=["configs/e051-sc.yaml", "configs/e051-cs.yaml"]
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--work", type=Path, default=ROOT / "scratch" / "E051" / "scaling")
    args = parser.parse_args()
    env = workspace(args.work, args.subset)
    results = []
    for config in args.configs:
        name = Path(config).stem
        result = run_one(config, env, args.threads)
        results.append(result)
        s = result["stats"]
        print(f"{name}: {result['wall_seconds']} s, summed peak {result['summed_peak_gb']} GB, "
              f"stages {s['seconds']}, subset {result['metrics']}", flush=True)  # fmt: skip
    (HERE / "scaling.json").write_text(json.dumps(results, indent=1) + "\n")

    print("\n| Config | Stage | Seconds | Peak, main (GB) | Peak, largest child (GB) |")
    print("| --- | --- | ---: | ---: | ---: |")
    for r in results:
        s = r["stats"]
        name = Path(r["config"]).stem
        mem = s["peak_memory_mb"]
        stage_mem = {"markers": "markers", "features": "features", "knn": "graph",
                     "leiden": "graph", "select": "select"}  # fmt: skip
        for stage in ("read", "markers", "features", "knn", "leiden", "select"):
            m = mem.get(stage_mem.get(stage, ""), {})
            print(f"| {name} | {stage} | {s['seconds'].get(stage, 0):.0f} | "
                  f"{m.get('self', 0) / 1e3:.1f} | {m.get('children', 0) / 1e3:.1f} |")  # fmt: skip
        print(f"| {name} | whole run | {r['wall_seconds']:.0f} | summed peak "
              f"{r['summed_peak_gb']:.1f} | |")  # fmt: skip
    print("\n| Config | Graph | Contigs | Edges | kNN s | Leiden s | Leiden workers |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in results:
        for k, g in enumerate(r["stats"]["multisplit"]["graphs"]):
            print(f"| {Path(r['config']).stem} | {k} | {g['contigs']} | {g['edges']} | "
                  f"{g.get('knn_seconds', 0):.0f} | {g.get('leiden_seconds', 0):.0f} | "
                  f"{g.get('leiden_workers', '')} |")  # fmt: skip


if __name__ == "__main__":
    main()
