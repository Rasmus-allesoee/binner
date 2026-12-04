"""Bring E053's VM runs into the local run log and run folders.

The VM job (`vm-e053.sh`) uploads each finished run to
`<bucket>/binner/runs/E053/<site>/`: the run folder `<run id>/` and its
line of the VM's run log, `run.jsonl`. This copies each run folder to
`runs/<run id>/` and appends each line to `results/runs.jsonl` unless that run
id is logged already. Run it once, after the job has ended (E051 logged a run
twice when two copies ran at once).

Usage: pixi run python experiments/E053-pool-upgrade/fetch.py
"""

from __future__ import annotations

import json
import subprocess
import tempfile
from pathlib import Path

from binbench.datasets import runs_dir
from binbench.runlog import log_run, read_runs

ROOT = Path(__file__).resolve().parents[2]
PREFIX = "gs://dl-binner-archive-167650584170/binner/runs/E053"


def gcloud(*args: str) -> str:
    cmd = [str(ROOT / "scripts" / "gcp.sh"), "gcloud", "storage", *args]
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def main() -> None:
    logged = {r["run_id"] for r in read_runs()}
    lines = [p for p in gcloud("ls", f"{PREFIX}/*/run.jsonl").split() if p.endswith("run.jsonl")]
    with tempfile.TemporaryDirectory() as tmp:
        for remote in sorted(lines):
            local = Path(tmp) / "run.jsonl"
            gcloud("cp", remote, str(local))
            record = json.loads(local.read_text())
            run_id = record["run_id"]
            folder = remote.rsplit("/", 1)[0]
            if not (runs_dir() / run_id / "binner" / "bins.tsv").exists():
                gcloud("cp", "-r", f"{folder}/{run_id}", str(runs_dir()))
            if run_id in logged:
                print(f"{run_id} {record['label']} {record['dataset']}: already logged")
                continue
            log_run(record)
            logged.add(run_id)
            nc = record["metrics"]["nc"]
            print(f"{run_id} {record['label']} {record['dataset']}: logged, NC {nc}")


if __name__ == "__main__":
    main()
