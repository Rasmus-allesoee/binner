"""Bring E052's scored test-site runs into the local run log and test ledger.

The VM job (`vm-e052.sh`) uploads each scored part to
`<bucket>/binner/runs/E052/<site>-<method>/`: its run log line (`run.jsonl`), its
ledger line (`ledger-<run id>.jsonl`) and its run folder `<run id>/`. This appends
each run log line to `results/runs.jsonl` unless that run id is logged already;
`binbench.runlog.log_run` also appends the matching line to
`results/test-ledger.jsonl`, and the result is checked against the VM's ledger line.
A ledger line without a run log line (a scoring interrupted by a preemption before
its run line was uploaded) is still an access: with `--final`, after the job has
ended, it goes into the local ledger too. (While the job runs, a ledger line
uploaded just before its run line would look orphaned, so the check waits.) A run
whose ledger line is already local gets only its run log line.
Only the metrics (and v0's run.json) are copied to `runs/<run id>/`: the bins and
candidate pools of the sealed sites stay in the bucket, because nothing here
analyses them.

A lock in `runs/` makes a second copy of this script wait, so a run is never
logged twice (E051 logged one twice when two copies ran at once).

Usage: pixi run python experiments/E052-m2-milestone/fetch.py [--final]
"""

from __future__ import annotations

import fcntl
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from binbench.datasets import results_dir, runs_dir
from binbench.runlog import append_jsonl, log_run, read_runs

ROOT = Path(__file__).resolve().parents[2]
PREFIX = "gs://dl-binner-archive-167650584170/binner/runs/E052"
LEDGER_KEYS = ("run_id", "time", "dataset", "git", "label", "milestone")


def gcloud(*args: str, check: bool = True) -> str:
    cmd = [str(ROOT / "scripts" / "gcp.sh"), "gcloud", "storage", *args]
    return subprocess.run(cmd, check=check, capture_output=True, text=True).stdout


def ledger_ids() -> set[str]:
    path = results_dir() / "test-ledger.jsonl"
    if not path.exists():
        return set()
    return {json.loads(line)["run_id"] for line in path.read_text().splitlines() if line.strip()}


def fetch(final: bool) -> None:
    logged = {r["run_id"] for r in read_runs()}
    known = ledger_ids()
    lines = [p for p in gcloud("ls", f"{PREFIX}/*/run.jsonl").split() if p.endswith("run.jsonl")]
    with tempfile.TemporaryDirectory() as tmp:
        for remote in sorted(lines):
            folder = remote.rsplit("/", 1)[0]
            local, ledger = Path(tmp) / "run.jsonl", Path(tmp) / "ledger.jsonl"
            gcloud("cp", remote, str(local))
            record = json.loads(local.read_text())
            gcloud("cp", f"{folder}/ledger-{record['run_id']}.jsonl", str(ledger))
            vm_ledger = json.loads(ledger.read_text())
            if vm_ledger != {k: record.get(k) for k in LEDGER_KEYS}:
                raise SystemExit(f"{remote}: the VM's ledger line does not match its run record")
            if record.get("dataset_role") != "test" or not record.get("milestone"):
                raise SystemExit(f"{remote}: not a milestone run on a test dataset")
            run_id = record["run_id"]
            dest = runs_dir() / run_id
            dest.mkdir(parents=True, exist_ok=True)
            for name in ("metrics.json", "metrics_secondary.json"):
                gcloud("cp", f"{folder}/{run_id}/{name}", str(dest / name))
            if record.get("binner_stats"):
                (dest / "binner").mkdir(exist_ok=True)
                run_json = f"{folder}/{run_id}/binner/run.json"
                gcloud("cp", run_json, str(dest / "binner" / "run.json"))
            if run_id in logged:
                print(f"{run_id} {record['label']} {record['dataset']}: already logged")
                continue
            if run_id in known:  # its access is in the ledger already
                append_jsonl(results_dir() / "runs.jsonl", record)
            else:
                log_run(record)  # appends to runs.jsonl and, for a test dataset, the ledger
                known.add(run_id)
            logged.add(run_id)
            nc = record["metrics"]["nc"]
            print(f"{run_id} {record['label']} {record['dataset']}: logged, NC {nc}")
        if not final:
            return
        # Accesses whose run line never arrived still belong in the ledger.
        for remote in gcloud("ls", f"{PREFIX}/*/ledger-*.jsonl", check=False).split():
            if not remote.endswith(".jsonl"):
                continue
            local = Path(tmp) / "orphan.jsonl"
            gcloud("cp", remote, str(local))
            entry = json.loads(local.read_text())
            if entry["run_id"] not in known:
                append_jsonl(results_dir() / "test-ledger.jsonl", entry)
                known.add(entry["run_id"])
                print(
                    f"{entry['run_id']} {entry['label']} {entry['dataset']}: access without "
                    "a run line, added to the test ledger"
                )


def main() -> None:
    runs_dir().mkdir(parents=True, exist_ok=True)
    with open(runs_dir() / ".e052-fetch.lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        fetch(final="--final" in sys.argv[1:])


if __name__ == "__main__":
    main()
