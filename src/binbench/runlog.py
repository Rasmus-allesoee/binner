"""The run log and the sealed-test-set guard.

Every scored run on a registered dataset appends one compact JSON line to
`results/runs.jsonl` (committed to Git; earlier lines are in closed parts,
`runs-<period>.jsonl`), with the Git commit, whether the tree had uncommitted
changes, the dataset and its role, the config and the headline metrics. Full
reports go to `runs/<run id>/` (not committed).

Test datasets are sealed: scoring one requires a milestone reason and a clean
Git tree, and the access is also appended to `results/test-ledger.jsonl`. This
turns the most important rule of the project, "never tune on test data", into
something visible in history rather than a matter of memory.
"""

from __future__ import annotations

import json
import subprocess
import uuid
from datetime import UTC, datetime
from pathlib import Path

from binbench.datasets import Dataset, repo_root, results_dir


class SealedDatasetError(RuntimeError):
    """Raised when a test dataset is scored without a milestone reason or with a dirty tree."""


# Files the harness itself appends to. Changes to them do not make a tree dirty;
# otherwise every run after the first would be flagged and a second sealed run refused.
HARNESS_LOGS = ("results/runs.jsonl", "results/test-ledger.jsonl")


def git_state(root: Path | None = None) -> dict:
    """Commit, branch and whether tracked files other than the harness logs changed."""
    root = root or repo_root()

    def git(*args: str) -> str:
        return subprocess.run(
            ["git", *args], cwd=root, capture_output=True, text=True, check=True
        ).stdout.strip()

    try:
        return {
            "commit": git("rev-parse", "HEAD"),
            "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "dirty": bool(
                git(
                    "status",
                    "--porcelain",
                    "--untracked-files=no",
                    "--",
                    ".",
                    *(f":(exclude){p}" for p in HARNESS_LOGS),
                )
            ),
        }
    except (subprocess.CalledProcessError, FileNotFoundError):
        return {"commit": None, "branch": None, "dirty": None}


def check_access(dataset: Dataset, milestone: str | None, git: dict) -> None:
    """Refuse to score a sealed test dataset unless it is a declared, clean milestone run."""
    if dataset.role == "excluded":
        raise SealedDatasetError(f"dataset {dataset.id!r} is excluded from scoring")
    if dataset.role != "test":
        return
    if not milestone:
        raise SealedDatasetError(
            f"{dataset.id!r} is a sealed test dataset. Score it only at a milestone, "
            "with --milestone '<reason>' (see AGENTS.md, rule 1)."
        )
    if git.get("dirty") or not git.get("commit"):
        raise SealedDatasetError("test datasets may only be scored from a committed, clean tree")


def new_run_id() -> str:
    return datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:6]


def append_jsonl(path: Path, record: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as out:
        out.write(json.dumps(record, sort_keys=True) + "\n")


def log_run(record: dict, results: Path | None = None) -> None:
    """Append a run record to runs.jsonl, and to the test ledger for test datasets."""
    results = results or results_dir()
    append_jsonl(results / "runs.jsonl", record)
    if record.get("dataset_role") == "test":
        ledger = {
            k: record.get(k) for k in ("run_id", "time", "dataset", "git", "label", "milestone")
        }
        append_jsonl(results / "test-ledger.jsonl", ledger)


def run_log_parts(results: Path | None = None) -> list[Path]:
    """The run log's files in order: closed parts (`runs-<period>.jsonl`), then `runs.jsonl`.

    New runs are appended to `runs.jsonl` only. When it nears AGENTS.md's 1 MB limit for
    files in Git, its lines move unchanged to a closed part named for their period.
    """
    results = results or results_dir()
    parts = sorted(results.glob("runs-*.jsonl"))
    return [*parts, results / "runs.jsonl"]


def read_runs(results: Path | None = None) -> list[dict]:
    rows = []
    for path in run_log_parts(results):
        if path.exists():
            rows += [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
    return rows
