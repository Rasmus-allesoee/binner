"""Bring E056's logged VM runs (vm-e056.sh) into the local run log and run folders.

E053's fetch.py with E056's bucket prefix: each run folder goes to `runs/<run id>/`
and each line to `results/runs.jsonl` unless that run id is logged already. Run it
once, after the job has ended.

Usage: pixi run python experiments/E056-taxonomy-all-sites/fetch.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "e053_fetch", ROOT / "experiments" / "E053-pool-upgrade" / "fetch.py"
)
fetch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fetch)
fetch.PREFIX = "gs://dl-binner-archive-167650584170/binner/runs/E056"

if __name__ == "__main__":
    fetch.main()
