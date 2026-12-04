"""E054: does a spawn-based Leiden pool start on the VM? (diagnosis of three hung jobs)

E054's first three VM jobs hung at the first Leiden grid that headroom.py ran: a
spawned worker could not reopen the pool's semaphore (FileNotFoundError in
SemLock._rebuild), while the pipeline's own Leiden pools work on the same VM
(E051-E053). This script runs `binner.graph.leiden_grid` (spawn workers, as the
pipeline does) on a random graph, from a light main module, or, with
E054_HEAVY_MAIN=1, from a main module that loads E051's diagnostics module at
import as headroom.py does (spawned workers re-run the main module's top level).

Usage: [E054_HEAVY_MAIN=1] pixi run python experiments/E054-taxonomy-headroom/spawncheck.py
Prints "spawn pool ok" with the time, or hangs (run it under `timeout`).
"""

from __future__ import annotations

import os
import time

import numpy as np

if os.environ.get("E054_HEAVY_MAIN") == "1":
    import importlib.util
    from pathlib import Path

    _root = Path(__file__).resolve().parents[2]
    _spec = importlib.util.spec_from_file_location(
        "e051_diagnostics", _root / "experiments" / "E051-multisplit" / "diagnostics.py"
    )
    _d51 = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_d51)

from binner.graph import LeidenRun, leiden_grid  # noqa: E402


def main() -> None:
    rng = np.random.default_rng(0)
    # Planted communities (1,000 of 50 nodes, mostly internal edges), so Leiden converges
    # fast; each worker still receives about 30 MB of arrays, as a site's sample does.
    n, m = 50_000, 1_250_000
    u = rng.integers(0, n, m)
    v = np.where(
        rng.random(m) < 0.9, (u // 50) * 50 + rng.integers(0, 50, m), rng.integers(0, n, m)
    )
    d = rng.random(m)
    keep = u != v
    runs = [LeidenRun(100, 1.0, r) for r in (30.0, 50.0, 70.0, 90.0)] * 8
    t0 = time.perf_counter()
    labels = leiden_grid(n, u[keep], v[keep], d[keep], np.full(n, 1000), runs, threads=32)
    heavy = os.environ.get("E054_HEAVY_MAIN") == "1"
    print(f"spawn pool ok (heavy main: {heavy}): {labels.shape} in "
          f"{time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
