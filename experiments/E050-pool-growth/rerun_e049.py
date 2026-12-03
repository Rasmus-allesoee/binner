"""E049's `ceiling.py` and `selection_loss.py`, rerun on E050's scored runs.

Truth is used here, after the scored runs, on dev targets only. The two E049
scripts are reused unchanged except for three things patched in here:
- the run label (`E050-pool`);
- the output folder (this one): `ceiling.json` and `selection_loss.json`;
- the pool rebuild: E050's pool also holds groups of long contigs, so it is
  rebuilt with `binner.pipeline.load_pool` from the run's `candidates.npz`
  (the contract the pipeline writes).

`selection_loss.py` ranks a genome's NC candidates as DAS Tool's default does
(score, N50, size); with the size tie-break the selector ranked them (score,
size, N50), so its `tie_break_subset` column describes the N50 rule only.

Usage: pixi run python experiments/E050-pool-growth/rerun_e049.py [--targets ...]
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from binbench.datasets import cache_dir, refs_dir
from binner.io import read_fasta
from binner.markers import PANELS, find_markers, reference_path
from binner.pipeline import load_pool

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E049-v0-pipeline"))
import ceiling  # noqa: E402

LABEL = "E050-pool"


def rebuild_pool(ds, run_dir: Path, config):
    """The run's ids, eligible sequences, distinct candidates and label matrix."""
    npz = np.load(run_dir / "candidates.npz")
    ids = [str(c) for c in npz["ids"]]
    names, seqs = [], []
    for name, seq in read_fasta(ds.path("contigs")):
        if len(seq) >= config.min_contig_length:
            names.append(name)
            seqs.append(seq)
    if names != ids:
        raise SystemExit(f"{ds.id}: candidates.npz ids differ from the assembly's eligible contigs")
    panel = PANELS[config.markers]
    _, stats = find_markers(
        ids, seqs, panel, reference_path(panel, refs_dir()),
        min_hmm_coverage=config.marker_min_hmm_coverage, cache_dir=cache_dir(),
    )  # fmt: skip
    pool = load_pool(run_dir / "candidates.npz", config.singleton_min_bp)
    seen, distinct = set(), []
    for name, members in pool:
        members = np.sort(members)
        key = members.tobytes()
        if key not in seen:
            seen.add(key)
            distinct.append((name, members))
    return ids, seqs, distinct, len(pool), stats["cache"], npz["labels"]


def main() -> None:
    ceiling.LABEL = LABEL
    ceiling.HERE = HERE
    ceiling.rebuild_pool = rebuild_pool
    import selection_loss  # binds the patched ceiling functions on import

    selection_loss.HERE = HERE
    ceiling.main()
    selection_loss.main()


if __name__ == "__main__":
    main()
