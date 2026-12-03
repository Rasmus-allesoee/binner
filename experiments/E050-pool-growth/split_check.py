"""E050: how close marker-guided splitting comes for E049's contaminated genomes.

Truth is used here, on dev targets only (design measurement, before the scored
runs). For every genome of the `contaminated` class (`classes.json`), and for
the twins as a reference, this reports:
- E049's best candidate: the share of the genome it holds (`cover`) and the
  genome's share of it;
- the split parts (`scratch/E050/<dataset>/split-base.json`, made by
  `design.py`): the part holding most of the genome, with its completeness and
  purity, and the best completeness among parts where the genome is at least
  95% pure;
- whether the median-family rule split the genome's best candidate at all, and
  into how many parts.

Usage: pixi run python experiments/E050-pool-growth/split_check.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry, repo_root
from binbench.truth import UNKNOWN_GENOME, load_truth

HERE = Path(__file__).resolve().parent
E049 = HERE.parent / "E049-v0-pipeline"
TARGETS = ("cami2-oral-mam-s6", "cami2-gastrointestinal-mam-s0", "cami2-skin-mam-s1")


def main() -> None:
    classes = json.loads((HERE / "classes.json").read_text())
    ceiling = json.loads((E049 / "ceiling.json").read_text())
    registry = load_registry()
    out = {}
    for ds_id in TARGETS:
        ds = registry[ds_id]
        truth = load_truth(ds.path("truth"))
        scratch = repo_root() / "scratch" / "E050" / ds_id
        npz = np.load(next((repo_root() / "runs").glob(
            f"{ceiling[ds_id]['run_id']}/binner/candidates.npz")))  # fmt: skip
        ids = [str(c) for c in npz["ids"]]
        genome = np.array([truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
        length = np.array([truth.contig_length[c] for c in ids], dtype=np.int64)
        parts = json.loads((scratch / "split-base.json").read_text())["parts"]
        by_parent: dict[str, list] = {}
        for name, members in parts:
            parent = name[2:].rsplit(".", 1)[0]
            by_parent.setdefault(parent, []).append(np.array(members))
        rows = {}
        for g, info in classes[ds_id].items():
            if info["class"] not in ("contaminated", "twin"):
                continue
            size = truth.genome_size[g]
            lost = ceiling[ds_id]["all"]["pool_lost_genomes"][g]
            best_part, best_pure = (0.0, 0.0), 0.0
            for members in (m for ms in by_parent.values() for m in ms):
                mine = int(length[members][genome[members] == g].sum())
                if not mine:
                    continue
                total = int(length[members].sum())
                completeness, purity = mine / size, mine / total
                if completeness > best_part[0]:
                    best_part = (completeness, purity)
                if purity >= 0.95:
                    best_pure = max(best_pure, completeness)
            cover = lost.get("cover_candidate", "")
            split = by_parent.get(cover, [])
            rows[g] = {
                "class": info["class"],
                "e049_cover": round(lost["cover"], 3),
                "e049_own_share": round(lost.get("own_share", 0.0), 3),
                "cover_candidate_split_into": len(split),
                "best_part_completeness": round(best_part[0], 3),
                "best_part_purity": round(best_part[1], 3),
                "best_pure_part_completeness": round(best_pure, 3),
            }
        out[ds_id] = rows
    (HERE / "split_check.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(
        "| Target | genome | class | E049 cover / own share | cover candidate split into "
        "| best part: completeness / purity | best part >= 95% pure |"
    )
    print("| --- | --- | --- | --- | ---: | --- | ---: |")
    for ds_id, rows in out.items():
        for g, r in sorted(rows.items(), key=lambda kv: (kv[1]["class"], kv[0])):
            print(f"| {ds_id} | {g} | {r['class']} | {r['e049_cover']} / {r['e049_own_share']} "
                  f"| {r['cover_candidate_split_into']} | {r['best_part_completeness']} / "
                  f"{r['best_part_purity']} | {r['best_pure_part_completeness']} |")  # fmt: skip


if __name__ == "__main__":
    main()
