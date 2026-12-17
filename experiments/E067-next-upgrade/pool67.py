"""E067: does v0's candidate pool hold NC versions of the genomes it loses? (truth)

Rebuilds a v0 run's pool (`binner.pipeline.load_pool`) and asks, for every genome, whether
any candidate is NC for one of its copies (> 90% of the copy's labelled bp, > 95% purity
counting unlabelled bp as foreign, >= min_bin_bp), against what the run selected. *Real*
counts restrict to copies holding 90% of the genome's length (gains66's L).

Usage: python pool67.py REAL_DATASET GSA_DATASET CANDIDATES_NPZ BINS
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402

from binner.io import read_bins  # noqa: E402
from binner.pipeline import load_pool  # noqa: E402


def nc_genomes(groups, real, gpos, copy_bp, length, min_bp):
    """Genomes (all, real) with an NC copy among the candidate groups (lists of contig rows)."""
    allg, realg = set(), set()
    for rows in groups:
        rows = rows[rows >= 0]
        if len(rows) == 0:
            continue
        L = real.length[rows]
        tot = L.sum()
        if tot < min_bp:
            continue
        key = real.key[rows]
        ok = key >= 0
        if not ok.any():
            continue
        u, inv = np.unique(key[ok], return_inverse=True)
        bp = np.bincount(inv, L[ok].astype(float))
        j = int(np.argmax(bp))
        s, g = divmod(int(u[j]), 10**6)
        size = copy_bp[(real.samples[s], g)]
        if bp[j] > 0.9 * size and bp[j] > 0.95 * tot:
            allg.add(g)
            if size >= 0.9 * length[g]:
                realg.add(g)
    return allg, realg


def main(real_name, gsa_name, npz_path, bins_path) -> None:
    gsa = G.Copies(gsa_name)
    length, _ = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    min_bp = real.ds.protocol["min_bin_bp"]
    copy_bp, _ = real.sizes()
    where = {c: i for i, c in enumerate(real.ids)}
    npz = np.load(npz_path)
    rowmap = np.array([where.get(str(c), -1) for c in npz["ids"]])
    pool = load_pool(npz_path, int(json.loads(Path(npz_path).with_name(
        Path(npz_path).name.replace("candidates.npz", "run.json")).read_text())["config"]["singleton_min_bp"]))  # fmt: skip
    groups = []
    samples = npz["samples"]
    for _, members in pool:
        # a candidate is scored per sample, as the harness splits bins
        for s in np.unique(samples[members]):
            groups.append(rowmap[members[samples[members] == s]])
    pool_all, pool_real = nc_genomes(groups, real, None, copy_bp, length, min_bp)
    bins = read_bins(bins_path)
    by = {}
    for c, b in bins.items():
        by.setdefault((b, c.split("C", 1)[0]), []).append(where[c])
    sel_all, sel_real = nc_genomes([np.array(v) for v in by.values()], real, None, copy_bp, length,
                                   min_bp)  # fmt: skip
    out = {"candidates_scored": len(groups), "pool_nc": len(pool_all), "pool_real_nc": len(pool_real),
           "selected_nc": len(sel_all), "selected_real_nc": len(sel_real),
           "in_pool_not_selected_nc": len(pool_all - sel_all),
           "in_pool_not_selected_real": len(pool_real - sel_real),
           "selected_not_in_pool_nc": len(sel_all - pool_all)}  # fmt: skip
    print(json.dumps(out, indent=1))
    (HERE / f"pool67-{real_name}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
