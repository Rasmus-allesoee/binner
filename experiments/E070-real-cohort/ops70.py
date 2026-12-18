"""E070, research for the next upgrade: would new candidates hold the genomes the default loses?

Usage: python ops70.py REAL_DATASET GSA_DATASET CANDIDATES_NPZ BINS OUT_JSON

On a real-assembly site with truth (Oral's, D046's run), from the default's per-sample
candidate pool and its final bins. New candidates, Binette-style (bioRxiv 2024.04.20.585171):
- *intersection* A ∩ B and *difference* A − B of two candidates (pool or final bins) of one
  sample that share contigs: consensus cores, and a candidate cleaned by another's view;
- *union* A ∪ B: two partial versions of one genome joined.
For each genome copy the final bins do not make NC (truth as pool67.py: > 90% of the copy's
labelled bp at > 95% purity, unlabelled bp foreign; *real*: the copy holds 90% of the genome),
the question is whether any new candidate makes it NC. That is the ceiling of a perfect
quality estimator choosing among them; conflicts between chosen bins are ignored, so it is an
upper bound. Truth restricts the search to candidates holding part of a lost copy (an oracle;
nothing here is a mechanism).
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402

from binner.io import read_bins  # noqa: E402
from binner.pipeline import load_pool  # noqa: E402


def main(real_name, gsa_name, npz_path, bins_path, out) -> None:
    gsa = G.Copies(gsa_name)
    length, _ = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    min_bp = real.ds.protocol["min_bin_bp"]
    copy_bp, _ = real.sizes()
    where = {c: i for i, c in enumerate(real.ids)}
    npz = np.load(npz_path)
    rowmap = np.array([where.get(str(c), -1) for c in npz["ids"]])
    run = json.loads(Path(npz_path).with_name("run.json").read_text())
    pool = load_pool(npz_path, int(run["config"]["singleton_min_bp"]))
    samples = npz["samples"]  # indices into sample_names
    names = [str(x) for x in npz["sample_names"]]
    L, key = real.length, real.key

    def copy_of(rows):
        """(sample index, genome) holding most labelled bp of rows, its bp, total bp."""
        rows = rows[rows >= 0]
        tot = float(L[rows].sum())
        k = key[rows]
        ok = k >= 0
        if not ok.any():
            return None, 0.0, tot
        u, inv = np.unique(k[ok], return_inverse=True)
        bp = np.bincount(inv, L[rows][ok].astype(float))
        j = int(np.argmax(bp))
        return divmod(int(u[j]), 10**6), float(bp[j]), tot

    def nc_for(rows):
        rows = np.unique(rows[rows >= 0])
        if len(rows) == 0 or L[rows].sum() < min_bp:
            return None
        (sg, bp, tot) = copy_of(rows)
        if sg is None:
            return None
        s, g = sg
        size = copy_bp[(real.samples[s], g)]
        return sg if bp > 0.9 * size and bp > 0.95 * tot else None

    # candidates per sample (pool split by sample, as the harness splits bins), and final bins
    cands: dict[str, list[np.ndarray]] = defaultdict(list)
    for _, members in pool:
        for s in np.unique(samples[members]):
            rows = rowmap[members[samples[members] == s]]
            cands[names[int(s)]].append(rows[rows >= 0])
    final: dict[str, list[np.ndarray]] = defaultdict(list)
    by = defaultdict(list)
    for c, b in read_bins(bins_path).items():
        by[(b, c.split("C", 1)[0])].append(where[c])
    for (_, s), rows in by.items():
        final[s].append(np.array(rows))

    nc_final = {sg for rows_list in final.values() for rows in rows_list if (sg := nc_for(rows))}
    nc_pool = {sg for rows_list in cands.values() for rows in rows_list if (sg := nc_for(rows))}

    def genome_bp(rows, s_idx, g):
        rows = rows[rows >= 0]
        return float(L[rows][key[rows] == s_idx * 10**6 + g].sum())

    # lost copies: copies with labelled bp of at least min_bin_bp that no final bin makes NC
    lost = [sg for sg, size in ((divmod(int(k), 10**6), None) for k in np.unique(key[key >= 0]))
            if sg not in nc_final and copy_bp[(real.samples[sg[0]], sg[1])] >= min_bp]  # fmt: skip
    found = defaultdict(set)  # kind -> copies made NC
    per_sample = {}
    for s in set(cands) | set(final):
        both = [r for r in cands[s] + final[s] if len(r)]
        sets = [set(r.tolist()) for r in both]
        index = defaultdict(list)  # row -> candidates holding it
        for j, rs in enumerate(sets):
            for row in rs:
                index[row].append(j)
        per_sample[s] = (both, sets, index)
    for s_idx, g in lost:
        s = real.samples[s_idx]
        size = copy_bp[(s, g)]
        both, sets, index = per_sample.get(s, ([], [], {}))
        gbp = [genome_bp(r, s_idx, g) for r in both]
        sg = (s_idx, g)
        for i in (i for i, bp in enumerate(gbp) if bp > 0.9 * size):  # can give ∩ and −
            others = set().union(*(index[row] for row in sets[i])) - {i}
            for j in others:
                if nc_for(np.fromiter(sets[i] & sets[j], dtype=np.int64)) == sg:
                    found["intersection"].add(sg)
                if nc_for(np.fromiter(sets[i] - sets[j], dtype=np.int64)) == sg:
                    found["difference"].add(sg)
        partial = [i for i, bp in enumerate(gbp) if bp > 0.2 * size]  # can give ∪
        for a, i in enumerate(partial):
            for j in partial[a + 1:]:
                if nc_for(np.fromiter(sets[i] | sets[j], dtype=np.int64)) == sg:
                    found["union"].add(sg)
        if sg in nc_pool:
            found["pool"].add(sg)

    def genomes(copies, real_only):
        out = set()
        for s_idx, g in copies:
            if not real_only or copy_bp[(real.samples[s_idx], g)] >= 0.9 * length[g]:
                out.add(g)
        return out

    final_g, final_r = genomes(nc_final, False), genomes(nc_final, True)
    report = {"dataset": real_name, "lost_copies": len(lost),
              "final_nc": len(final_g), "final_real_nc": len(final_r)}  # fmt: skip
    for kind in ("pool", "intersection", "difference", "union"):
        report[kind] = {"copies": len(found[kind]),
                        "new_nc": len(genomes(found[kind], False) - final_g),
                        "new_real_nc": len(genomes(found[kind], True) - final_r)}  # fmt: skip
    every = set().union(*found.values()) if found else set()
    report["any"] = {"copies": len(every), "new_nc": len(genomes(every, False) - final_g),
                     "new_real_nc": len(genomes(every, True) - final_r)}  # fmt: skip
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:6])
