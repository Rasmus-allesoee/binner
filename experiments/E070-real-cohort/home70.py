"""E070, research for the next upgrade: do a mixed bin's foreign contigs have a home bin? (truth)

Usage: python home70.py REAL_DATASET GSA_DATASET BINS OUT_JSON

A classifier trained on a sample's own bins (E063's recruiter) can only move a contig to a bin
that stands for its genome. For the genome copies the default's bins do not make NC but whose
best bin holds > 90% of them (cleaning alone could rescue them), this measures:
- the share of the best bin's foreign bp whose genome has a *home bin* in the same sample (a
  bin where that genome is the majority and holds at least 50% of its copy);
- the ceilings, by truth: evicting all foreign contigs (perfect cleaning), evicting only those
  with a home bin, and moving those into their home bins (which may complete the home bins).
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


def main(real_name, gsa_name, bins_path, out) -> None:
    gsa = G.Copies(gsa_name)
    length, _ = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    min_bp = real.ds.protocol["min_bin_bp"]
    copy_bp, _ = real.sizes()
    where = {c: i for i, c in enumerate(real.ids)}
    L, key = real.length, real.key
    by = defaultdict(list)
    for c, b in read_bins(bins_path).items():
        by[(b, c.split("C", 1)[0])].append(where[c])
    bins = [np.array(sorted(v)) for v in by.values()]

    def majority(rows):
        k = key[rows]
        ok = k >= 0
        if not ok.any():
            return None, 0.0
        u, inv = np.unique(k[ok], return_inverse=True)
        bp = np.bincount(inv, L[rows][ok].astype(float))
        j = int(np.argmax(bp))
        return int(u[j]), float(bp[j])

    def nc(rows):
        if len(rows) == 0 or L[rows].sum() < min_bp:
            return None
        m, bp = majority(rows)
        if m is None:
            return None
        s, g = divmod(m, 10**6)
        size = copy_bp[(real.samples[s], g)]
        return (s, g) if bp > 0.9 * size and bp > 0.95 * L[rows].sum() else None

    def genomes(copies, real_only):
        return {g for s, g in copies
                if not real_only or copy_bp[(real.samples[s], g)] >= 0.9 * length[g]}  # fmt: skip

    home = {}  # copy key -> index of its home bin
    for i, b in enumerate(bins):
        m, bp = majority(b)
        if m is not None:
            s, g = divmod(m, 10**6)
            if bp >= 0.5 * copy_bp[(real.samples[s], g)]:
                home[m] = i
    base = {c for b in bins if (c := nc(b))}
    best = {}
    for i, b in enumerate(bins):
        k = key[b]
        for kk in np.unique(k[k >= 0]):
            sg = divmod(int(kk), 10**6)
            bp = float(L[b][k == kk].sum())
            if sg not in base and bp > best.get(sg, (0.0, -1))[0]:
                best[sg] = (bp, i)
    cleanable = {sg: i for sg, (bp, i) in best.items()
                 if bp > 0.9 * copy_bp[(real.samples[sg[0]], sg[1])]
                 and copy_bp[(real.samples[sg[0]], sg[1])] >= min_bp}  # fmt: skip
    foreign_bp = homed_bp = 0.0
    clean_all, clean_homed = set(), set()
    moved = defaultdict(list)  # home bin -> rows moved in
    for (s, g), i in cleanable.items():
        b = bins[i]
        own = key[b] == s * 10**6 + g
        foreign = b[~own]
        has_home = np.array([int(key[r]) in home and home[int(key[r])] != i for r in foreign], bool)
        foreign_bp += float(L[foreign].sum())
        homed_bp += float(L[foreign[has_home]].sum())
        if nc(b[own]) == (s, g):
            clean_all.add((s, g))
        if nc(np.setdiff1d(b, foreign[has_home])) == (s, g):
            clean_homed.add((s, g))
        for r in foreign[has_home]:
            moved[home[int(key[r])]].append(r)
    completed = set()
    for j, rows in moved.items():
        c = nc(np.union1d(bins[j], np.array(rows)))
        if c and c not in base:
            completed.add(c)
    report = {
        "dataset": real_name, "nc": len(genomes(base, False)), "real_nc": len(genomes(base, True)),
        "cleanable_copies": len(cleanable),
        "foreign_bp": int(foreign_bp), "foreign_bp_with_home": int(homed_bp),
        "share_with_home": round(homed_bp / foreign_bp, 4) if foreign_bp else None,
        "perfect_cleaning": {"new_nc": len(genomes(clean_all, False) - genomes(base, False)),
                             "new_real_nc": len(genomes(clean_all, True) - genomes(base, True))},
        "evict_homed_only": {"new_nc": len(genomes(clean_homed, False) - genomes(base, False)),
                             "new_real_nc": len(genomes(clean_homed, True) - genomes(base, True))},
        "home_bins_completed": {"new_nc": len(genomes(completed, False) - genomes(base, False)),
                                "new_real_nc": len(genomes(completed, True) - genomes(base, True))},
    }  # fmt: skip
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:5])
