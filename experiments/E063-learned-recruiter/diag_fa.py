"""E063 step 1.3: what the leave-one-bin-out false accepts are (truth labels only).

For the default's calibration rows that pass the default margins while their own bin is
removed (false accepts), the source bin (the row's bin, or its fragment's parent's) and
the landing bin, labelled by truth: the same genome (a genome split between two selected
bins), a strain, the same genus, or more distant. Also the landing bins' size, depth and
purity, against bins without false accepts.

Usage: .pixi/envs/default/bin/python experiments/E063-learned-recruiter/diag_fa.py SITE
"""

from __future__ import annotations

import pickle
import sys
from collections import Counter, defaultdict

import numpy as np

import base63 as B
from common import component_majority, component_purity


def main(site: str) -> None:
    if site == B.HOLDOUT:
        raise SystemExit("Skin is the holdout")
    st = B.setup(site)
    with open(B.SCRATCH / site / "default.pkl", "rb") as fh:
        d = pickle.load(fh)
    v = st.v
    comp, cal, margins = d["comp"], d["cal"], d["margins"]
    binf = d["bin_after_fusion"]
    n = v.n
    rng = np.random.default_rng(st.params.seed)
    parents = np.repeat(np.flatnonzero(binf >= 0), 2)
    parents = parents[v.lengths[parents] > st.params.min_length]
    src_row = np.where(cal["row"] < n, cal["row"], parents[np.maximum(cal["row"] - n, 0)])
    src_bin = binf[src_row]
    need = np.array([margins.get(int(b), np.inf) for b in cal["band"]])
    fa = cal["ok"] & (cal["margin"] >= need)
    tgt_bin = comp.bin_index[np.maximum(cal["best"], 0)]
    bins = [np.flatnonzero(binf == b) for b in range(st.n_bins)]
    maj = component_majority(v, bins)
    rel = Counter()
    rel_n = Counter()
    for s_, t_, bp in zip(src_bin[fa], tgt_bin[fa], cal["bp"][fa], strict=True):
        if maj[s_] < 0 or maj[t_] < 0:
            k = "unknown"
        else:
            gs, gt = v.copy_origin[maj[s_]][1], v.copy_origin[maj[t_]][1]
            rs, rt = bins[s_][0], bins[t_][0]
            if gs == gt:
                k = "same genome"
            elif v.species[rs] >= 0 and v.species[rs] == v.species[rt]:
                k = "strain"
            elif v.genus[rs] >= 0 and v.genus[rs] == v.genus[rt]:
                k = "same genus"
            else:
                k = "distant"
        rel[k] += bp
        rel_n[(int(s_), int(t_), k)] += bp
    tot = sum(rel.values())
    print(f"{site}: false accepts {tot / 1e6:.2f} Mb by source/landing relation:",
          {k: round(x / tot, 3) for k, x in rel.most_common()}, flush=True)
    pairs = sorted(rel_n.items(), key=lambda t: -t[1])[:15]
    land = defaultdict(float)
    for (s_, t_, k), bp in rel_n.items():
        land[t_] += bp
    print("  top source -> landing pairs (Mb, relation, landing bin Mb, purity, depth):")
    for (s_, t_, k), bp in pairs:
        m = bins[t_]
        print(f"    {s_} -> {t_}: {bp / 1e6:.2f} {k}; landing {v.lengths[m].sum() / 1e6:.1f} Mb, "
              f"purity {component_purity(v, m):.3f}, depth {np.median(d['comp'].abund[t_]):.1f}; "
              f"source {v.lengths[bins[s_]].sum() / 1e6:.1f} Mb", flush=True)
    heavy = [t for t, x in land.items() if x > 0.01 * tot]
    others = [b for b in range(st.n_bins) if b not in land]
    for name, group in (("heavy landing bins", heavy), ("bins without false accepts", others)):
        size = [v.lengths[bins[b]].sum() / 1e6 for b in group]
        pur = [component_purity(v, bins[b]) for b in group]
        dep = [float(np.median(comp.abund[b])) for b in group]
        print(f"  {name}: {len(group)}; size median {np.median(size):.2f} Mb, purity median "
              f"{np.median(pur):.3f}, median depth {np.median(dep):.1f}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
