"""E075, for the next step: how much NC does the default's selection leave in its pool?

Usage: python sel75.py SITE   (oral: also by truth; cohort: by checkm2-counts only)

Every Leiden cluster of the default's run (candidates.npz: 120 runs, both encoder members), cut
per sample and kept if at least 300 kb, is scored by `checkm2-counts`. A candidate CheckM2 rates
NC is "missed" if less than half of its bp lies in one final bin that CheckM2 rates NC. Missed
candidates are deduplicated greedily by completeness − 5 × contamination (a later one is
dropped if half of the smaller's bp overlaps an accepted one); their number bounds what a better
selection could add (conflicts with the final non-NC bins ignored). On Oral real each accepted
candidate is also scored by truth: is it NC for its main genome, and is that genome NC in no
final bin? Writes sel75-SITE.json. Prints progress while scoring.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from cm2 import CheckM2  # noqa: E402
from reach74 import MIN_BIN_BP, MODELS, score_pieces  # noqa: E402

MIN_CAND = 300_000


def main(site: str) -> None:
    run = L.load(site)
    z = np.load(L.SCRATCH / site / "candidates.npz")
    labels, samples = z["labels"], z["samples"]
    model = CheckM2(MODELS, threads=6)
    cands = []
    for r in range(labels.shape[0]):
        lab = labels[r]
        ok = lab >= 0
        key = lab[ok].astype(np.int64) * 64 + samples[ok]
        idx = np.flatnonzero(ok)
        order = np.argsort(key, kind="stable")
        key, idx = key[order], idx[order]
        cuts = np.flatnonzero(np.diff(key)) + 1
        for part in np.split(idx, cuts):
            if run.lengths[part].sum() >= MIN_CAND:
                cands.append(part)
    # identical sets across runs are scored once
    uniq = {}
    for p in cands:
        uniq.setdefault(hash(np.sort(p).tobytes()), p)
    cands = list(uniq.values())
    print(f"{len(cands)} distinct candidates of at least {MIN_CAND} bp", flush=True)
    scores = {}
    t0 = time.time()
    step = 5000
    for a in range(0, len(cands), step):
        part = {i: cands[i] for i in range(a, min(a + step, len(cands)))}
        scores.update(score_pieces(model, run, part))
        done = min(a + step, len(cands))
        eta = (time.time() - t0) / done * (len(cands) - done)
        print(f"scored {done}/{len(cands)}, about {eta / 60:.0f} min left", flush=True)
    final = {k: v for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
    fs = score_pieces(model, run, final)
    owner = np.full(len(run.ids), -1)
    fkeys = list(final)
    for j, k in enumerate(fkeys):
        if fs[k][0] > 90 and fs[k][1] < 5:
            owner[final[k]] = j
    missed = []
    for i, p in enumerate(cands):
        c, k, _ = scores[i]
        if not (c > 90 and k < 5):
            continue
        o = owner[p]
        w = run.lengths[p].astype(float)
        inside = np.bincount(o[o >= 0], weights=w[o >= 0]).max() if (o >= 0).any() else 0.0
        if inside < 0.5 * w.sum():
            missed.append((c - 5 * k, i))
    missed.sort(reverse=True)
    taken = np.zeros(len(run.ids), dtype=bool)
    accepted = []
    for q, i in missed:
        p = cands[i]
        w = run.lengths[p].astype(float)
        if (w * taken[p]).sum() < 0.5 * w.sum():
            accepted.append(i)
            taken[p] = True
    held = [i for i in accepted if run.sample_names[run.sample[cands[i][0]]] in L.HELD_OUT]
    out = {"site": site, "candidates": len(cands),
           "final_nc": int(sum(fs[k][0] > 90 and fs[k][1] < 5 for k in fkeys)),
           "nc_candidates": int(sum(s[0] > 90 and s[1] < 5 for s in scores.values())),
           "missed_nc_candidates": len(missed), "missed_distinct": len(accepted),
           "missed_distinct_held_out": len(held)}  # fmt: skip
    if site == "oral":
        g = run.genome
        gid = {n: i for i, n in enumerate(run.genome_names)}
        size_of = {}
        with open(L.SITES["oral"]["truth"]) as fh:
            next(fh)
            for line in fh:
                c, gn, ln = line.rstrip("\n").split("\t")
                if gn:
                    key = (c.split("C", 1)[0], gid.get(gn, -1))
                    size_of[key] = size_of.get(key, 0) + int(ln)

        def size(m, p):
            return size_of.get((run.sample_names[run.sample[p[0]]], int(m)), 1)

        nc_true = set()
        for k in fkeys:
            p = final[k]
            gg = g[p]
            known = gg >= 0
            if not known.any():
                continue
            m = np.argmax(np.bincount(gg[known], weights=run.lengths[p][known]))
            comp = run.lengths[p][gg == m].sum() / size(m, p)
            pur = run.lengths[p][gg == m].sum() / run.lengths[p].sum()
            if comp > 0.9 and pur > 0.95:
                nc_true.add(int(m))
        true_new = 0
        for i in accepted:
            p = cands[i]
            gg = g[p]
            known = gg >= 0
            if not known.any():
                continue
            m = np.argmax(np.bincount(gg[known], weights=run.lengths[p][known]))
            comp = run.lengths[p][gg == m].sum() / size(m, p)
            pur = run.lengths[p][gg == m].sum() / run.lengths[p].sum()
            if comp > 0.9 and pur > 0.95 and int(m) not in nc_true:
                true_new += 1
        out["missed_true_nc_new"] = true_new
        out["note"] = ("truth: genome size counts all its labelled contigs; final bins are scored "
                       "without their recruits below 1 kb, so final true NC is a slight undercount")
    print(out, flush=True)
    L.save_json(out, HERE / f"sel75-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1])
