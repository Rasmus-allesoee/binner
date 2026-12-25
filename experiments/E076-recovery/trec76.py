"""E076: label recruitment for the taxonomy mode (T-rec), with Metabuli's real labels.

The taxonomy mode already runs Metabuli + GTDB R226 on every contig, so a recruiter that uses
those labels is a realized mechanism there, not an oracle. Variants (all truth-free):
- `rank0`: an unbinned contig of at least 1 kb joins its nearest bin by the encoder's embedding
  if its species label equals the bin's bp-majority species;
- `claim`: the bin of the sample with the most bp of the contig's species claims it, at any
  distance (room76's rule, without CheckM2);
- `+ours`: only bins our own 107-marker estimate rates not NC receive contigs;
- every variant rejects a contig carrying a single-copy KO the bin already holds (`nodup`);
- `+veto`: also a contig covered >= 20% by the bin's own contigs (self76: another strain's copy
  of a region the bin has, or a repeat);
- `+depth`: the own-sample depth gate of iteration 6 (gate76.py).
Scored: cohort `checkm2-counts` (all, held out) and the own-genus share of the added bp; Oral
real truth NC, MQ, Q, purity and bp precision.

Usage: python trec76.py SITE   (writes trec76-SITE.json)
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from rec76 import MIN_PIECE_BP, apply  # noqa: E402

TAXA = {"cohort": L.ROOT / "scratch/e070/tax/metabuli-gtdb226-taxa.tsv.gz",
        "oral": L.ROOT / "data/cami2-oral-megahit/taxonomy/metabuli-gtdb226-taxa.tsv.gz"}  # fmt: skip


def labels(run, site, column):
    out = np.full(len(run.ids), -1)
    names: dict = {}
    with gzip.open(TAXA[site], "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            i = run.index.get(f[0])
            if i is not None and len(f) > column and f[column]:
                out[i] = names.setdefault(f[column], len(names))
    return out


def main(site: str) -> None:
    run = L.load(site)
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    sp_ = labels(run, site, 3)
    gen = labels(run, site, 2)
    z = np.load(L.ROOT / "scratch" / "e076" / f"scores-{site}-R-emb.npz")
    i, p, rank, dup = z["i"], z["p"], z["f_rank"], z["f_sc_dup"]
    ours = {}
    with open(L.SCRATCH / site / "selection.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ours[row["bin_id"]] = float(row["completeness"]) > 90 and float(row["contamination"]) < 5
    ours_nc = np.array([ours.get(k[0], False) for k in keys])
    maj, gmaj = {}, {}
    for q, k in enumerate(keys):
        idx = run.pieces[k]
        for lab, d in ((sp_, maj), (gen, gmaj)):
            v, w = lab[idx], run.lengths[idx]
            if (v >= 0).any():
                d[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    # claim: per (sample, species) the bin with most bp of it
    claim = {}
    for q, k in enumerate(keys):
        idx = run.pieces[k]
        c = Counter()
        for a in idx:
            if sp_[a] >= 0:
                c[sp_[a]] += run.lengths[a]
        for s, v in c.items():
            key = (k[1], s)
            if key not in claim or v > claim[key][1]:
                claim[key] = (q, v)
    if site == "cohort":
        from cm2 import CheckM2
        from reach74 import MODELS, counts, score_pieces

        cm = CheckM2(MODELS, threads=4)
        base = score_pieces(cm, run, run.pieces)
        out = {"base": {"all": counts(run, base, run.pieces), "held_out": counts(run, base, run.pieces, L.HELD_OUT)}}
    else:
        from reach74 import truth_eval

        out = {"base": truth_eval(run, run.pieces)}
        g = run.genome
        main_g = {}
        for q, k in enumerate(keys):
            v, w = g[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                main_g[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    print("base", json.dumps(out["base"]), flush=True)
    binned = np.zeros(len(run.ids), dtype=bool)
    for v in run.pieces.values():
        binned[v] = True
    sc_kos = None
    pk = [f"{k[0]}|{k[1]}" for k in keys]
    s_ = np.load(L.ROOT / "scratch" / "e076" / f"self76-{site}.npz")
    srow = {(a, b): r for r, (a, b) in enumerate(zip(s_["contig"].tolist(), s_["piece"].tolist(), strict=True))}
    sr = np.array([srow.get((str(run.ids[a]), pk[b]), -1) for a, b in zip(i, p, strict=True)])
    redundant = np.where(sr >= 0, s_["self_cov"][np.maximum(sr, 0)], 0.0) >= 0.2
    from gate76 import depth_ok

    dok = depth_ok(run, keys, p, z["f_depth_abs_z"])
    for variant in ("rank0", "rank0+veto", "rank0+veto+depth", "rank0+ours", "claim", "claim+ours"):
        if variant.startswith("rank0"):
            m = (rank == 0) & (dup == 0) & (sp_[i] >= 0)
            m &= sp_[i] == np.array([maj.get(q, -2) for q in p])
            if "ours" in variant:
                m &= ~ours_nc[p]
            if "veto" in variant:
                m &= ~redundant
            if "depth" in variant:
                m &= dok
            ai, ap = i[m], p[m]
        else:
            # every unbinned contig with a species claimed by a bin of its sample; nodup by the pair table where present
            dupd = {(a, b): d for a, b, d in zip(i.tolist(), p.tolist(), dup.tolist(), strict=True)}
            ai, ap = [], []
            for a in np.flatnonzero(~binned & (sp_ >= 0)):
                c = claim.get((run.sample_names[run.sample[a]], sp_[a]))
                if c is None:
                    continue
                q = c[0]
                if "ours" in variant and ours_nc[q]:
                    continue
                if dupd.get((a, q), 0) > 0:
                    continue
                ai.append(a)
                ap.append(q)
            ai, ap = np.array(ai, dtype=np.int64), np.array(ap, dtype=np.int64)
        pieces = apply(run, keys, ai, ap)
        added = run.lengths[ai].sum()
        if site == "cohort":
            sc = score_pieces(cm, run, pieces)
            gm = np.array([gmaj.get(q, -2) for q in ap])
            hg = gen[ai] >= 0
            own = run.lengths[ai][hg & (gen[ai] == gm)].sum() / max(1, run.lengths[ai][hg].sum())
            r = {"all": counts(run, sc, pieces), "held_out": counts(run, sc, pieces, L.HELD_OUT),
                 "added_mbp": round(added / 1e6, 2), "own_genus_share": round(float(own), 3)}  # fmt: skip
        else:
            r = truth_eval(run, pieces)
            ok = run.genome[ai] == np.array([main_g.get(q, -2) for q in ap])
            r.update({"added_mbp": round(added / 1e6, 2),
                      "precision_bp": round(float(run.lengths[ai][ok].sum() / max(1, added)), 3)})  # fmt: skip
        out[variant] = r
        print(variant, json.dumps(r), flush=True)
    L.save_json(out, HERE / f"trec76-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1])
