"""E074: what CheckM2-guided removal takes out, by genus labels (and by truth on Oral real).

Usage: python genus74.py SITE[:species] NPY [NPY ...]  (genus labels, or species with :species)
Each NPY holds cleaned pieces ((bin, sample), contig indices) from reach74.py or clean74.py.
For the contigs removed from each piece: the share of their bp whose Metabuli genus (GTDB
R226; E069, E070) is the piece's majority genus, another genus, or none; on Oral real also by
truth (the piece's main genome, another genome, unknown). Genus labels are an evaluator
independent of CheckM2, available on the real cohort. Writes genus74-SITE.json.
"""

from __future__ import annotations

import gzip
import json
import sys

import numpy as np

import lib74 as L

TAXA = {"cohort": L.ROOT / "scratch/e070/tax/metabuli-gtdb226-taxa.tsv.gz",
        "oral": L.ROOT / "data/cami2-oral-megahit/taxonomy/metabuli-gtdb226-taxa.tsv.gz"}


def main(site: str, files: list[str], rank: str = "genus") -> None:
    run = L.load(site)
    genus = np.full(len(run.ids), -1)
    names: dict = {}
    with gzip.open(TAXA[site], "rt") as fh:
        next(fh)
        for line in fh:
            c, _, gg, sp_ = line.rstrip("\n").split("\t")
            g = gg if rank == "genus" else sp_
            i = run.index.get(c)
            if i is not None and g:
                genus[i] = names.setdefault(g, len(names))
    out = {}
    for f in files:
        newp = {tuple(k): v for k, v in np.load(f, allow_pickle=True)}
        acc = {"own_genus": 0, "other_genus": 0, "no_genus": 0, "truth_own": 0, "truth_foreign": 0,
               "truth_unknown": 0, "pieces": 0, "kept_bp_own_genus_share_before": [], "after": []}
        for key, idx in newp.items():
            orig = run.pieces.get(key)
            if orig is None or len(idx) == len(orig):
                continue
            acc["pieces"] += 1
            Lb = run.lengths
            g = genus[orig]
            lab = g >= 0
            main = np.argmax(np.bincount(g[lab], weights=Lb[orig][lab])) if lab.any() else -2
            removed = np.setdiff1d(orig, idx)
            gr = genus[removed]
            acc["own_genus"] += int(Lb[removed][gr == main].sum())
            acc["other_genus"] += int(Lb[removed][(gr >= 0) & (gr != main)].sum())
            acc["no_genus"] += int(Lb[removed][gr < 0].sum())
            if run.genome is not None:
                t = run.genome[orig]
                kn = t >= 0
                tm = np.argmax(np.bincount(t[kn], weights=Lb[orig][kn])) if kn.any() else -2
                tr = run.genome[removed]
                acc["truth_own"] += int(Lb[removed][tr == tm].sum())
                acc["truth_foreign"] += int(Lb[removed][(tr >= 0) & (tr != tm)].sum())
                acc["truth_unknown"] += int(Lb[removed][tr < 0].sum())
            other = lambda s: Lb[s][(genus[s] >= 0) & (genus[s] != main)].sum() / Lb[s].sum()  # noqa: E731
            acc["kept_bp_own_genus_share_before"].append(float(other(orig)))
            acc["after"].append(float(other(idx)))
        tot = acc["own_genus"] + acc["other_genus"] + acc["no_genus"]
        res = {"pieces_changed": acc["pieces"], "removed_bp": tot,
               "removed_share_own_genus": acc["own_genus"] / max(tot, 1),
               "removed_share_other_genus": acc["other_genus"] / max(tot, 1),
               "removed_share_no_genus": acc["no_genus"] / max(tot, 1),
               "other_genus_bp_share_in_changed_pieces_before_mean": float(np.mean(acc["kept_bp_own_genus_share_before"])) if acc["pieces"] else None,
               "other_genus_bp_share_in_changed_pieces_after_mean": float(np.mean(acc["after"])) if acc["pieces"] else None}
        if run.genome is not None:
            res.update({"removed_share_truth_own": acc["truth_own"] / max(tot, 1),
                        "removed_share_truth_foreign": acc["truth_foreign"] / max(tot, 1),
                        "removed_share_truth_unknown": acc["truth_unknown"] / max(tot, 1)})
        out[f.rsplit("/", 1)[-1]] = res
    print(json.dumps(out, indent=1))
    L.save_json(out, L.HERE / f"{rank}74-{site}.json")


if __name__ == "__main__":
    rank = "species" if sys.argv[1].endswith(":species") else "genus"
    main(sys.argv[1].split(":")[0], sys.argv[2:], rank)
