"""E069: why a label split loses an NC genome (diagnosis; truth to describe only).

For every genome NC in BASE but not in SPLIT (`gains66.score`), takes its best NC copy in BASE
(sample, bin) and reports where that copy's bp went in SPLIT: kept in the bin, moved to a new
bin (`<bin>~<rank><label>`) or unbinned, and how the copy's contigs were labelled at RANK
(the bin's main label, other labels, none). It answers whether a loss is a labelling error on
the genome's own contigs or the genome sitting under a minority label of a mixed bin.

Usage: python lost69.py REAL_DATASET GSA_DATASET BASE SPLIT TAXA RANK [OUT_JSON]
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402

from binbench.truth import load_truth  # noqa: E402
from binner.io import read_bins  # noqa: E402
from binner.taxonomy import read_taxa  # noqa: E402


def main(real_name: str, gsa_name: str, base_path: str, split_path: str, taxa: str,
         rank: str, out_path: str | None = None) -> None:  # fmt: skip
    gsa = G.Copies(gsa_name)
    length, share = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    truth = load_truth(real.ds.path("truth"))
    base, split = read_bins(base_path), read_bins(split_path)
    _, sb = G.score(real, truth, base, length, share)
    _, ss = G.score(real, truth, split, length, share)
    lost = sorted(sb["nc"] - ss["nc"])
    names = {v: k for k, v in real.names.items()}
    labels = read_taxa(taxa, real.ids, rank)
    ids = np.array(real.ids)
    rows = []
    for g in lost:
        mine = np.flatnonzero(real.genome == g)
        best = None  # the copy (sample) with most bp in one base bin
        for s in np.unique(real.sample[mine]):
            m = mine[real.sample[mine] == s]
            per_bin = Counter()
            for i in m:
                if ids[i] in base:
                    per_bin[base[ids[i]]] += int(real.length[i])
            if per_bin:
                b, bp = per_bin.most_common(1)[0]
                if best is None or bp > best[2]:
                    best = (int(s), b, bp, m)
        s, b, bp, m = best
        inbin = [i for i in m if base.get(ids[i]) == b]
        where = Counter()
        lab = Counter()
        for i in inbin:
            nb = split.get(ids[i])
            where["kept" if nb == b else "moved" if nb else "unbinned"] += int(real.length[i])
            lab[int(labels[i])] += int(real.length[i])
        # the bin's main label in this sample (most labelled bp among all its contigs)
        members = [i for i in np.flatnonzero(real.sample == s) if base.get(ids[i]) == b]
        allab = Counter()
        for i in members:
            if labels[i] >= 0:
                allab[int(labels[i])] += int(real.length[i])
        main_label = allab.most_common(1)[0][0] if allab else -1
        rows.append({
            "genome": names[g], "sample": real.samples[s], "bin": b, "copy_bp_in_bin": bp,
            "bin_bp": int(sum(real.length[i] for i in members)),
            "bin_labels": len(allab), "genome_bp_by_fate": dict(where),
            "genome_bp_main_label": lab.get(main_label, 0), "genome_bp_unlabelled": lab.get(-1, 0),
            "genome_bp_other_labels": sum(v for k, v in lab.items() if k not in (main_label, -1)),
            "genome_labels": len([k for k in lab if k >= 0]),
        })  # fmt: skip
    out = {"rank": rank, "lost": rows}
    print(json.dumps(out, indent=1))
    if out_path:
        Path(out_path).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
