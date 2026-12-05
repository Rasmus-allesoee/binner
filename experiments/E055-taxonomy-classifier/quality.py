"""E055: how good are Metabuli's labels on Skin? Measured against CAMI's truth.

Truth is used here only, on a dev site. Nothing in this file feeds `src/binner`.

On the eligible contigs of E053's Skin run (D032), with the label models of
`labels.py` and `headroom.py` (`MP` needs the kNN graphs `headroom.py --phase prep`
caches):
1. Coverage: the share of contigs and bp with a taxon at family, genus and species
   (precision floors on, and off), by contig length.
2. Accuracy against CAMI's NCBI taxonomy (`data/cami2-taxonomy/genome-taxonomy.tsv`),
   on contigs of a truth genome, by rank, length and Metabuli score:
   - by name: the GTDB name without its rank prefix and GTDB's letter suffixes
     (`_A`) equals the NCBI name, ignoring case;
   - majority-mapped: each predicted taxon is mapped to the truth taxon holding most of
     its bp; the share of labelled bp that agrees.
3. Genome consistency (`M`): for each genome copy (genome and sample) with labelled
   contigs, the bp share of its majority label.
4. Graph cuts: for every label model and E054's oracle `S` and `S2k`, the kNN edges
   cut, split into edges within one truth genome (harmful), between strains of one
   species, and between species; and the share of all between-species edges cut.
5. Metabuli's score over species-labelled bp (reference overlap).

Usage: pixi run python experiments/E055-taxonomy-classifier/quality.py
Output: quality-cami2-skin.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import csv
import json
import re
from collections import defaultdict

import numpy as np
from headroom import CLASSIFICATIONS, HERE, SITE, d51, hr, labels, model_labels

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth, sample_of

LENGTH_BINS = (1000, 2000, 5000, 10_000, 50_000)
SCORE_BINS = (0.0, 0.07, 0.3, 0.5, 0.7, 0.9)


def norm(name: str) -> str:
    name = re.sub(r"^[a-z]__", "", name)
    name = re.sub(r"_[A-Z]+(?=\s|$)", "", name)
    return name.strip().lower()


def bin_of(values: np.ndarray, edges) -> np.ndarray:
    return np.searchsorted(np.asarray(edges), values, side="right") - 1


def bin_names(edges, unit="") -> list[str]:
    out = []
    for i, lo in enumerate(edges):
        hi = edges[i + 1] if i + 1 < len(edges) else None
        out.append(f"{lo}{unit}-{hi}{unit}" if hi is not None else f">={lo}{unit}")
    return out


def main() -> None:
    ds = load_registry()[SITE]
    run = d51.Run(d51.latest(SITE, "E053"))
    truth = load_truth(ds.path("truth"))
    graphs = hr.load_graphs(hr.cache_path(run, "graphs"), run)
    calls = labels.read_classifications(CLASSIFICATIONS)
    ids, lengths = run.ids, run.lengths.astype(np.int64)
    taxa = {}
    with open(hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == SITE:
                taxa[rec["genome_id"]] = rec
    genome = np.array([truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    known = genome != UNKNOWN_GENOME
    out: dict = {"run": run.record["run_id"], "contigs": len(ids), "bp": int(lengths.sum())}

    # 1. Coverage.
    lbin = bin_of(lengths, LENGTH_BINS)
    lnames = bin_names([b // 1000 for b in LENGTH_BINS], " kb")
    classified = np.array([calls[c].classified for c in ids])
    prok = np.array([bool(calls[c].taxa) for c in ids])
    out["classified"] = {
        "contigs": round(float(classified.mean()), 4),
        "bp": round(float(lengths[classified].sum() / lengths.sum()), 4),
        "prokaryote_bp": round(float(lengths[prok].sum() / lengths.sum()), 4),
    }
    coverage = {}
    for floors in (True, False):
        for rank in labels.RANKS:
            has = np.array([bool((labels.floored(calls[c]) if floors else calls[c].taxa).get(rank))
                            for c in ids])  # fmt: skip
            key = f"{rank}{'' if floors else ' (no floors)'}"
            coverage[key] = {"all": round(float(lengths[has].sum() / lengths.sum()), 4)}
            for b, name in enumerate(lnames):
                m = lbin == b
                coverage[key][name] = round(float(lengths[m & has].sum() / lengths[m].sum()), 4)
    out["coverage_bp"] = coverage

    # 2. Accuracy, by rank, length and score.
    scores = np.array([calls[c].score for c in ids])
    sbin = bin_of(scores, SCORE_BINS)
    snames = bin_names(SCORE_BINS)
    accuracy = {}
    for floors in (True, False):
        for rank in labels.RANKS:
            pred = [(labels.floored(calls[c]) if floors else calls[c].taxa).get(rank) for c in ids]
            has = np.array([p is not None for p in pred]) & known
            truth_name = np.array(
                [taxa[g][rank] if k else "" for g, k in zip(genome, known, strict=True)]
            )
            truth_id = np.array(
                [taxa[g][f"{rank}_taxid"] if k else "" for g, k in zip(genome, known, strict=True)]
            )
            by_name = np.array(
                [bool(p) and norm(p) == norm(t) for p, t in zip(pred, truth_name, strict=True)]
            )
            # majority mapping: predicted taxon -> the truth taxon with most of its bp
            bp = defaultdict(lambda: defaultdict(int))
            for i in np.flatnonzero(has):
                bp[pred[i]][truth_id[i]] += int(lengths[i])
            target = {p: max(d, key=d.get) for p, d in bp.items()}
            mapped = np.array([has[i] and target[pred[i]] == truth_id[i] for i in range(len(ids))])
            key = f"{rank}{'' if floors else ' (no floors)'}"

            def share(mask, hit):
                total = lengths[mask].sum()
                return round(float(lengths[mask & hit].sum() / total), 4) if total else None

            accuracy[key] = {"by name": share(has, by_name), "mapped": share(has, mapped),
                             "labelled bp": int(lengths[has].sum())}  # fmt: skip
            accuracy[key]["by length (name / mapped)"] = {
                name: [share(has & (lbin == b), by_name), share(has & (lbin == b), mapped)]
                for b, name in enumerate(lnames)
            }
            labelled_bp = max(int(lengths[has].sum()), 1)
            accuracy[key]["by score (name / mapped / bp share)"] = {
                name: [share(has & (sbin == b), by_name), share(has & (sbin == b), mapped),
                       round(float(lengths[has & (sbin == b)].sum() / labelled_bp), 4)]
                for b, name in enumerate(snames)
            }  # fmt: skip
    out["accuracy_bp"] = accuracy

    # 3. Genome consistency under M.
    models = model_labels(run, calls, graphs)
    lab_m = models["M"][0]
    copy_of = np.array(
        [
            f"{sample_of(c, d51.SEPARATOR)}|{g}" if k else ""
            for c, g, k in zip(ids, genome, known, strict=True)
        ]
    )
    per_copy = defaultdict(lambda: defaultdict(int))
    for i in np.flatnonzero(known & (lab_m >= 0)):
        per_copy[copy_of[i]][int(lab_m[i])] += int(lengths[i])
    majority = [(max(d.values()), sum(d.values())) for d in per_copy.values()]
    top, total = np.array(majority).T if majority else (np.zeros(1), np.ones(1))
    out["genome_consistency_M"] = {
        "copies": len(majority),
        "bp_weighted_majority_share": round(float(top.sum() / total.sum()), 4),
        "copies_below_90pct": int(np.sum(top < 0.9 * total)),
        "copies_with_one_label": int(np.sum(top == total)),
    }

    # 4. Graph cuts.
    u = np.concatenate([idx[lu] for idx, lu, _, _ in graphs])
    v = np.concatenate([idx[lv] for idx, _, lv, _ in graphs])
    species = np.array(
        [taxa[g]["species_taxid"] if k else "" for g, k in zip(genome, known, strict=True)]
    )
    both = known[u] & known[v]
    same_genome = both & (genome[u] == genome[v])
    same_species = both & ~same_genome & (species[u] == species[v])
    diff_species = both & (species[u] != species[v])
    oracle = hr.contig_labels(SITE, run, truth)
    sets = {**models, "oracle S": [oracle["S"]], "oracle S2k": [oracle["S2k"]]}
    cuts = {
        "edges": int(len(u)),
        "within genome": int(same_genome.sum()),
        "between strains": int(same_species.sum()),
        "between species": int(diff_species.sum()),
    }
    for name, labs in sets.items():
        cut = np.zeros(len(u), dtype=bool)
        for lab in labs:
            cut |= (lab[u] >= 0) & (lab[v] >= 0) & (lab[u] != lab[v])
        n = int(cut.sum())
        cuts[name] = {
            "cut": n,
            "within genome (harmful)": round(float((cut & same_genome).sum() / max(n, 1)), 4),
            "between strains": round(float((cut & same_species).sum() / max(n, 1)), 4),
            "between species": round(float((cut & diff_species).sum() / max(n, 1)), 4),
            "within-genome edges cut": round(float((cut & same_genome).sum()
                                                    / same_genome.sum()), 5),
            "between-species edges cut": round(float((cut & diff_species).sum()
                                                      / diff_species.sum()), 4),
        }  # fmt: skip
    out["graph_cuts"] = cuts

    # 5. Score over species-labelled bp (no floors).
    sp = np.array([bool(calls[c].taxa.get("species")) for c in ids])
    w = lengths[sp].astype(float)
    order = np.argsort(scores[sp])
    cum = np.cumsum(w[order]) / w.sum()
    out["species_score_bp_quantiles"] = {
        q: round(float(scores[sp][order][np.searchsorted(cum, q)]), 3)
        for q in (0.1, 0.25, 0.5, 0.75, 0.9)
    }
    out["species_bp_score_at_least"] = {
        t: round(float(w[scores[sp] >= t].sum() / w.sum()), 4) for t in (0.3, 0.5, 0.7, 0.9, 0.95)
    }

    print(json.dumps(out, indent=1))
    (HERE / f"quality-{SITE}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
