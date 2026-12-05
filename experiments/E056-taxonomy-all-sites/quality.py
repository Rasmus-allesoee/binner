"""E056: how good are Metabuli's labels on each dev site? Measured against CAMI's truth.

Truth is used here only, on dev sites. Nothing in this file feeds `src/binner`. E055's
`quality.py` measured Skin the same way; this version takes any site and leaves out the
graph cuts (the taxonomy mode cuts no edges) and the propagated model.

On the eligible contigs of the site's E053 run (D032), from its Metabuli classification
(`data/<site>/taxonomy/metabuli-gtdb226-classifications.tsv.gz`, read with E055's
`labels.py`; the precision floors as in `binner taxa`):
1. Calls: contigs with a call, duplicates in the file, prokaryote calls.
2. Coverage: the share of bp with a taxon at family, genus and species, by contig length.
3. Accuracy against CAMI's NCBI taxonomy (`data/cami2-taxonomy/genome-taxonomy.tsv`), on
   contigs of a truth genome, by rank and length: by name (GTDB's rank prefix and letter
   suffixes dropped, case ignored) and majority-mapped (each predicted taxon mapped to the
   truth taxon holding most of its bp).
4. Genome consistency (species, floored): per genome copy (genome and sample), the bp
   share of its majority label; the copies below 90% and their truth species.
5. Metabuli's score over species-labelled bp (reference overlap).

Usage: pixi run python experiments/E056-taxonomy-all-sites/quality.py SITE [SITE ...]
Output: quality-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from binbench.datasets import data_root, load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth, sample_of

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TAXONOMY = data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv"
LENGTH_BINS = (1000, 2000, 5000, 10_000, 50_000)
SCORE_THRESHOLDS = (0.3, 0.5, 0.7, 0.9, 0.95)


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


labels = _load("e055_labels", ROOT / "experiments" / "E055-taxonomy-classifier" / "labels.py")
d51 = _load("e051_diagnostics", ROOT / "experiments" / "E051-multisplit" / "diagnostics.py")


def norm(name: str) -> str:
    name = re.sub(r"^[a-z]__", "", name)
    name = re.sub(r"_[A-Z]+(?=\s|$)", "", name)
    return name.strip().lower()


def length_bin_names() -> list[str]:
    kb = [b // 1000 for b in LENGTH_BINS]
    return [f"{lo}-{kb[i + 1]} kb" if i + 1 < len(kb) else f">={lo} kb" for i, lo in enumerate(kb)]


def duplicates(path: Path) -> int:
    seen, dup = set(), 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                name = line.split("\t", 2)[1]
                dup += name in seen
                seen.add(name)
    return dup


def site_quality(site: str) -> dict:
    ds = load_registry()[site]
    run = d51.Run(d51.latest(site, "E053"))
    path = data_root() / site / "taxonomy" / "metabuli-gtdb226-classifications.tsv.gz"
    calls = labels.read_classifications(path)
    truth = load_truth(ds.path("truth"))
    ids, lengths = run.ids, run.lengths.astype(np.int64)
    taxa = {}
    with open(TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == site:
                taxa[rec["genome_id"]] = rec
    genome = np.array([truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    known = genome != UNKNOWN_GENOME
    total = lengths.sum()
    out: dict = {"site": site, "run": run.record["run_id"], "contigs": len(ids),
                 "bp": int(total)}  # fmt: skip

    # 1. Calls.
    missing = sum(c not in calls for c in ids)
    classified = np.array([c in calls and calls[c].classified for c in ids])
    prok = np.array([c in calls and bool(calls[c].taxa) for c in ids])
    out["calls"] = {
        "missing": int(missing),
        "duplicate_rows": duplicates(path),
        "classified_bp": round(float(lengths[classified].sum() / total), 4),
        "prokaryote_bp": round(float(lengths[prok].sum() / total), 4),
    }
    floored = [labels.floored(calls[c]) if c in calls else {} for c in ids]

    # 2. Coverage.
    lbin = np.searchsorted(np.asarray(LENGTH_BINS), lengths, side="right") - 1
    lnames = length_bin_names()
    coverage = {}
    for rank in labels.RANKS:
        has = np.array([bool(f.get(rank)) for f in floored])
        coverage[rank] = {"all": round(float(lengths[has].sum() / total), 4)} | {
            name: round(float(lengths[(lbin == b) & has].sum() / lengths[lbin == b].sum()), 4)
            for b, name in enumerate(lnames)
        }
    out["coverage_bp"] = coverage

    # 3. Accuracy.
    accuracy = {}
    for rank in labels.RANKS:
        pred = [f.get(rank) for f in floored]
        has = np.array([p is not None for p in pred]) & known
        truth_name = [taxa[g][rank] if k else "" for g, k in zip(genome, known, strict=True)]
        truth_id = np.array(
            [taxa[g][f"{rank}_taxid"] if k else "" for g, k in zip(genome, known, strict=True)]
        )
        by_name = np.array(
            [bool(p) and norm(p) == norm(t) for p, t in zip(pred, truth_name, strict=True)]
        )
        bp = defaultdict(lambda: defaultdict(int))
        for i in np.flatnonzero(has):
            bp[pred[i]][truth_id[i]] += int(lengths[i])
        target = {p: max(d, key=d.get) for p, d in bp.items()}
        mapped = np.array(
            [bool(has[i]) and target[pred[i]] == truth_id[i] for i in range(len(ids))]
        )

        def share(mask, hit):
            denominator = lengths[mask].sum()
            return round(float(lengths[mask & hit].sum() / denominator), 4) if denominator else None

        accuracy[rank] = {
            "by name": share(has, by_name),
            "mapped": share(has, mapped),
            "by length (name / mapped)": {
                name: [share(has & (lbin == b), by_name), share(has & (lbin == b), mapped)]
                for b, name in enumerate(lnames)
            },
        }
    out["accuracy_bp"] = accuracy

    # 4. Genome consistency (species, floored).
    sp_names = [f.get("species") for f in floored]
    per_copy = defaultdict(lambda: defaultdict(int))
    copy_genome = {}
    for i in np.flatnonzero(known):
        if sp_names[i]:
            key = f"{sample_of(ids[i], d51.SEPARATOR)}|{genome[i]}"
            per_copy[key][sp_names[i]] += int(lengths[i])
            copy_genome[key] = genome[i]
    shares = {k: (max(d.values()), sum(d.values())) for k, d in per_copy.items()}
    top = np.array([t for t, _ in shares.values()], dtype=float)
    tot = np.array([s for _, s in shares.values()], dtype=float)
    split = [k for k, (t, s) in shares.items() if t < 0.9 * s]
    out["genome_consistency_species"] = {
        "copies": len(shares),
        "bp_weighted_majority_share": round(float(top.sum() / tot.sum()), 4),
        "copies_below_90pct": len(split),
        "copies_with_one_label": int(np.sum(top == tot)),
        "split_copies_by_truth_species": dict(
            Counter(taxa[copy_genome[k]]["species"] for k in split).most_common(12)
        ),
        "split_copies_top_labels": {
            k: sorted(per_copy[k].items(), key=lambda kv: -kv[1])[:4]
            for k in sorted(split, key=lambda k: -shares[k][1])[:8]
        },
    }

    # 5. Score over species-labelled bp (no floors).
    scores = np.array([calls[c].score if c in calls else 0.0 for c in ids])
    sp = np.array([c in calls and bool(calls[c].taxa.get("species")) for c in ids])
    w = lengths[sp].astype(float)
    order = np.argsort(scores[sp])
    cum = np.cumsum(w[order]) / w.sum()
    out["species_score_bp_quantiles"] = {
        q: round(float(scores[sp][order][np.searchsorted(cum, q)]), 3)
        for q in (0.1, 0.25, 0.5, 0.75, 0.9)
    }
    out["species_bp_score_at_least"] = {
        t: round(float(w[scores[sp] >= t].sum() / w.sum()), 4) for t in SCORE_THRESHOLDS
    }
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("sites", nargs="+")
    args = parser.parse_args()
    for site in args.sites:
        out = site_quality(site)
        print(json.dumps(out, indent=1), flush=True)
        (HERE / f"quality-{site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
