"""E054 side diagnostic: can depth separate the composition twins that taxonomy cannot?

Truth is used here, on dev sites only. Nothing in this file feeds `src/binner`.

E051 calls a missed genome copy a *twin* when the candidate that covers it best
(> 90%) mixes it with another genome whose TNF centre is within 0.25 of the
copy's own TNF spread. On Gastrointestinal, E054 finds that the twin is almost
always another strain of the same species, which species labels cannot split.

For one multi-split dev site, from E053's run (D032), for every twin and
contaminated pair that D032 misses (p, its mixing partner q in the same sample):
- TNF and depth separation: the distance between the two copies' bp-weighted
  centres divided by p's bp-weighted spread around its centre (E051's twin
  test is a TNF ratio below 0.25), in z-scored log TNF and in z-scored
  log(1 + depth) over the samples (v0's two feature blocks, unweighted);
- whether q is the same species and the same NCBI taxid as p.
For calibration, the same ratios for random pairs of different-species genome
copies in one sample.

Usage: pixi run python experiments/E054-taxonomy-headroom/twins.py SITE
Output: twins-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np

from binbench.datasets import data_root, load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.features import kmer_frequencies
from binner.io import read_depth, read_fasta

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("e054_headroom", HERE / "headroom.py")
hr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(hr)
d51 = hr.d51


def centre_spread(x: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, float]:
    centre = np.average(x, axis=0, weights=w)
    return centre, float(np.average(np.linalg.norm(x - centre, axis=1), weights=w))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    args = parser.parse_args()
    ds = load_registry()[args.site]
    run = d51.Run(d51.latest(args.site, "E053"))
    counts = d51.marker_counts(run)
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    taxa = {}
    with open(data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == args.site:
                taxa[rec["genome_id"]] = rec

    pool = run.pool()
    bins = hr.select_many(run, {"base": pool}, counts, 1)["base"]
    _, selected = hr.score(bins, truth, ds.protocol)
    min_bin_bp = ds.protocol["min_bin_bp"]
    nc, best = d51.candidate_table(run, pool, split_truth, origin, min_bin_bp)
    in_pool = {p for _, p, _ in nc}
    reach = d51.reachable_pairs(run, split_truth, origin, min_bin_bp)
    mixed = {
        p: (p[0], best[p]["mixed_with"])
        for p in reach
        if p not in selected and p not in in_pool and best[p]["cover"] > d51.NC_COMPLETENESS
        and best[p].get("mixed_with") not in (None, "unknown")
    }  # fmt: skip

    # Features: v0's TNF block (z-scored log TNF) and log depth.
    index = {c: i for i, c in enumerate(run.ids)}
    seqs: list[str] = [""] * len(run.ids)
    for name, seq in read_fasta(ds.path("contigs")):
        i = index.get(name)
        if i is not None:
            seqs[i] = seq
    tnf = standardize(np.log(kmer_frequencies(seqs, 4, 1.0)))
    del seqs
    depth = standardize(np.log1p(read_depth(ds.path("depth")).rows(run.ids)))
    key_of = np.array([split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in run.ids])
    members: dict[tuple, np.ndarray] = {}
    for key, p in origin.items():
        m = np.flatnonzero(key_of == key)
        if len(m):
            members[p] = m

    def ratios(p, q) -> dict | None:
        if p not in members or q not in members:
            return None
        out = {}
        for name, x in (("tnf", tnf), ("depth", depth)):
            cp, sp = centre_spread(x[members[p]], run.lengths[members[p]].astype(float))
            cq, _ = centre_spread(x[members[q]], run.lengths[members[q]].astype(float))
            out[name] = float(np.linalg.norm(cp - cq) / max(sp, 1e-9))
        return out

    rows = []
    for p, q in mixed.items():
        r = ratios(p, q)
        if r is None:
            continue
        tp, tq = taxa[p[1]], taxa[q[1]]
        twin = r["tnf"] < d51.TWIN_FRACTION  # E051's twin test
        rows.append({
            "pair": list(p), "partner": q[1], "tnf": round(r["tnf"], 3),
            "depth": round(r["depth"], 3), "twin_like": bool(twin),
            "same_species": tp["species_taxid"] == tq["species_taxid"],
            "same_taxid": tp["taxid"] == tq["taxid"],
        })  # fmt: skip
    rng = np.random.default_rng(0)
    by_sample: dict[str, list] = {}
    for p in reach:
        by_sample.setdefault(p[0], []).append(p)
    calib = []
    for _, ps in sorted(by_sample.items()):
        for _ in range(20):
            p, q = (ps[i] for i in rng.choice(len(ps), 2, replace=False))
            if taxa[p[1]]["species_taxid"] != taxa[q[1]]["species_taxid"]:
                r = ratios(p, q)
                if r:
                    calib.append(r)

    def share(values, cut):
        return round(float(np.mean(np.asarray(values) > cut)), 3) if values else None

    out = {"run": run.record["run_id"], "pairs": rows}
    out["summary"] = {}
    for label, group in (
        ("twin-like, same species", [r for r in rows if r["twin_like"] and r["same_species"]]),
        ("twin-like, other species", [r for r in rows if r["twin_like"] and not r["same_species"]]),
        ("not twin-like", [r for r in rows if not r["twin_like"]]),
    ):
        dep = [r["depth"] for r in group]
        out["summary"][label] = {
            "pairs": len(group),
            "same_taxid": sum(r["same_taxid"] for r in group),
            "depth_ratio_median": round(float(np.median(dep)), 3) if dep else None,
            "depth_ratio_above_1": share(dep, 1.0),
            "depth_ratio_above_2": share(dep, 2.0),
        }
    cd = [c["depth"] for c in calib]
    ct = [c["tnf"] for c in calib]
    out["summary"]["random different-species pairs"] = {
        "pairs": len(calib),
        "tnf_ratio_median": round(float(np.median(ct)), 3),
        "depth_ratio_median": round(float(np.median(cd)), 3),
        "depth_ratio_above_1": share(cd, 1.0),
        "depth_ratio_above_2": share(cd, 2.0),
    }
    print(json.dumps(out["summary"], indent=1))
    (HERE / f"twins-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
