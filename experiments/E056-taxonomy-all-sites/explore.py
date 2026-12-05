"""E056, exploratory: more label candidates beside the taxonomy mode's, offline, per site.

Truth is used here only to score bins and class gains, on dev sites. The labels come
from each site's taxa file (Metabuli with GTDB R226, `binner taxa --metabuli`), read
with `binner.taxonomy`, never from the truth. Nothing here is part of E056's decision.

On the site's logged D032 run (label `E053`), with E054's code
(`experiments/E054-taxonomy-headroom/headroom.py`):
1. Base: offline DAS Tool on the run's pool must give exactly its bins; its missed
   genome-sample pairs are classed as in E051 and E054.
2. The mode: base plus `binner.taxonomy.taxon_candidates` on the species labels. Where
   the site's logged reference-assisted run exists (E056-taxa, or E055-taxa on Skin),
   the offline bins must equal that run's.
3. Each variant adds candidates to the mode's pool (the note defines them):
   - `+genus`: one candidate per genus and sample, with a marker gene;
   - `+clusters by species`: every candidate of the run's pool whose contigs carry two
     or more species, split by species (unlabelled contigs go with the part holding
     most labelled bp; E054's split (b)), the parts added beside it;
   - `+species by clusters`: every species candidate split by each Leiden run's
     clusters; parts with a marker gene, other than the whole candidate, counted once;
   - `+species groups`: species candidates after merging GTDB's split species (the
     letter suffix dropped: `Haemophilus influenzae_I` -> `Haemophilus influenzae`),
     where they differ from the species candidates;
   - `+all`: all four.
Every pool goes through v0's DAS Tool per sample and the harness's evaluator.

Usage: pixi run python experiments/E056-taxonomy-all-sites/explore.py SITE [--workers 6]
Inputs: the site's E053 run folder, marker cache and truth; its taxa file (the card's
`taxonomy`). Output: explore-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.runlog import read_runs
from binbench.truth import load_truth
from binner.io import read_bins
from binner.taxonomy import read_taxa, taxon_candidates

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LOGGED_MODE = {"cami2-skin": "E055-taxa"}  # other sites: E056-taxa


def _load(name: str, path: Path):
    """Load an experiment module and register it, so spawn workers can unpickle from it."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


hr = _load("e054_headroom", ROOT / "experiments" / "E054-taxonomy-headroom" / "headroom.py")
d51 = hr.d51


def species_groups(path: Path, ids) -> np.ndarray:
    """Species labels after dropping GTDB's letter suffixes, numbered in contig order."""
    wanted = set(ids)
    name_of = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        column = fh.readline().rstrip("\n").split("\t").index("species")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in wanted and column < len(f) and f[column]:
                name_of[f[0]] = re.sub(r"_[A-Z]+(?=\s|$)", "", f[column])
    out = np.full(len(ids), -1, dtype=np.int64)
    number: dict[str, int] = {}
    for i, contig in enumerate(ids):
        if contig in name_of:
            out[i] = number.setdefault(name_of[contig], len(number))
    return out


def renamed(candidates, prefix: str):
    return [(prefix + name[1:], members) for name, members in candidates]


def clusters_by_species(base_pool, species, lengths, has_marker):
    """The parts of E054's split (b), only for candidates it splits; with a marker gene."""
    parts = [(n, m) for n, m in hr.split_pool(base_pool, species, lengths) if "/" in n]
    return [(n, m) for n, m in parts if has_marker[m].any()]


def species_by_clusters(species_cands, leiden, has_marker):
    """Each species candidate split by each Leiden run's clusters; distinct marker parts."""
    out, seen = [], set()
    for name, members in species_cands:
        for r, row in enumerate(leiden):
            found = row[members]
            if np.all(found == found[0]):
                continue
            order = np.argsort(found, kind="stable")
            bounds = np.flatnonzero(np.diff(found[order])) + 1
            for part in np.split(order, bounds):
                sub = np.sort(members[part])
                key = sub.tobytes()
                if key in seen or not has_marker[sub].any():
                    continue
                seen.add(key)
                out.append((f"X{name[1:]}.r{r}.{found[part[0]]}", sub))
    return out


def differing(cands, reference):
    """Candidates whose contig set no reference candidate has."""
    known = {np.sort(m).tobytes() for _, m in reference}
    return [(n, m) for n, m in cands if np.sort(m).tobytes() not in known]


def logged_mode_run(site: str):
    label = LOGGED_MODE.get(site, "E056-taxa")
    runs = [r for r in read_runs() if r["dataset"] == site and r.get("label") == label]
    return runs[-1] if runs else None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("--workers", type=int, default=6, help="parallel DAS Tool selections")
    args = parser.parse_args()
    t_start = time.perf_counter()
    ds = load_registry()[args.site]
    run = d51.Run(d51.latest(args.site, "E053"))
    counts = d51.marker_counts(run)
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    taxa_path = ds.path("taxonomy")
    ids, lengths, samples = run.ids, run.lengths, run.samples
    out_path = HERE / f"explore-{args.site}.json"
    out: dict = {"run": run.record["run_id"], "taxa": str(taxa_path.name)}

    species = read_taxa(taxa_path, ids, "species")
    genus = read_taxa(taxa_path, ids, "genus")
    groups = species_groups(taxa_path, ids)
    out["labels"] = {
        name: {"bp": round(float(lengths[lab >= 0].sum() / lengths.sum()), 4),
               "taxa": int(len(np.unique(lab[lab >= 0])))}
        for name, lab in (("species", species), ("genus", genus), ("species groups", groups))
    }  # fmt: skip

    base_pool = run.pool()
    base_bins = hr.select_many(run, {"base": base_pool}, counts, args.workers)["base"]
    if base_bins != read_bins(run.dir / "bins.tsv"):
        raise SystemExit(f"{args.site}: offline selection differs from the run's bins")
    base, base_pairs = hr.score(base_bins, truth, ds.protocol)
    out["base"] = base
    print(f"{args.site}: base reproduces the run: {base}", flush=True)
    taxa = defaultdict(dict)
    species_name = {}  # truth species of each genome, to name gained and lost pairs
    with open(hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == args.site:
                taxa[rec["genome_id"]] = {"species": rec["species_taxid"],
                                          "genus": rec["genus_taxid"]}  # fmt: skip
                species_name[rec["genome_id"]] = rec["species"]

    def named(pairs) -> dict[str, int]:
        found = Counter(species_name.get(g.split("|")[-1], "?") for _, g in pairs)
        return dict(found.most_common())

    classes, _, n_reach = hr.loss_classes(ds, run, base_pool, base_pairs, truth, split_truth,
                                          origin, taxa)  # fmt: skip
    out["loss_classes"] = {"reachable_pairs": n_reach, "selected_pairs": len(base_pairs),
                           "missed_pairs": dict(Counter(classes.values()))}  # fmt: skip

    species_cands = taxon_candidates(species, samples, has_marker)
    mode_pool = base_pool + species_cands
    extra = {
        "+genus": renamed(taxon_candidates(genus, samples, has_marker), "TG"),
        "+clusters by species": clusters_by_species(base_pool, species, lengths, has_marker),
        "+species by clusters": species_by_clusters(species_cands, run.npz["labels"], has_marker),
        "+species groups": differing(
            renamed(taxon_candidates(groups, samples, has_marker), "TS"), species_cands
        ),
    }
    extra["+all"] = [c for key in list(extra) for c in extra[key]]
    out["candidates"] = {"species": len(species_cands), **{k: len(v) for k, v in extra.items()}}
    print(json.dumps(out["labels"] | {"candidates": out["candidates"]}), flush=True)
    pools = {"mode": mode_pool, **{k: mode_pool + v for k, v in extra.items()}}

    t0 = time.perf_counter()
    binnings = hr.select_many(run, pools, counts, args.workers)
    out["select_seconds"] = round(time.perf_counter() - t0)
    logged = logged_mode_run(args.site)
    if logged is not None:
        logged_bins = read_bins(ROOT / "runs" / logged["run_id"] / "binner" / "bins.tsv")
        if binnings["mode"] != logged_bins:
            raise SystemExit(f"{args.site}: the offline mode differs from {logged['run_id']}")
        out["mode_reproduces"] = logged["run_id"]
        print(f"the offline mode reproduces {logged['run_id']}", flush=True)
    mode_pairs = None
    for key, binning in binnings.items():
        numbers, pairs = hr.score(binning, truth, ds.protocol)
        if key == "mode":
            mode_pairs = pairs
        numbers |= {
            "gained_pairs": dict(Counter(classes.get(p, "selected?") for p in pairs - base_pairs)),
            "lost_pairs": len(base_pairs - pairs),
        }
        if key != "mode":
            numbers |= {"vs mode": {"gained": len(pairs - mode_pairs),
                                    "lost": len(mode_pairs - pairs),
                                    "gained species": named(pairs - mode_pairs),
                                    "lost species": named(mode_pairs - pairs)}}  # fmt: skip
        out.setdefault("pools", {})[key] = numbers
        print(f"{key}: {numbers}", flush=True)
    out["seconds"] = round(time.perf_counter() - t_start)
    out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
