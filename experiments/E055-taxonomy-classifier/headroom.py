"""E055: E054's label uses with a real classifier's labels (Metabuli, GTDB R226) on Skin.

Truth is used here only to score bins and class losses, on a dev site. The labels
come from Metabuli's classification (`labels.py`), never from the truth.

From E053's logged Skin run (label `E053`, the D032 default), with E054's code
(`experiments/E054-taxonomy-headroom/headroom.py`):
1. Base: offline DAS Tool on the run's pool must give exactly its bins; D032's missed
   genome-sample pairs are classed as in E051 and E054.
2. Each sample's kNN graph is rebuilt; without labels the Leiden grid must give
   exactly the run's labels.
3. Label models (the note): `M`, `M2k`, `MG2k`, `MP` (kNN propagation of `M2k`),
   `MH2k` (hierarchical: an edge is cut if its contigs differ at any rank both carry)
   and `M2k-raw` (no precision floors).
4. Per model, (a): kNN edges between conflicting labels dropped, v0's Leiden grid,
   pool and long-contig groups rebuilt. For the flat models also (b) split, (d) label
   candidates and *all* ((a)'s pool split, plus (d), plus v0's pool).
Every pool goes through v0's DAS Tool per sample and the harness's evaluator.

Usage: pixi run python experiments/E055-taxonomy-classifier/headroom.py
       [--phase prep|leiden|all] [--threads 8] [--workers 4]
`prep` builds and caches the graphs and the reproduction grid (no labels needed);
`leiden` also every label model's grid; `all` reuses what is cached. On the VM,
`leiden` runs first in its own process, then `all` (E054's split of the two).
Inputs: data/cami2-skin/metabuli-gtdb226-classifications.tsv.gz (the VM job's output).
Output: headroom-cami2-skin.json next to this script; graphs in scratch/E054/ (or
$E054_CACHE), Leiden labels in scratch/E055/ (or $E055_CACHE).
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import multiprocessing
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from binbench.datasets import data_root, load_registry
from binbench.truth import load_truth
from binner.io import read_bins

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SITE = "cami2-skin"
CLASSIFICATIONS = Path(
    os.environ.get("E055_CLASSIFICATIONS")
    or data_root() / SITE / "metabuli-gtdb226-classifications.tsv.gz"
)  # the environment variable is for tests only
GRAPH_MODELS = ("M", "M2k", "MG2k", "MP", "MH2k", "M2k-raw")
FLAT_MODELS = ("M", "M2k", "MG2k", "MP")


def _load(name: str, path: Path):
    """Load an experiment module and register it, so spawn workers can unpickle from it."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


hr = _load("e054_headroom", ROOT / "experiments" / "E054-taxonomy-headroom" / "headroom.py")
labels = _load("e055_labels", HERE / "labels.py")
d51 = hr.d51


def conflicts(graphs, labs: list[np.ndarray]):
    """Each sample's graph without edges whose contigs carry different labels at any rank."""
    out = []
    for idx, lu, lv, ld in graphs:
        cut = np.zeros(len(lu), dtype=bool)
        for lab in labs:
            a, b = lab[idx[lu]], lab[idx[lv]]
            cut |= (a >= 0) & (b >= 0) & (a != b)
        out.append((idx, lu[~cut], lv[~cut], ld[~cut]))
    return out


def model_labels(run, calls, graphs) -> dict[str, list[np.ndarray]]:
    """Label model -> its label arrays (one per rank for `MH2k`, else one)."""
    base = labels.label_models(run.lengths, run.ids, calls)
    out = {m: [base[m]] for m in ("M", "M2k", "MG2k", "M2k-raw")}
    out["MH2k"] = [base[f"MH2k/{rank}"] for rank in labels.RANKS]
    out["MP"] = [labels.propagate(graphs, base["M2k"])]
    return out


def leiden_cached(run, graphs, table, labs, model: str, threads: int) -> np.ndarray:
    """v0's Leiden grid on the graphs without conflicting edges, cached per model.

    On Linux the grid's workers are forked, as in E054's VM job: spawned workers
    started from an experiment script hung there (E054); fork workers did not.
    """
    folder = Path(os.environ.get("E055_CACHE", ROOT / "scratch" / "E055"))
    path = folder / f"{run.record['run_id']}-labels-{model}.npy"
    if path.exists():
        return np.load(path)
    if multiprocessing.get_all_start_methods()[0] == "fork":  # Linux; macOS keeps spawn
        import binner.graph

        binner.graph.multiprocessing = hr._ForkContext
    t0 = time.perf_counter()
    kept = graphs if labs is None else conflicts(graphs, labs)
    out = hr.leiden_labels(run, kept, table, None, threads)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, out)
    print(f"  {model} Leiden grid: {time.perf_counter() - t0:.0f} s", flush=True)
    return out


def graphs_cached(ds, run, threads: int):
    path = hr.cache_path(run, "graphs")
    if path.exists():
        return hr.load_graphs(path, run)
    graphs = hr.sample_graphs(ds, run, threads)
    hr.save_graphs(path, graphs)
    return graphs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--phase", choices=("prep", "leiden", "all"), default="all",
        help="prep: graphs and the reproduction grid; leiden: also every model's grid; "
        "all: everything (cached grids are reused)",
    )  # fmt: skip
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--workers", type=int, default=4, help="parallel DAS Tool selections")
    args = parser.parse_args()
    t_start = time.perf_counter()
    ds = load_registry()[SITE]
    run = d51.Run(d51.latest(SITE, "E053"))
    graphs = graphs_cached(ds, run, args.threads)
    table = hr.marker_table(run)
    none = leiden_cached(run, graphs, table, None, "none", args.threads)
    if not np.array_equal(none, run.npz["labels"]):
        raise SystemExit("rebuilt Leiden labels differ from the run's")
    print("graphs cached; the rebuilt Leiden grid reproduces the run's labels", flush=True)
    if args.phase == "prep":
        return

    counts = d51.marker_counts(run)
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    calls = labels.read_classifications(CLASSIFICATIONS)
    missing = sum(c not in calls for c in run.ids)
    if missing:
        raise SystemExit(f"{missing} eligible contigs have no Metabuli call")
    models = model_labels(run, calls, graphs)
    if args.phase == "leiden":
        for model in GRAPH_MODELS:
            leiden_cached(run, graphs, table, models[model], model, args.threads)
        return

    out_path = HERE / f"headroom-{SITE}.json"
    out: dict = {"run": run.record["run_id"], "labelled": {}}
    total_bp = run.lengths.sum()
    for model, labs in models.items():
        for r, lab in enumerate(labs):
            key = model if len(labs) == 1 else f"{model}/{labels.RANKS[r]}"
            out["labelled"][key] = {
                "contigs": round(float(np.mean(lab >= 0)), 4),
                "bp": round(float(run.lengths[lab >= 0].sum() / total_bp), 4),
                "taxa": int(len(np.unique(lab[lab >= 0]))),
            }
    print(json.dumps(out["labelled"], indent=1), flush=True)

    base_pool = run.pool()
    base_bins = hr.select_many(run, {"base": base_pool}, counts, args.workers)["base"]
    if base_bins != read_bins(run.dir / "bins.tsv"):
        raise SystemExit("offline selection differs from the run's bins")
    base, base_pairs = hr.score(base_bins, truth, ds.protocol)
    out["base"] = base
    print(f"base reproduces the run: {base}", flush=True)
    taxa = defaultdict(dict)
    with open(hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == SITE:
                taxa[rec["genome_id"]] = {"species": rec["species_taxid"],
                                          "genus": rec["genus_taxid"]}  # fmt: skip
    classes, _, n_reach = hr.loss_classes(ds, run, base_pool, base_pairs, truth, split_truth,
                                          origin, taxa)  # fmt: skip
    out["loss_classes"] = {"reachable_pairs": n_reach, "selected_pairs": len(base_pairs),
                           "missed_pairs": dict(Counter(classes.values()))}  # fmt: skip

    def record(key, binning):
        numbers, pairs = hr.score(binning, truth, ds.protocol)
        gained, lost = pairs - base_pairs, base_pairs - pairs
        numbers |= {
            "gained_pairs": dict(Counter(classes.get(p, "selected?") for p in gained)),
            "lost_pairs": len(lost),
        }
        out.setdefault("uses", {})[key] = numbers
        print(f"{key}: {numbers}", flush=True)
        out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    for model in GRAPH_MODELS:
        t0 = time.perf_counter()
        labs = models[model]
        kept = conflicts(graphs, labs)
        lab_a = leiden_cached(run, graphs, table, labs, model, args.threads)
        pool_a, _ = hr.graph_pool(run, lab_a, kept, counts, has_marker, None)
        pools = {f"{model} (a) graph": pool_a}
        if model in FLAT_MODELS:
            lab = labs[0]
            candidates = hr.label_candidates(lab, run.samples, has_marker)
            pools[f"{model} (b) split"] = hr.split_pool(base_pool, lab, run.lengths)
            pools[f"{model} (d) label candidates"] = base_pool + candidates
            pools[f"{model} all"] = (hr.split_pool(pool_a, lab, run.lengths) + candidates
                                     + base_pool)  # fmt: skip
        for key, binning in hr.select_many(run, pools, counts, args.workers).items():
            record(key, binning)
        print(f"  {model}: {time.perf_counter() - t0:.0f} s", flush=True)
    out["seconds"] = round(time.perf_counter() - t_start)
    out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
