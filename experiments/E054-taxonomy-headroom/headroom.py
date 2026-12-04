"""E054: what perfect (and degraded) taxonomic labels would add to v0, on E053's dev runs.

Truth and labels are used here, on dev sites only. Nothing in this file feeds
`src/binner`.

For one multi-split dev site, from E053's logged run (label `E053`, the D032
default):
1. Labels: each eligible contig gets its genome's species or genus
   (`data/cami2-taxonomy/genome-taxonomy.tsv`, from `taxonomy.py`) under five
   label models: `S`, `S2k`, `S5k` (species on contigs >= 1, 2, 5 kb), `G`,
   `G2k` (genus on contigs >= 1, 2 kb) and `N` (the genome's own NCBI taxid, every
   contig). Contigs of no genome stay unlabelled.
2. Base: offline DAS Tool on the run's pool must give exactly its bins. The
   reachable genome-sample pairs that base does not select are classed as in
   E051 (twin, contaminated, short-contig, long-contig, mid-contig) or "in
   pool, not selected".
3. Cheap label uses on the run's pool, every model: (b) mixed candidates split
   by label; (c) long-contig groups that also refuse two labels, added; (d) one
   candidate per label and sample, added.
4. With `--graph`: each sample's kNN graph is rebuilt (reproduction check:
   without labels, the Leiden grid must give exactly the run's labels), then
   for the models in GRAPH_MODELS (a) edges between different labels are
   dropped and v0's grid, pool and groups rebuilt; and *all*: (a)'s pool with
   (b), (c), (d) applied, plus the run's pool.
Every pool goes through v0's DAS Tool per sample (in parallel with
`--workers`, spawn start method) and the harness's evaluator.

Usage: pixi run python experiments/E054-taxonomy-headroom/headroom.py SITE
[--graph] [--threads 8] [--workers 1] [--phase all|leiden|select]
On the VM, `--phase leiden` (graphs and Leiden labels, saved under scratch/E054/)
runs first in its own process, then `--graph --phase select`.
Output: headroom-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import multiprocessing
import os
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import sparse

from binbench.datasets import cache_dir, data_root, load_registry, refs_dir
from binbench.metrics import evaluate_universes, summary
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.graph import knn, knn_edges, leiden_grid
from binner.groups import long_contig_groups
from binner.io import read_bins, read_depth, read_fasta
from binner.markers import PANELS, MarkerTable, _read_cache, load_panel, reference_path
from binner.multisplit import pool_by_sample, same_sample_edges, stack_labels
from binner.pipeline import candidate_pool, v0_features
from binner.select import dastool

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TAXONOMY = data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv"  # from taxonomy.py
_spec = importlib.util.spec_from_file_location(
    "e051_diagnostics", ROOT / "experiments" / "E051-multisplit" / "diagnostics.py"
)
d51 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(d51)

MODELS = {  # name -> (rank, minimum contig length that gets a label)
    "S": ("species", 0),
    "S2k": ("species", 2000),
    "S5k": ("species", 5000),
    "G": ("genus", 0),
    "G2k": ("genus", 2000),
    "N": ("taxid", 0),  # the genome's own NCBI taxid (often a strain): reference-overlap leak
}
GRAPH_MODELS = ("S", "S2k", "G2k", "N")
CLASSES = ("in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
           "long-contig")  # fmt: skip


# --- labels -----------------------------------------------------------------------------


def contig_labels(site: str, run, truth) -> dict[str, np.ndarray]:
    """Per label model, an int64 label per eligible contig (-1: unlabelled)."""
    rows = {}
    with open(TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == site:
                rows[rec["genome_id"]] = rec
    genome = [truth.contig_genome.get(c, UNKNOWN_GENOME) for c in run.ids]
    out = {}
    for model, (rank, floor) in MODELS.items():
        column = "taxid" if rank == "taxid" else f"{rank}_taxid"
        lab = np.array(
            [int(rows[g][column] or -1) if g != UNKNOWN_GENOME else -1 for g in genome],
            dtype=np.int64,
        )
        lab[run.lengths < floor] = -1
        out[model] = lab
    return out


# --- label uses -------------------------------------------------------------------------


def split_pool(pool, lab: np.ndarray, lengths: np.ndarray) -> list[tuple[str, np.ndarray]]:
    """(b) Every candidate whose labelled contigs carry two or more labels, split by label.

    Unlabelled contigs go with the part that holds most labelled bp.
    """
    out = []
    for name, members in pool:
        found = lab[members]
        known = found >= 0
        if not known.any():
            out.append((name, members))
            continue
        labels = np.unique(found[known])
        if len(labels) == 1:
            out.append((name, members))
            continue
        bp = np.bincount(np.searchsorted(labels, found[known]), weights=lengths[members][known])
        major = labels[int(np.argmax(bp))]
        for value in labels:
            keep = (found == value) | (~known if value == major else False)
            out.append((f"{name}/{value}", members[keep]))
    return out


def label_groups(lengths, counts, u, v, d, min_bp, max_duplicated, lab, prefix):
    """(c) `binner.groups.long_contig_groups`, but a join must also not join two labels."""
    lengths = np.asarray(lengths)
    long = lengths >= min_bp
    keep = long[u] & long[v]
    a, b, d = np.minimum(u, v)[keep], np.maximum(u, v)[keep], d[keep]
    order = np.lexsort((b, a, d))
    counts = sparse.csr_matrix(counts)
    root, families, duplicated, members, label = {}, {}, {}, {}, {}

    def find(i: int) -> int:
        if i not in root:
            root[i] = i
            found = counts.indices[counts.indptr[i] : counts.indptr[i + 1]].tolist()
            families[i] = dict.fromkeys(found, 1)
            duplicated[i] = 0
            members[i] = [i]
            label[i] = int(lab[i])
            return i
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i

    groups = []
    for t in order:
        x, y = find(int(a[t])), find(int(b[t]))
        if x == y or (label[x] >= 0 and label[y] >= 0 and label[x] != label[y]):
            continue
        small, big = sorted((families[x], families[y]), key=len)
        both = new = 0
        for family, count in small.items():
            other = big.get(family, 0)
            both += count >= 2 and other >= 2
            new += count == 1 and other == 1
        merged = duplicated[x] + duplicated[y] - both + new
        if merged > max_duplicated:
            continue
        x, y = min(x, y), max(x, y)
        root[y] = x
        for family, count in families.pop(y).items():
            families[x][family] = families[x].get(family, 0) + count
        duplicated[x] = merged
        del duplicated[y]
        members[x] += members.pop(y)
        label[x] = max(label[x], label.pop(y))
        groups.append((f"{prefix}.{len(groups)}", np.array(sorted(members[x]), dtype=np.int64)))
    return groups


def label_candidates(lab: np.ndarray, samples: np.ndarray, has_marker: np.ndarray):
    """(d) Per sample, all contigs of one label (with a marker gene among them)."""
    out = []
    known = np.flatnonzero(lab >= 0)
    key = samples[known].astype(np.int64) * (int(lab.max()) + 1) + lab[known]
    order = np.argsort(key, kind="stable")
    bounds = np.flatnonzero(np.diff(key[order])) + 1
    for part in np.split(order, bounds):
        members = known[part]
        if has_marker[members].any():
            out.append((f"T{samples[members[0]]}.{lab[members[0]]}", members))
    return out


# --- selection and scoring --------------------------------------------------------------


def _select_part(args) -> list[np.ndarray]:
    part, counts, lengths, params, min_bin_bp = args
    chosen, _ = dastool(part, counts, lengths, params)
    return [c.contigs for c in chosen if c.size >= min_bin_bp]


def select_many(run, pools: dict, counts, workers: int) -> dict[str, dict[str, str]]:
    """DAS Tool per sample on each pool; returns variant -> binning (contig -> bin).

    Workers use the spawn start method, as the Leiden grid's do: in E054's first VM
    job a fork pool followed by the grid's spawn pool left a Leiden worker unable to
    open its semaphore, and the job hung.
    """
    n_samples = len(run.sample_names)
    parts = {k: pool_by_sample(p, run.samples, n_samples) for k, p in pools.items()}
    keys = [(k, s) for k in pools for s in range(n_samples)]
    params, floor = run.params(), run.config.min_bin_bp
    tasks = ((parts[k][s], counts, run.lengths, params, floor) for k, s in keys)
    if workers > 1:
        ctx = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            results = dict(zip(keys, ex.map(_select_part, tasks), strict=True))
    else:
        results = dict(zip(keys, map(_select_part, tasks), strict=True))
    out = {}
    for variant in pools:
        binning, k = {}, 0
        for s in range(n_samples):
            for contigs in results[(variant, s)]:
                k += 1
                for i in contigs:
                    binning[run.ids[i]] = f"bin_{k:05d}"
        out[variant] = binning
    return out


def score(binning, truth, protocol) -> tuple[dict, set]:
    head, second = evaluate_universes(
        binning, truth, min_bin_bp=protocol["min_bin_bp"], split_separator=d51.SEPARATOR,
        min_contig_bp=protocol.get("min_contig_bp", 0),
        secondary_min_contig_bp=protocol.get("secondary_min_contig_bp"),
    )  # fmt: skip
    h, s = summary(head), summary(second)
    numbers = {
        "nc": h["nc"], "nc_2kb": s["nc"], "pairs": h["nc_genome_sample_pairs"],
        "frag": h["nc_fragment_required"], "multi": h["nc_multi_contig"], "mq": h["mq"],
        "purity": round(h["bp_weighted_purity"], 4), "assigned": round(h["assigned_fraction"], 4),
        "bins": len(set(binning.values())),
    }  # fmt: skip
    return numbers, set(d51.nc_pairs(head))


# --- loss classes -----------------------------------------------------------------------


def loss_classes(ds, run, pool, selected: set, truth, split_truth, origin, taxa) -> tuple:
    """Class of every reachable pair the base does not select (E051's classes)."""
    min_bin_bp = ds.protocol["min_bin_bp"]
    nc, best = d51.candidate_table(run, pool, split_truth, origin, min_bin_bp)
    in_pool = {p for _, p, _ in nc}
    reach = d51.reachable_pairs(run, split_truth, origin, min_bin_bp)
    missed = {p: m for p, m in reach.items() if p not in selected}
    together = {p for p in missed if p not in in_pool and best[p]["cover"] > d51.NC_COMPLETENESS}
    partners = {(p[0], best[p].get("mixed_with")) for p in together}
    profiles = d51.tnf_profiles(ds, run, split_truth, origin, together | partners)
    classes, twin_same = {}, Counter()
    for p, median in missed.items():
        if p in in_pool:
            classes[p] = "in pool, not selected"
        elif p in together:
            other = (p[0], best[p].get("mixed_with"))
            twin = False
            if p in profiles and other in profiles:
                distance = float(np.linalg.norm(profiles[p][0] - profiles[other][0]))
                twin = distance < d51.TWIN_FRACTION * profiles[p][1]
            classes[p] = "twin" if twin else "contaminated"
            for rank in ("species", "genus"):
                if other[1] not in taxa:
                    twin_same[(classes[p], rank, "no genome")] += 1
                    continue
                same = taxa[p[1]][rank] == taxa[other[1]][rank]
                twin_same[(classes[p], rank, "same" if same else "different")] += 1
        elif median >= d51.LONG_MEDIAN:
            classes[p] = "long-contig"
        elif median < d51.SHORT_MEDIAN:
            classes[p] = "short-contig"
        else:
            classes[p] = "mid-contig"
    return classes, twin_same, len(reach)


def genome_class(classes: dict, selected: set) -> dict[str, str]:
    """Each genome no selected bin recovers: the most recoverable class among its copies."""
    recovered = {g for _, g in selected}
    out: dict[str, str] = {}
    for (_, genome), cls in classes.items():
        if genome in recovered:
            continue
        if genome not in out or CLASSES.index(cls) < CLASSES.index(out[genome]):
            out[genome] = cls
    return out


# --- the graph ---------------------------------------------------------------------------


def marker_table(run) -> MarkerTable:
    key = run.record["binner_stats"]["markers"]["cache_key"]
    path = cache_dir() / f"markers-{key}.tsv"
    with open(path) as fh:
        full = fh.readline().rstrip("\n").split("key=", 1)[1]
    panel = PANELS[run.config.markers]
    loaded = load_panel(panel, reference_path(panel, refs_dir()))
    contig, family = _read_cache(path, full, run.ids, loaded.families)
    return MarkerTable(loaded.families, loaded.family_hmm_length, contig, family)


def sample_graphs(ds, run, threads: int) -> list[tuple]:
    """Per sample: contig indices and the kNN graph's edges (local indices), as v0 builds them."""
    t0 = time.perf_counter()
    index = {c: i for i, c in enumerate(run.ids)}
    seqs: list[str] = [""] * len(run.ids)
    for name, seq in read_fasta(ds.path("contigs")):
        i = index.get(name)
        if i is not None:
            seqs[i] = seq
    depth = read_depth(ds.path("depth"))
    x = v0_features(seqs, depth.rows(run.ids), run.config)
    del seqs, depth
    out = []
    for s in range(len(run.sample_names)):
        idx = np.flatnonzero(run.samples == s)
        lu, lv, ld = knn_edges(*knn(x[idx], min(run.config.knn_k, len(idx) - 1), threads=threads))
        out.append((idx, lu, lv, ld))
    print(f"  features and kNN graphs: {time.perf_counter() - t0:.0f} s", flush=True)
    return out


def filtered(graphs, lab):
    """Each sample's graph without edges between two contigs with different labels."""
    if lab is None:
        return graphs
    out = []
    for idx, lu, lv, ld in graphs:
        a, b = lab[idx[lu]], lab[idx[lv]]
        keep = ~((a >= 0) & (b >= 0) & (a != b))
        out.append((idx, lu[keep], lv[keep], ld[keep]))
    return out


def leiden_labels(run, graphs, table, lab, threads: int) -> np.ndarray:
    """v0's Leiden grid per sample on graphs without cross-label edges, stacked."""
    runs = run.config.leiden_runs()
    parts = []
    for idx, lu, lv, ld in filtered(graphs, lab):
        seeds = table.seed_contigs(within=idx)
        fixed = None
        if run.config.leiden_fix_seeds and len(seeds):
            fixed = np.zeros(len(idx), dtype=bool)
            fixed[np.searchsorted(idx, seeds)] = True
        labels = leiden_grid(len(idx), lu, lv, ld, run.lengths[idx], runs, seed=run.config.seed,
                             fixed=fixed, threads=threads)  # fmt: skip
        parts.append((idx, labels))
    return stack_labels(parts, len(runs), len(run.ids))


def graph_pool(run, labels, graphs, counts, has_marker, lab):
    """v0's pool from Leiden labels, plus its long-contig groups on the filtered graphs."""
    pool = candidate_pool(labels, has_marker, run.lengths, run.config.singleton_min_bp)
    kept = filtered(graphs, lab)
    u = np.concatenate([idx[lu] for idx, lu, _, _ in kept])
    v = np.concatenate([idx[lv] for idx, _, lv, _ in kept])
    d = np.concatenate([ld for *_, ld in kept])
    gu, gv, gd = same_sample_edges(u, v, d, run.samples)
    for t in run.config.long_groups_tolerances:
        pool += long_contig_groups(run.lengths, counts, gu, gv, gd, run.config.long_groups_min_bp,
                                   max_duplicated=t, prefix="G" if t == 0 else f"G{t}")  # fmt: skip
    return pool, (gu, gv, gd)


def save_graphs(path: Path, graphs) -> None:
    np.savez(
        path,
        u=np.concatenate([idx[lu] for idx, lu, _, _ in graphs]),
        v=np.concatenate([idx[lv] for idx, _, lv, _ in graphs]),
        d=np.concatenate([ld for *_, ld in graphs]),
    )


def load_graphs(path: Path, run) -> list[tuple]:
    z = np.load(path)
    u, v, d = z["u"], z["v"], z["d"]
    out = []
    for s in range(len(run.sample_names)):
        idx = np.flatnonzero(run.samples == s)
        m = run.samples[u] == s
        out.append((idx, np.searchsorted(idx, u[m]), np.searchsorted(idx, v[m]), d[m]))
    return out


class _ForkContext:
    """Stands in for `multiprocessing` inside `binner.graph`: fork workers for the grid.

    On the VM, the spawn workers of `leiden_grid` could not reopen their pool's
    semaphore when started from this script, and three jobs hung (E054; the
    pipeline's own spawn pools work). Fork workers ran fine on the same VM. The
    grid's results do not depend on its workers, and the reproduction check
    confirms the labels.
    """

    @staticmethod
    def get_context(_method: str):
        return multiprocessing.get_context("fork")


def leiden_phase(ds, run, labs, threads: int) -> None:
    """Graphs and Leiden labels (reproduction, then one grid per graph model), saved."""
    import binner.graph

    if multiprocessing.get_all_start_methods()[0] == "fork":  # Linux; macOS keeps spawn
        binner.graph.multiprocessing = _ForkContext
    graphs = sample_graphs(ds, run, threads)
    save_graphs(cache_path(run, "graphs"), graphs)
    table = marker_table(run)
    t0 = time.perf_counter()
    labels = leiden_labels(run, graphs, table, None, threads)
    if not np.array_equal(labels, run.npz["labels"]):
        raise SystemExit(f"{ds.id}: rebuilt Leiden labels differ from the run's")
    print(f"  reproduces the run's Leiden labels ({time.perf_counter() - t0:.0f} s)", flush=True)
    for model in GRAPH_MODELS:
        t0 = time.perf_counter()
        labels = leiden_labels(run, graphs, table, labs[model], threads)
        np.save(cache_path(run, f"labels-{model}", ".npy"), labels)
        print(f"  {model} Leiden grid: {time.perf_counter() - t0:.0f} s", flush=True)


def cache_path(run, what: str, suffix: str = ".npz") -> Path:
    """Saved graphs and Leiden labels: $E054_CACHE (the VM's data disk), else scratch/E054."""
    folder = Path(os.environ.get("E054_CACHE", ROOT / "scratch" / "E054"))
    path = folder / f"{run.record['run_id']}-{what}{suffix}"
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


# --- main --------------------------------------------------------------------------------


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("--graph", action="store_true", help="also (a) and all (Leiden reruns)")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--workers", type=int, default=1, help="parallel DAS Tool selections")
    parser.add_argument("--only-base", action="store_true", help="stop after the base check")
    parser.add_argument(
        "--phase", choices=("all", "leiden", "select"), default="all",
        help="leiden: graphs and Leiden labels only; select: reuse them (with --graph)",
    )  # fmt: skip
    args = parser.parse_args()
    t_start = time.perf_counter()
    ds = load_registry()[args.site]
    protocol = ds.protocol
    run = d51.Run(d51.latest(args.site, "E053"))
    counts = d51.marker_counts(run)
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    labs = contig_labels(args.site, run, truth)
    if args.phase == "leiden":
        leiden_phase(ds, run, labs, args.threads)
        return
    taxa = defaultdict(dict)
    with open(TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == args.site:
                taxa[rec["genome_id"]] = {
                    "species": rec["species_taxid"],
                    "genus": rec["genus_taxid"],
                }
    out_path = HERE / f"headroom-{args.site}.json"
    out: dict = {}  # each run starts afresh; the file is rewritten as results come in
    out["run"] = run.record["run_id"]
    out["labelled_bp"] = {
        m: round(float(run.lengths[lab >= 0].sum() / run.lengths.sum()), 4)
        for m, lab in labs.items()
    }

    # Base and loss classes.
    base_pool = run.pool()
    base_bins = select_many(run, {"base": base_pool}, counts, args.workers)["base"]
    if base_bins != read_bins(run.dir / "bins.tsv"):
        raise SystemExit(f"{args.site}: offline selection differs from the run's bins")
    base, base_pairs = score(base_bins, truth, protocol)
    out["base"] = base
    print(f"{args.site}: base reproduces the run: {base}", flush=True)
    if args.only_base:
        return
    classes, twin_same, n_reach = loss_classes(ds, run, base_pool, base_pairs, truth, split_truth,
                                               origin, taxa)  # fmt: skip
    out["loss_classes"] = {
        "reachable_pairs": n_reach,
        "selected_pairs": len(base_pairs),
        "missed_pairs": dict(Counter(classes.values())),
        "missed_genomes": dict(Counter(genome_class(classes, base_pairs).values())),
        "mixed_partner_taxon": {
            f"{c} / {r} / {s}": n for (c, r, s), n in sorted(twin_same.items())
        },
    }  # fmt: skip
    print(json.dumps(out["loss_classes"], indent=1), flush=True)

    def record(key, binning):
        numbers, pairs = score(binning, truth, protocol)
        gained, lost = pairs - base_pairs, base_pairs - pairs
        numbers |= {
            "gained_pairs": dict(Counter(classes.get(p, "selected?") for p in gained)),
            "lost_pairs": len(lost),
        }
        out.setdefault("uses", {})[key] = numbers
        print(f"{key}: {numbers}", flush=True)
        out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    # Cheap uses on the run's pool.
    # Long-long kNN edges: E053's cache (built from E051's SC run, whose eligible contigs
    # and features are this run's), else rebuilt with the graphs.
    edges_path = ROOT / "scratch" / "E054" / f"{args.site}-{run.record['run_id']}-long-edges.npz"
    e051 = d51.latest(args.site, "E051-sc")
    e053_path = ROOT / "scratch" / "E053" / f"{args.site}-long-edges-{e051['run_id']}.npz"
    long_edges = None
    if edges_path.exists():
        z = np.load(edges_path)
        long_edges = (z["u"], z["v"], z["d"])
    elif e053_path.exists() and d51.Run(e051).ids == run.ids:
        z = np.load(e053_path)
        long_edges = (z["u"], z["v"], z["d"])
    graphs = None
    if args.graph and args.phase == "select":
        graphs = load_graphs(cache_path(run, "graphs"), run)
    elif long_edges is None or args.graph:
        graphs = sample_graphs(ds, run, args.threads)
    if graphs is not None:
        u = np.concatenate([idx[lu] for idx, lu, _, _ in graphs])
        v = np.concatenate([idx[lv] for idx, _, lv, _ in graphs])
        d = np.concatenate([ld for *_, ld in graphs])
        long = run.lengths >= run.config.long_groups_min_bp
        keep = long[u] & long[v]
        long_edges = (u[keep], v[keep], d[keep])
        edges_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(edges_path, u=long_edges[0], v=long_edges[1], d=long_edges[2])
    min_bp = run.config.long_groups_min_bp
    for model, lab in labs.items():
        t0 = time.perf_counter()
        groups = []
        for t in run.config.long_groups_tolerances:
            groups += label_groups(run.lengths, counts, *long_edges, min_bp, t, lab, f"C{t}")
        pools = {
            f"{model} (b) split": split_pool(base_pool, lab, run.lengths),
            f"{model} (c) groups": base_pool + groups,
            f"{model} (d) label candidates": base_pool + label_candidates(lab, run.samples,
                                                                          has_marker),
        }  # fmt: skip
        for key, binning in select_many(run, pools, counts, args.workers).items():
            record(key, binning)
        print(f"  {model}: {time.perf_counter() - t0:.0f} s", flush=True)

    # (a) and all: Leiden reruns on graphs without cross-label edges (phase "all" runs
    # them here; phase "select" reads the labels phase "leiden" saved).
    if args.graph:
        if args.phase == "all":
            table = marker_table(run)
            t0 = time.perf_counter()
            labels = leiden_labels(run, graphs, table, None, args.threads)
            if not np.array_equal(labels, run.npz["labels"]):
                raise SystemExit(f"{args.site}: rebuilt Leiden labels differ from the run's")
            seconds = time.perf_counter() - t0
            print(f"  reproduces the run's Leiden labels ({seconds:.0f} s)", flush=True)
        for model in GRAPH_MODELS:
            lab = labs[model]
            t0 = time.perf_counter()
            if args.phase == "all":
                labels = leiden_labels(run, graphs, table, lab, args.threads)
            else:
                labels = np.load(cache_path(run, f"labels-{model}", ".npy"))
            pool_a, (gu, gv, gd) = graph_pool(run, labels, graphs, counts, has_marker, lab)
            groups = []
            for t in run.config.long_groups_tolerances:
                groups += label_groups(run.lengths, counts, gu, gv, gd, min_bp, t, lab, f"C{t}")
            everything = (split_pool(pool_a, lab, run.lengths) + groups
                          + label_candidates(lab, run.samples, has_marker) + base_pool)  # fmt: skip
            pools = {f"{model} (a) graph": pool_a, f"{model} all": everything}
            for key, binning in select_many(run, pools, counts, args.workers).items():
                record(key, binning)
            print(f"  {model} graph: {time.perf_counter() - t0:.0f} s", flush=True)
    out["seconds"] = round(time.perf_counter() - t_start)
    out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
