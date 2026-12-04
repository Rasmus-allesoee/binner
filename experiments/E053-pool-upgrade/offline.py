"""E053 offline: tolerant long-contig groups and CS candidates on E051's logged dev pools.

Truth is used here, on dev sites only, after the runs. Nothing in this file
feeds `src/binner`.

For one multi-split dev site, from E051's latest SC run (`E051-sc`) and CS run
(`E051-cs`):
1. Rebuild the pipeline's features (`v0_features` on the eligible contigs, in
   the run's order) and each sample's exact kNN graph (`knn`, `knn_edges`),
   then keep the edges between two long contigs, which are all the groups use
   (cached in `scratch/E053/`).
2. Reproduction check: E050's strict rule (`binner.groups.long_contig_groups`)
   and this file's tolerant rule at t = 0 must both give exactly the run's
   `G.*` candidates. Offline DAS Tool on the run's own pool must give exactly
   the run's bins.
3. Group variants (the note's plan A): tolerant groups at t = 1, 2, 4 and at
   5% of the merged group's families, each replacing the strict groups or
   added beside them. For each: DAS Tool per sample, scored in both universes,
   and the genome-sample pairs its groups bring into the pool.
4. CS candidates (plan B), on top of `--groups` (the chosen variant): E051's CS
   pool joins the SC pool whole or as a sub-grid (32 runs at the 100th
   percentile; 8 runs at the 100th percentile and bandwidth 1.0). CS's own
   groups are E051's strict ones.

Usage: pixi run python experiments/E053-pool-upgrade/offline.py SITE [--groups VARIANT]
[--threads 8]
Output: offline-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import time
from collections.abc import Callable
from pathlib import Path

import numpy as np
from scipy import sparse

from binbench.datasets import load_registry
from binbench.metrics import evaluate_universes, summary
from binbench.truth import load_truth
from binner.graph import knn, knn_edges
from binner.groups import long_contig_groups
from binner.io import read_bins, read_depth, read_fasta
from binner.pipeline import v0_features

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CACHE = ROOT / "scratch" / "E053"
_spec = importlib.util.spec_from_file_location(
    "e051_diagnostics", ROOT / "experiments" / "E051-multisplit" / "diagnostics.py"
)
d51 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(d51)

LIMITS: dict[str, Callable[[int], int]] = {
    "t0": lambda n: 0,
    "t1": lambda n: 1,
    "t2": lambda n: 2,
    "t4": lambda n: 4,
    "r5": lambda n: max(1, math.floor(0.05 * n)),
}
SUBGRIDS = ("all96", "p100", "p100-b1")


# --- tolerant groups ------------------------------------------------------------------


def tolerant_groups(
    lengths: np.ndarray,
    counts: sparse.csr_matrix,
    u: np.ndarray,
    v: np.ndarray,
    d: np.ndarray,
    min_bp: int,
    limit: Callable[[int], int],
    prefix: str = "G",
) -> list[tuple[str, np.ndarray]]:
    """E050's single linkage, but a join may leave `limit(families)` families duplicated.

    A family is duplicated in a group when two or more of its contigs carry it.
    The count is over the whole merged group, so tolerance cannot pile up over
    successive joins. With a limit of 0 this is E050's strict rule.
    """
    lengths = np.asarray(lengths)
    long = lengths >= min_bp
    u, v, d = np.asarray(u), np.asarray(v), np.asarray(d)
    keep = long[u] & long[v]
    a, b, d = np.minimum(u, v)[keep], np.maximum(u, v)[keep], d[keep]
    order = np.lexsort((b, a, d))
    counts = sparse.csr_matrix(counts)
    root: dict[int, int] = {}
    fams: dict[int, dict[int, int]] = {}  # family -> contigs carrying it
    dup: dict[int, int] = {}
    members: dict[int, list[int]] = {}

    def find(i: int) -> int:
        if i not in root:
            root[i] = i
            fams[i] = dict.fromkeys(
                counts.indices[counts.indptr[i] : counts.indptr[i + 1]].tolist(), 1
            )
            dup[i] = 0
            members[i] = [i]
            return i
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i

    groups: list[tuple[str, np.ndarray]] = []
    for t in order:
        x, y = find(int(a[t])), find(int(b[t]))
        if x == y:
            continue
        small, big = (fams[x], fams[y]) if len(fams[x]) <= len(fams[y]) else (fams[y], fams[x])
        shared = both_dup = new_dup = 0
        for f, c in small.items():
            o = big.get(f, 0)
            if o:
                shared += 1
                both_dup += c >= 2 and o >= 2
                new_dup += c == 1 and o == 1
        merged_dup = dup[x] + dup[y] - both_dup + new_dup
        if merged_dup > limit(len(small) + len(big) - shared):
            continue
        x, y = min(x, y), max(x, y)
        root[y] = x
        for f, c in fams.pop(y).items():
            fams[x][f] = fams[x].get(f, 0) + c
        dup[x] = merged_dup
        dup.pop(y)
        members[x] += members.pop(y)
        groups.append((f"{prefix}.{len(groups)}", np.array(sorted(members[x]), dtype=np.int64)))
    return groups


# --- the site's long-contig edges -----------------------------------------------------


def long_edges(ds, run, threads: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Same-sample kNN edges between contigs >= long_groups_min_bp, as the pipeline builds them."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / f"{ds.id}-long-edges-{run.record['run_id']}.npz"
    if path.exists():
        z = np.load(path)
        return z["u"], z["v"], z["d"]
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
    print(f"{ds.id}: features {x.shape} in {time.perf_counter() - t0:.0f} s", flush=True)
    long = run.lengths >= run.config.long_groups_min_bp
    us, vs, ds_ = [], [], []
    for s in range(len(run.sample_names)):
        idx = np.flatnonzero(run.samples == s)
        m = len(idx)
        if m < 2:
            continue
        t1 = time.perf_counter()
        lu, lv, ld = knn_edges(*knn(x[idx], min(run.config.knn_k, m - 1), threads=threads))
        gu, gv = idx[lu], idx[lv]
        keep = long[gu] & long[gv]
        us.append(gu[keep])
        vs.append(gv[keep])
        ds_.append(ld[keep])
        print(f"  sample {run.sample_names[s]}: {m} contigs, kNN {time.perf_counter() - t1:.0f} s, "
              f"{int(keep.sum())} long-long edges", flush=True)  # fmt: skip
    u, v, d = np.concatenate(us), np.concatenate(vs), np.concatenate(ds_)
    np.savez(path, u=u, v=v, d=d)
    return u, v, d


# --- scoring --------------------------------------------------------------------------


def scored(run, pool, counts, truth, protocol) -> tuple[dict, set]:
    binning, _ = d51.select(run, pool, counts, run.params())
    head, second = evaluate_universes(
        binning,
        truth,
        min_bin_bp=protocol["min_bin_bp"],
        split_separator=d51.SEPARATOR,
        min_contig_bp=protocol.get("min_contig_bp", 0),
        secondary_min_contig_bp=protocol.get("secondary_min_contig_bp"),
    )
    h, s = summary(head), summary(second)
    numbers = {
        "nc": h["nc"],
        "nc_2kb": s["nc"],
        "pairs": h["nc_genome_sample_pairs"],
        "frag": h["nc_fragment_required"],
        "multi": h["nc_multi_contig"],
        "mq": h["mq"],
        "bins": len(set(binning.values())),
    }
    return numbers, set(d51.nc_pairs(head))


def subgrid(run, name: str) -> set[int]:
    runs = run.config.leiden_runs()
    if name == "all96":
        return set(range(len(runs)))
    if name == "p100":
        return {i for i, r in enumerate(runs) if r.percentile == 100}
    if name == "p100-b1":
        return {i for i, r in enumerate(runs) if r.percentile == 100 and r.bandwidth == 1.0}
    raise ValueError(name)


def cs_pool(cs, keep_runs: set[int]) -> list[tuple[str, np.ndarray]]:
    out = []
    for name, members in cs.pool("cs:"):
        tail = name[3:]
        if tail.startswith("L") and int(tail[1:].split(".", 1)[0]) not in keep_runs:
            continue
        out.append((name, members))
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("--groups", default=None, help="chosen group variant for the CS step")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    registry = load_registry()
    ds = registry[args.site]
    protocol = ds.protocol
    sc = d51.Run(d51.latest(args.site, "E051-sc"))
    cs = d51.Run(d51.latest(args.site, "E051-cs"))
    if sc.ids != cs.ids:
        raise SystemExit("SC and CS runs disagree on the eligible contigs")
    counts = d51.marker_counts(sc)
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    out_path = HERE / f"offline-{args.site}.json"
    out = json.loads(out_path.read_text()) if out_path.exists() else {}
    out["runs"] = {"sc": sc.record["run_id"], "cs": cs.record["run_id"]}

    # 1-2. Edges and reproduction checks.
    u, v, d = long_edges(ds, sc, args.threads)
    min_bp = sc.config.long_groups_min_bp
    base_pool = sc.pool()
    logged = [(n, m) for n, m in base_pool if n.startswith("G.")]
    strict = long_contig_groups(sc.lengths, counts, u, v, d, min_bp)
    t0 = tolerant_groups(sc.lengths, counts, u, v, d, min_bp, LIMITS["t0"])
    for label, groups in (("strict", strict), ("tolerant t0", t0)):
        same = len(groups) == len(logged) and all(
            a[0] == b[0] and np.array_equal(np.sort(a[1]), np.sort(b[1]))
            for a, b in zip(groups, logged, strict=True)
        )
        if not same:
            raise SystemExit(f"{args.site}: rebuilt {label} groups differ from the run's")
    print(f"{args.site}: rebuilt groups reproduce the run's {len(logged)} groups", flush=True)
    numbers, base_pairs = scored(sc, base_pool, counts, truth, protocol)
    binning, _ = d51.select(sc, base_pool, counts, sc.params())
    if binning != read_bins(sc.dir / "bins.tsv"):
        raise SystemExit(f"{args.site}: offline selection differs from the run's bins")
    out["strict"] = numbers
    print(f"strict (the run): {numbers}", flush=True)

    nc_all, _ = d51.candidate_table(sc, base_pool, split_truth, origin, protocol["min_bin_bp"])
    pool_pairs = {p for _, p, _ in nc_all}
    without = [c for c in base_pool if not c[0].startswith("G.")]

    # 3. Group variants.
    variants = out.setdefault("groups", {})
    pools: dict[str, list] = {"strict": base_pool}
    keys = ("t1", "t2", "t4", "r5")
    if args.groups and args.groups != "strict":
        keys = (args.groups.split("-")[0],)  # the CS step needs only the chosen variant
    for key in keys:
        groups = tolerant_groups(sc.lengths, counts, u, v, d, min_bp, LIMITS[key], prefix="T")
        nc_groups, _ = d51.candidate_table(sc, groups, split_truth, origin, protocol["min_bin_bp"])
        new_pairs = {p for _, p, _ in nc_groups} - pool_pairs
        for mode, pool in (("replace", without + groups), ("added", base_pool + groups)):
            t1 = time.perf_counter()
            numbers, pairs = scored(sc, pool, counts, truth, protocol)
            numbers |= {
                "groups": len(groups),
                "new_pool_pairs": len(new_pairs),
                "new_pairs_selected": len(new_pairs & pairs),
                "gained_pairs": len(pairs - base_pairs),
                "lost_pairs": len(base_pairs - pairs),
                "seconds": round(time.perf_counter() - t1, 1),
            }
            variants[f"{key}-{mode}"] = numbers
            pools[f"{key}-{mode}"] = pool
            print(f"{key}-{mode}: {numbers}", flush=True)
            out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    # 4. CS candidates on top of the chosen variant.
    if args.groups:
        chosen = pools[args.groups]
        cs_out = out.setdefault("cs", {}).setdefault(args.groups, {})
        for name in SUBGRIDS:
            pool = chosen + cs_pool(cs, subgrid(cs, name))
            numbers, _ = scored(sc, pool, counts, truth, protocol)
            cs_out[name] = numbers
            print(f"{args.groups} + CS {name}: {numbers}", flush=True)
            out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
