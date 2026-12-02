"""E049 pool ceiling: what v0's candidate pool offers against what selection takes.

Truth is used here, after the scored runs, on dev targets only. Nothing in this
file feeds back into `src/binner`.

For each target's latest logged v0 run (label E049-v0):
1. Rebuild the run's candidate pool exactly as the pipeline did: every cluster
   that carries a marker gene in every Leiden run of `candidates.npz`, plus
   every contig of at least `singleton_min_bp` on its own. The marker table
   comes from the run's cache. Identical contig sets count once.
2. Score every candidate with truth in each universe, as `binbench.metrics`
   does: the bin floor applies to the bp inside the universe; purity and
   completeness come from the majority genome.
3. Union NC: the genomes that at least one candidate recovers as NC.
4. Ceiling: the most NC genomes that disjoint whole candidates can recover,
   with at most one candidate per genome and each contig in at most one chosen
   candidate. It is solved exactly as an integer programme. It bounds any
   selector that takes candidates whole; DAS Tool's trimmed bins may pass it
   slightly. E045 used pairwise constraints; one row per contig allows the same
   selections with far fewer rows.
5. Selected NC, from the run's own bins, scored with `binbench.metrics.evaluate`
   (it must equal the logged number).
6. For every genome that is in the ceiling but not selected: where it went.
   - "own bin, incomplete" or "own bin, contaminated": its best selected bin is
     its own (the bin holding most of its bp has it as majority genome);
   - "in another genome's bin": that bin's majority is another genome;
   - "unbinned": no selected bin holds any of it.

7. For every genome that perfect bins of eligible contigs could recover as NC
   ("reachable": its contigs of at least `min_contig_length` hold more than
   90% of it and at least the bin floor) but that no candidate recovers, why:
   - "together but contaminated": some candidate holds more than 90% of it,
     but none of those is pure enough, so splitting could recover it;
   - "never together": no candidate holds more than 90% of it, so splitting
     cannot help (better clustering, features or merging could).
   For each such genome, the best completeness among candidates where it has
   more than 95% purity is also recorded, and so is what the candidate that
   holds most of it is mixed with: its largest other genome, that genome's
   share of the candidate, and whether it is a sibling strain (the same CAMI
   OTU id up to the last dot, e.g. OTU_97.123.0 and OTU_97.123.1).
   Because CAMI also gives near-identical strains different OTU ids, the pair
   is also compared directly:
   - their TNF centre distance (bp-weighted means of v0's z-scored log TNF),
     against the genome's own spread (mean contig distance to its centre).
     The pair counts as a "composition twin" when the distance is under a
     quarter of the spread;
   - the largest absolute log2 ratio of their bp-weighted mean depths over the
     samples (pseudocount 0.5).
   For "never together" genomes, the Leiden run of the candidate that holds
   most of the genome shows where the rest went: the missing bp by contig
   length band, the share of it in clusters that the genome dominates (its
   own fragments, which a merge step could join) or in other genomes'
   clusters, and the share of the genome in contigs below `min_contig_length`.
8. SemiBin2 (E047's bins) against v0, in the headline universe: the NC
   genomes both recover, and those only one recovers. For SemiBin2-only
   genomes, v0's status: lost in selection, or lost in the pool, and how.

Every count is split by genome class: single-capable (the longest contig holds
more than 90% of the genome in that universe) or fragment-required (E044).

Output: ceiling.json next to this script, and Markdown on stdout.
Usage: pixi run python experiments/E049-v0-pipeline/ceiling.py [--targets ID ...]
"""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from binbench.datasets import cache_dir, load_registry, refs_dir, runs_dir
from binbench.metrics import evaluate
from binbench.runlog import read_runs
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.features import kmer_frequencies
from binner.io import read_bins, read_depth, read_fasta
from binner.markers import PANELS, find_markers, reference_path
from binner.pipeline import Config, candidate_pool

HERE = Path(__file__).resolve().parent
TARGETS = ("cami2-oral-mam-s6", "cami2-gastrointestinal-mam-s0", "cami2-skin-mam-s1")
LABEL = "E049-v0"
NC_COMPLETENESS, NC_CONTAMINATION = 0.9, 0.05
UNIVERSES = {"all": 0, ">=2 kb": 2000}
REPO = HERE.parents[1]
SEMIBIN2_BINS = "scratch/E047/{ds}/semibin2/bins.tsv"  # E047, run E047-semibin2
TWIN_FRACTION = 0.25


def latest_run(ds_id: str) -> dict:
    records = [r for r in read_runs() if r["dataset"] == ds_id and r.get("label") == LABEL]
    if not records:
        raise SystemExit(f"no {LABEL} run logged for {ds_id}")
    return records[-1]


def rebuild_pool(ds, run_dir: Path, config: Config):
    """The run's ids, distinct candidates (name, members) and the selection table."""
    npz = np.load(run_dir / "candidates.npz")
    ids = [str(c) for c in npz["ids"]]
    names, seqs = [], []
    for name, seq in read_fasta(ds.path("contigs")):
        if len(seq) >= config.min_contig_length:
            names.append(name)
            seqs.append(seq)
    if names != ids:
        raise SystemExit(f"{ds.id}: candidates.npz ids differ from the assembly's eligible contigs")
    panel = PANELS[config.markers]
    table, stats = find_markers(
        ids,
        seqs,
        panel,
        reference_path(panel, refs_dir()),
        min_hmm_coverage=config.marker_min_hmm_coverage,
        cache_dir=cache_dir(),
    )
    has_marker = np.asarray(table.counts(len(ids)).sum(axis=1)).ravel() > 0
    pool = candidate_pool(npz["labels"], has_marker, npz["lengths"], config.singleton_min_bp)
    seen, distinct = set(), []
    for name, members in pool:
        key = np.sort(members).tobytes()
        if key not in seen:
            seen.add(key)
            distinct.append((name, np.sort(members)))
    return ids, seqs, distinct, len(pool), stats["cache"], npz["labels"]


BANDS = ((0, 1500), (1500, 2500), (2500, 5000), (5000, 10000), (10000, 10**12))


def split_profile(g: str, name: str, labels, ids, truth) -> dict:
    """Where a never-together genome's bp went in the run of its best-cover candidate."""
    total = truth.genome_size[g]
    in_eligible = sum(truth.contig_length[c] for c in ids if truth.contig_genome.get(c) == g)
    out = {"below_min_length_share": 1.0 - in_eligible / total}
    if not name.startswith("L"):
        return out
    run, label = (int(x) for x in name[1:].split("."))
    row = labels[run]
    genome = np.array([truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    length = np.array([truth.contig_length.get(c, 0) for c in ids], dtype=np.int64)
    mine = genome == g
    missing = mine & (row != label)
    missing_bp = length[missing].sum()
    bands = {
        f"{lo}-{hi if hi < 10**12 else 'inf'}": float(
            length[missing & (length >= lo) & (length < hi)].sum() / total
        )
        for lo, hi in BANDS
    }
    own = other = 0
    clusters = 0
    for lab in np.unique(row[missing]):
        members = row == lab
        bp = defaultdict(int)
        for gg, ll in zip(genome[members], length[members], strict=True):
            bp[gg] += int(ll)
        here = int(length[members & mine].sum())
        clusters += 1
        if max(bp.items(), key=lambda kv: (kv[1], kv[0]))[0] == g:
            own += here
        else:
            other += here
    out.update(
        missing_share=float(missing_bp / total),
        missing_by_band=bands,
        missing_in_own_clusters=float(own / total),
        missing_in_other_clusters=float(other / total),
        missing_clusters=clusters,
    )
    return out


def genome_profiles(ids, seqs, depth_path, truth) -> dict[str, dict]:
    """Per genome: bp-weighted TNF centre and spread (v0's z-scored log TNF) and depth."""
    tnf = standardize(np.log(kmer_frequencies(seqs, 4, 1.0)))
    depth = read_depth(depth_path).rows(ids)
    length = np.array([len(x) for x in seqs], dtype=np.float64)
    genome = np.array([truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    out = {}
    for g in set(genome) - {UNKNOWN_GENOME}:
        m = genome == g
        w = length[m]
        centre = np.average(tnf[m], axis=0, weights=w)
        out[g] = {
            "centre": centre,
            "spread": float(np.average(np.linalg.norm(tnf[m] - centre, axis=1), weights=w)),
            "depth": np.average(depth[m], axis=0, weights=w),
        }
    return out


def compare(a: dict, b: dict) -> dict:
    distance = float(np.linalg.norm(a["centre"] - b["centre"]))
    ratio = np.abs(np.log2((a["depth"] + 0.5) / (b["depth"] + 0.5)))
    return {
        "tnf_distance": distance,
        "tnf_spread": a["spread"],
        "composition_twin": distance < TWIN_FRACTION * a["spread"],
        "depth_max_log2_ratio": float(ratio.max()),
    }


def score_candidates(ids, candidates, truth, min_bin_bp: int):
    """NC candidates and per-genome bests for one universe (truth already restricted).

    Returns (nc, best) where nc lists (name, genome, members) and best maps each
    genome to the largest fraction of it in one candidate ("cover") and the
    largest such fraction among candidates where it has > 95% purity ("pure").
    """
    genomes = truth.genomes  # sorted, as evaluate breaks ties by the larger genome id
    index = {g: i for i, g in enumerate(genomes)}
    n_genomes = len(genomes)
    in_universe = np.array([c in truth.contig_length for c in ids])
    length = np.array([truth.contig_length.get(c, 0) for c in ids], dtype=np.int64)
    genome = np.array(
        [
            index.get(truth.contig_genome.get(c, UNKNOWN_GENOME), n_genomes)  # n = unknown
            for c in ids
        ]
    )
    size_of = np.array([truth.genome_size[g] for g in genomes], dtype=np.float64)
    cover = np.zeros(n_genomes)
    cover_at = np.full(n_genomes, -1)
    pure = np.zeros(n_genomes)
    nc = []
    for k, (name, members) in enumerate(candidates):
        kept = members[in_universe[members]]
        size = int(length[kept].sum())
        if size == 0 or size < min_bin_bp:
            continue
        bp = np.bincount(genome[kept], weights=length[kept], minlength=n_genomes + 1)[:n_genomes]
        better = bp / size_of > cover
        cover[better] = (bp / size_of)[better]
        cover_at[better] = k
        np.maximum(pure, np.where(bp / size > 1.0 - NC_CONTAMINATION, bp / size_of, 0.0), out=pure)
        top = bp.max()
        if top == 0:
            continue
        majority = int(np.flatnonzero(bp == top)[-1])
        completeness = top / size_of[majority]
        contamination = 1.0 - top / size
        if completeness > NC_COMPLETENESS and contamination < NC_CONTAMINATION:
            nc.append((name, genomes[majority], members))
    best = {}
    for i, g in enumerate(genomes):
        best[g] = {"cover": float(cover[i]), "pure": float(pure[i])}
        if cover_at[i] >= 0:
            best[g]["cover_candidate"] = candidates[cover_at[i]][0]
            members = candidates[cover_at[i]][1]
            kept = members[in_universe[members]]
            bp = np.bincount(genome[kept], weights=length[kept], minlength=n_genomes + 1)
            size = bp.sum()
            bp[i] = 0
            other = int(np.argmax(bp))
            best[g]["mixed_with"] = genomes[other] if other < n_genomes else "unknown"
            best[g]["mixed_share"] = float(bp[other] / size)
            best[g]["own_share"] = float(cover[i] * size_of[i] / size)
            best[g]["sibling"] = other < n_genomes and sibling(g, genomes[other])
    return nc, best


def sibling(a: str, b: str) -> bool:
    """Two CAMI genomes of one OTU: ids equal up to the last dot (OTU_97.123.0, .1)."""
    return "." in a and a.rsplit(".", 1)[0] == b.rsplit(".", 1)[0]


def reachable(ids, truth, min_bin_bp: int) -> set[str]:
    """Genomes that perfect bins of the eligible contigs (`ids`) recover as NC."""
    eligible: dict[str, int] = defaultdict(int)
    for c in ids:
        g = truth.contig_genome.get(c)
        if g not in (None, UNKNOWN_GENOME):
            eligible[g] += truth.contig_length[c]
    return {
        g
        for g, bp in eligible.items()
        if bp > NC_COMPLETENESS * truth.genome_size[g] and bp >= min_bin_bp
    }


def ceiling(nc_candidates, n_contigs: int) -> set[str]:
    """Exact maximum number of genomes recovered by disjoint whole NC candidates."""
    n = len(nc_candidates)
    if n == 0:
        return set()
    genomes = sorted({g for _, g, _ in nc_candidates})
    g_index = {g: i for i, g in enumerate(genomes)}
    rows = [g_index[g] for _, g, _ in nc_candidates]
    cols = list(range(n))
    by_genome = sparse.csr_matrix((np.ones(n), (rows, cols)), shape=(len(genomes), n))
    c_rows = np.concatenate([m for _, _, m in nc_candidates])
    c_cols = np.repeat(np.arange(n), [len(m) for _, _, m in nc_candidates])
    by_contig = sparse.csr_matrix(
        (np.ones(len(c_rows)), (c_rows, c_cols)), shape=(n_contigs, n)
    )
    shared = np.asarray((by_contig > 0).sum(axis=1)).ravel() > 1
    matrix = sparse.vstack([by_genome, by_contig[shared]]).tocsr()
    result = milp(
        c=-np.ones(n),
        constraints=[LinearConstraint(matrix, -np.inf, 1)],
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
    )
    if not result.success:
        raise RuntimeError(result.message)
    return {nc_candidates[i][1] for i in range(n) if result.x[i] > 0.5}


def fragment_required(truth) -> set[str]:
    longest: dict[str, int] = defaultdict(int)
    for contig, g in truth.contig_genome.items():
        if g != UNKNOWN_GENOME:
            longest[g] = max(longest[g], truth.contig_length[contig])
    return {g for g, size in truth.genome_size.items() if longest[g] / size <= NC_COMPLETENESS}


def where_lost(genomes: set[str], report: dict) -> dict[str, str]:
    """For each genome, the fate of its bp among the selected bins."""
    bins = {b["bin"]: b for b in report["per_bin"]}
    best = {g["genome"]: g for g in report["per_genome"]}
    out = {}
    for g in genomes:
        entry = best[g]
        label = entry.get("best_bin")
        if not label or label not in bins:
            out[g] = "unbinned"
            continue
        b = bins[label]
        if b["majority_genome"] != g:
            out[g] = "in another genome's bin"
        elif 1.0 - b["purity"] >= NC_CONTAMINATION:
            out[g] = "own bin, contaminated"
        else:
            out[g] = "own bin, incomplete"
    return out


def versus_semibin2(ds, truth, selected, best, union, reach, lost, pool_lost, best_of) -> dict:
    """NC genomes of SemiBin2 (E047) against v0's, with v0's status for SemiBin2-only ones."""
    path = REPO / SEMIBIN2_BINS.format(ds=ds.id)
    if not path.exists():
        return {"missing": str(path)}
    report = evaluate(read_bins(path), truth, min_bin_bp=ds.protocol["min_bin_bp"])
    theirs = {
        b["majority_genome"]
        for b in report["per_bin"]
        if b["majority_genome"]
        and b["completeness"] > NC_COMPLETENESS
        and 1.0 - b["purity"] < NC_CONTAMINATION
    }
    status = {}
    for g in sorted(theirs - selected):
        if g in best:
            status[g] = f"selection: {lost[g]}"
        elif g in union:
            status[g] = "pool has it, outside the ceiling"
        elif g in pool_lost:
            twin = ", composition twin" if best_of[g].get("composition_twin") else ""
            status[g] = f"pool: {pool_lost[g]}{twin}"
        else:
            status[g] = "not reachable from contigs >= 1 kb" if g not in reach else "other"
    return {
        "nc": len(theirs),
        "both": len(theirs & selected),
        "v0_only": len(selected - theirs),
        "semibin2_only": len(theirs - selected),
        "semibin2_only_status": status,
        "v0_only_genomes": sorted(selected - theirs),
    }


def split(genomes: set[str], fragment: set[str]) -> dict:
    return {
        "total": len(genomes),
        "single": len(genomes - fragment),
        "fragment": len(genomes & fragment),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets", nargs="*", default=list(TARGETS))
    args = parser.parse_args()
    registry = load_registry()
    path = HERE / "ceiling.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for ds_id in args.targets:
        ds = registry[ds_id]
        record = latest_run(ds_id)
        run_dir = runs_dir() / record["run_id"] / "binner"
        config = Config.from_yaml(record["config"]["path"])
        if config.digest() != record["config"]["digest"]:
            raise SystemExit(f"{ds_id}: config changed since run {record['run_id']}")
        ids, seqs, candidates, n_pool, cache, labels = rebuild_pool(ds, run_dir, config)
        sizes = ds.path("genome_sizes") if "genome_sizes" in ds.files else None
        full_truth = load_truth(ds.path("truth"), genome_sizes=sizes)
        binning = read_bins(run_dir / "bins.tsv")
        profiles = genome_profiles(ids, seqs, ds.path("depth"), full_truth)
        del seqs
        selection = {
            row.split("\t")[0]: row.split("\t")
            for row in (run_dir / "selection.tsv").read_text().splitlines()[1:]
        }
        result = {
            "run_id": record["run_id"],
            "pool_candidates": n_pool,
            "pool_distinct": len(candidates),
            "marker_cache": cache,
        }
        for uname, floor in UNIVERSES.items():
            truth = full_truth.restrict(floor) if floor else full_truth
            fragment = fragment_required(truth)
            nc, best_of = score_candidates(ids, candidates, truth, ds.protocol["min_bin_bp"])
            union = {g for _, g, _ in nc}
            reach = reachable(ids, truth, ds.protocol["min_bin_bp"])
            missing = reach - union
            pool_lost = {
                g: "together but contaminated"
                if best_of[g]["cover"] > NC_COMPLETENESS
                else "never together"
                for g in missing
            }
            for g in missing:
                other = best_of[g].get("mixed_with")
                if other in profiles and g in profiles:
                    best_of[g].update(compare(profiles[g], profiles[other]))
                if pool_lost[g] == "never together" and "cover_candidate" in best_of[g]:
                    best_of[g]["split"] = split_profile(
                        g, best_of[g]["cover_candidate"], labels, ids, truth
                    )
            best = ceiling(nc, len(ids))
            report = evaluate(
                binning, full_truth, min_bin_bp=ds.protocol["min_bin_bp"], min_contig_bp=floor
            )
            selected_bins = [
                b
                for b in report["per_bin"]
                if b["majority_genome"]
                and b["completeness"] > NC_COMPLETENESS
                and 1.0 - b["purity"] < NC_CONTAMINATION
            ]
            selected = {b["majority_genome"] for b in selected_bins}
            logged = record["metrics" if floor == 0 else "metrics_secondary"]["nc"]
            if len(selected) != logged:
                raise SystemExit(f"{ds_id} {uname}: {len(selected)} NC here, {logged} logged")
            from_trimmed = sum(selection[b["bin"]][2] == "1" for b in selected_bins)
            lost = where_lost(best - selected, report)
            result[uname] = {
                "nc_candidates": len(nc),
                "union": split(union, fragment),
                "ceiling": split(best, fragment),
                "selected": split(selected, fragment),
                "selected_outside_ceiling": len(selected - best),
                "selected_from_trimmed_bins": from_trimmed,
                "lost": dict(Counter(lost.values())),
                "lost_by_class": {
                    cls: dict(Counter(v for g, v in lost.items() if (g in fragment) == frag))
                    for cls, frag in (("single", False), ("fragment", True))
                },
                "genomes": split(set(truth.genome_size), fragment),
                "reachable": split(reach, fragment),
                "union_outside_reachable": len(union - reach),
                "pool_lost": dict(Counter(pool_lost.values())),
                "pool_lost_sibling_mixed": sum(
                    bool(best_of[g].get("sibling")) for g in missing
                ),
                "pool_lost_by_class": {
                    cls: dict(Counter(v for g, v in pool_lost.items() if (g in fragment) == frag))
                    for cls, frag in (("single", False), ("fragment", True))
                },
                "pool_lost_composition_twins": sum(
                    bool(best_of[g].get("composition_twin")) for g in missing
                ),
                "pool_lost_genomes": {
                    g: {**best_of[g], "class": "fragment" if g in fragment else "single"}
                    for g in sorted(missing)
                },
            }
            if floor == 0:
                result[uname]["semibin2"] = versus_semibin2(
                    ds, full_truth, selected, best, union, reach, lost, pool_lost, best_of
                )
        out[ds_id] = result
        print(f"{ds_id}: done ({len(candidates)} distinct candidates)", flush=True)
    path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    for uname in UNIVERSES:
        print(f"\n## {uname}: union, ceiling and selected NC (single / fragment)\n")
        print(
            "| Target | reachable | NC candidates | union | ceiling | selected "
            "| lost from ceiling | reachable, no NC candidate |"
        )
        print("| --- | --- | ---: | --- | --- | --- | --- | --- |")
        for ds_id, r in out.items():
            u = r[uname]

            def cell(x):
                return f"{x['total']} ({x['single']} / {x['fragment']})"

            lost = ", ".join(f"{k} {v}" for k, v in sorted(u["lost"].items())) or "none"
            pool_lost = ", ".join(f"{k} {v}" for k, v in sorted(u["pool_lost"].items())) or "none"
            print(
                f"| {ds_id} | {cell(u['reachable'])} | {u['nc_candidates']} | {cell(u['union'])} "
                f"| {cell(u['ceiling'])} | {cell(u['selected'])} | {lost} | {pool_lost} |"
            )


if __name__ == "__main__":
    main()
