"""E050 design measurements: grow E049's pool with each option and score it with truth.

Truth is used here, on dev targets only, before E050's scored runs. Nothing in
this file feeds `src/binner`; the generators are prototypes (`generators.py`).

For each target, starting from E049's logged v0 run (its `candidates.npz`, the
marker cache and v0's features, recomputed exactly):
1. Generators, each cached under `scratch/E050/<dataset>/`:
   - `base`: E049's pool (every marked Leiden cluster, contigs >= 200 kb);
   - `S`: the long contigs alone (part of `base`), for the "only" variants;
   - `A`: the 96-point grid again with unit node sizes;
   - `B`: the grid with node size round(sqrt(length));
   - `C1`, `C3`, `C5`, `Call`: long-contig groups (>= 100 kb) from mutual
     1-, 3-, 5- and all-nearest pairs; `Cknn` from the long-contig pairs that
     are edges of v0's kNN graph (k = 100 over all contigs), and `Cknn50`,
     `Cknn200` the same from contigs of at least 50 kb and 200 kb;
   - `D`, `DA`, `DB`: marker-guided splits of the base, A and B candidates.
2. Variants: the base plus one or more generators, or (the "only" variants) a
   new node-size grid replacing the bp-size one. For each: NC candidates,
   union and whole-candidate ceiling (`E049-v0-pipeline/ceiling.py`), split by
   E050's loss classes (`classes.json`); then DAS Tool on the variant's pool
   with both tie-breaks, scored with `binbench.metrics.evaluate` in the
   headline universe: NC, NC by loss class, genomes gained and lost against
   E049's run, and the candidate source of each gained genome.

The base variant with the N50 tie-break must reproduce E049's run exactly
(the same bins); the script stops otherwise.

Usage: pixi run python experiments/E050-pool-growth/design.py [--targets ...] [--threads 8]
Output: design.json next to this script, and Markdown on stdout.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

from binbench.datasets import cache_dir, load_registry, refs_dir, repo_root, runs_dir
from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.graph import knn, knn_edges
from binner.io import read_bins, read_depth, read_fasta
from binner.markers import PANELS, find_markers, reference_path
from binner.pipeline import Config, candidate_pool, v0_features
from binner.select import DasToolParams, dastool

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "E049-v0-pipeline"))
from ceiling import (  # noqa: E402
    NC_COMPLETENESS,
    NC_CONTAMINATION,
    TARGETS,
    ceiling,
    fragment_required,
    latest_run,
    score_candidates,
)
from generators import (  # noqa: E402
    leiden_extra,
    long_groups,
    pool_from_labels,
    split_candidates,
)

LONG_MIN_BP = 100_000
CLASS_ORDER = (
    "long-contig",
    "short-contig",
    "twin",
    "contaminated",
    "tie-break",
    "marker-estimate",
)
VARIANTS = {
    "base": ("base",),
    "+A unit": ("base", "A"),
    "+B sqrt": ("base", "B"),
    "+C1": ("base", "C1"),
    "+C3": ("base", "C3"),
    "+C5": ("base", "C5"),
    "+Call": ("base", "Call"),
    "+Cknn": ("base", "Cknn"),
    "+Cknn+D": ("base", "Cknn", "D"),
    "+Cknn50": ("base", "Cknn50"),
    "+Cknn200": ("base", "Cknn200"),
    "+Cknn+A": ("base", "Cknn", "A"),
    "+Cknn+B": ("base", "Cknn", "B"),
    "+D split": ("base", "D"),
    "+A+DA": ("base", "A", "D", "DA"),
    "+B+DB": ("base", "B", "D", "DB"),
    "+A+C3+D": ("base", "A", "C3", "D", "DA"),
    "+B+C3+D": ("base", "B", "C3", "D", "DB"),
    "+Call+D": ("base", "Call", "D"),
    "+A+Call+D": ("base", "A", "Call", "D", "DA"),
    "+B+Call+D": ("base", "B", "Call", "D", "DB"),
    # Replacing bp node sizes instead of adding to them (same runtime as E049):
    "unit only": ("S", "A"),
    "unit only +DA": ("S", "A", "DA"),
    "sqrt only": ("S", "B"),
}


def nc_genomes(report: dict) -> dict[str, str]:
    """NC genome -> bin label, from an evaluate() report."""
    return {
        b["majority_genome"]: b["bin"]
        for b in report["per_bin"]
        if b["majority_genome"]
        and b["completeness"] > NC_COMPLETENESS
        and 1.0 - b["purity"] < NC_CONTAMINATION
    }


class Target:
    def __init__(self, ds_id: str, threads: int):
        self.ds = load_registry()[ds_id]
        self.record = latest_run(ds_id)
        self.run_dir = runs_dir() / self.record["run_id"] / "binner"
        self.config = Config.from_yaml(self.record["config"]["path"])
        if self.config.digest() != self.record["config"]["digest"]:
            raise SystemExit(f"{ds_id}: config changed since {self.record['run_id']}")
        self.scratch = repo_root() / "scratch" / "E050" / ds_id
        self.scratch.mkdir(parents=True, exist_ok=True)
        self.threads = threads
        npz = np.load(self.run_dir / "candidates.npz")
        self.ids = [str(c) for c in npz["ids"]]
        self.lengths = npz["lengths"]
        self.base_labels = npz["labels"]
        seqs = []
        names = []
        for name, seq in read_fasta(self.ds.path("contigs")):
            if len(seq) >= self.config.min_contig_length:
                names.append(name)
                seqs.append(seq)
        if names != self.ids:
            raise SystemExit(f"{ds_id}: eligible contigs differ from candidates.npz")
        panel = PANELS[self.config.markers]
        self.table, _ = find_markers(
            self.ids, seqs, panel, reference_path(panel, refs_dir()),
            min_hmm_coverage=self.config.marker_min_hmm_coverage, cache_dir=cache_dir(),
            threads=threads,
        )  # fmt: skip
        self.counts = self.table.counts(len(self.ids))
        self.has_marker = np.asarray(self.counts.sum(axis=1)).ravel() > 0
        xpath = self.scratch / "features.npy"
        if xpath.exists():
            self.x = np.load(xpath)
        else:
            depth = read_depth(self.ds.path("depth"))
            self.x = v0_features(seqs, depth.rows(self.ids), self.config)
            np.save(xpath, self.x)
        del seqs
        self.truth = load_truth(self.ds.path("truth"))
        self.min_bin_bp = self.ds.protocol["min_bin_bp"]
        self.e049_nc = set(nc_genomes(self.evaluate(read_bins(self.run_dir / "bins.tsv"))))
        self.timings: dict[str, float] = {}

    def evaluate(self, binning):
        return evaluate(binning, self.truth, min_bin_bp=self.min_bin_bp)

    def edges(self):
        path = self.scratch / "edges.npz"
        if path.exists():
            e = np.load(path)
            return e["u"], e["v"], e["d"]
        n = len(self.ids)
        u, v, d = knn_edges(*knn(self.x, min(self.config.knn_k, n - 1), threads=self.threads))
        logged = json.loads((self.run_dir / "run.json").read_text())["stats"]["graph_edges"]
        if len(u) != logged:
            raise SystemExit(f"{self.ds.id}: {len(u)} kNN edges, E049 logged {logged}")
        np.savez(path, u=u, v=v, d=d)
        return u, v, d

    def leiden(self, model: str):
        path = self.scratch / f"leiden-{model}.npy"
        if path.exists():
            labels = np.load(path)
            prefix = "U" if model == "unit" else "Q"
        else:
            u, v, d = self.edges()
            seeds = self.table.seed_contigs()
            fixed = np.zeros(len(self.ids), dtype=bool)
            fixed[seeds] = True
            t0 = time.perf_counter()
            labels, prefix = leiden_extra(
                model, len(self.ids), u, v, d, self.lengths, self.config.leiden_runs(),
                self.config.seed, fixed, self.has_marker, self.threads,
            )  # fmt: skip
            self.timings[f"leiden-{model}"] = time.perf_counter() - t0
            np.save(path, labels)
        return pool_from_labels(labels, self.has_marker, prefix), labels

    def generators(self) -> dict[str, list]:
        gens: dict[str, list] = {}
        gens["base"] = candidate_pool(
            self.base_labels, self.has_marker, self.lengths, self.config.singleton_min_bp
        )
        gens["S"] = [c for c in gens["base"] if c[0].startswith("S.")]
        gens["A"], _ = self.leiden("unit")
        gens["B"], _ = self.leiden("sqrt")
        for tag, k in (("C1", 1), ("C3", 3), ("C5", 5), ("Call", None)):
            t0 = time.perf_counter()
            gens[tag] = long_groups(self.x, self.lengths, self.counts, LONG_MIN_BP, k)
            self.timings[tag] = time.perf_counter() - t0
        u, v, _ = self.edges()
        gens["Cknn"] = long_groups(self.x, self.lengths, self.counts, LONG_MIN_BP, None, (u, v))
        for tag, min_bp in (("Cknn50", 50_000), ("Cknn200", 200_000)):
            gens[tag] = long_groups(self.x, self.lengths, self.counts, min_bp, None, (u, v))
        hmm = self.table.family_hmm_length
        for tag, source in (("D", "base"), ("DA", "A"), ("DB", "B")):
            path = self.scratch / f"split-{source}.json"
            if path.exists():
                saved = json.loads(path.read_text())
                gens[tag] = [(n, np.array(m, dtype=np.int64)) for n, m in saved["parts"]]
                self.timings[tag] = saved["seconds"]
                continue
            t0 = time.perf_counter()
            parts, n_split = split_candidates(gens[source], self.x, self.counts, self.lengths, hmm)
            seconds = time.perf_counter() - t0
            self.timings[tag] = seconds
            path.write_text(json.dumps({
                "seconds": seconds, "split": n_split,
                "parts": [(n, m.tolist()) for n, m in parts],
            }))  # fmt: skip
            gens[tag] = parts
        return gens


def run_target(ds_id: str, threads: int, classes: dict, only=(), previous=None) -> dict:
    t = Target(ds_id, threads)
    gens = t.generators()
    n = len(t.ids)
    fragment = fragment_required(t.truth)
    cls = {g: c["class"] for g, c in classes[ds_id].items()}
    scored = {}
    for key, cands in gens.items():
        distinct = {}
        for name, members in cands:
            distinct.setdefault(np.sort(members).tobytes(), (name, np.sort(members)))
        nc, _ = score_candidates(t.ids, list(distinct.values()), t.truth, t.min_bin_bp)
        scored[key] = {"nc": nc, "candidates": len(cands), "distinct": len(distinct)}

    out = {
        "run_id": t.record["run_id"],
        "e049_nc": len(t.e049_nc),
        "generators": {
            k: {"candidates": v["candidates"], "distinct": v["distinct"], "nc": len(v["nc"])}
            for k, v in scored.items()
        },
        "timings": {k: round(v, 1) for k, v in t.timings.items()},
        "variants": dict((previous or {}).get("variants", {})),
    }
    for vname, keys in VARIANTS.items():
        if only and vname not in only:
            continue
        nc = [c for k in keys for c in scored[k]["nc"]]
        union = {g for _, g, _ in nc}
        best = ceiling(nc, n)
        pool = [c for k in keys for c in gens[k]]
        row = {
            "union": len(union),
            "ceiling": len(best),
            "union_by_class": dict(Counter(cls[g] for g in union if g in cls)),
            "ceiling_by_class": dict(Counter(cls[g] for g in best if g in cls)),
            "union_class_genomes": sorted(g for g in union if g in cls),
        }
        for tie in ("n50", "size"):
            t0 = time.perf_counter()
            selected, stats = dastool(pool, t.counts, t.lengths, DasToolParams(tie_break=tie))
            seconds = time.perf_counter() - t0
            binning = {}
            sources = {}
            kept = [s for s in selected if s.size >= t.config.min_bin_bp]
            for k, s in enumerate(kept, start=1):
                for i in s.contigs:
                    binning[t.ids[i]] = f"bin_{k:05d}"
                sources[f"bin_{k:05d}"] = s.name
            report = t.evaluate(binning)
            got = nc_genomes(report)
            if vname == "base" and tie == "n50":
                logged = read_bins(t.run_dir / "bins.tsv")
                if binning != logged:
                    raise SystemExit(f"{ds_id}: offline base selection differs from E049's bins")
            gained = sorted(set(got) - t.e049_nc)
            lost = sorted(t.e049_nc - set(got))
            row[tie] = {
                "nc": len(got),
                "fragment_nc": len(set(got) & fragment),
                "by_class": dict(Counter(cls[g] for g in got if g in cls)),
                "gained": {
                    g: {"class": cls.get(g, "other"), "source": sources[got[g]]} for g in gained
                },  # fmt: skip
                "lost": {g: cls.get(g, "e049-nc") for g in lost},
                "pool_distinct": stats["candidates_distinct"],
                "purity": round(report["bp_weighted_purity"], 4),
                "bins": len(kept),
                "chimeric_bins": sum(b["purity"] < 0.9 for b in report["per_bin"]),
                "seconds": round(seconds, 1),
            }
        out["variants"][vname] = row
        print(
            f"{ds_id} {vname}: union {row['union']} ceiling {row['ceiling']} "
            f"NC n50 {row['n50']['nc']} size {row['size']['nc']}",
            flush=True,
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets", nargs="*", default=list(TARGETS))
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--variants", nargs="*", default=[], help="only these (kept: the rest)")
    args = parser.parse_args()
    classes = json.loads((HERE / "classes.json").read_text())
    path = HERE / "design.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for ds_id in args.targets:
        out[ds_id] = run_target(ds_id, args.threads, classes, args.variants, out.get(ds_id))
        path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    print("\n| Variant | union | ceiling | " + " | ".join(CLASS_ORDER) + " | NC n50 | NC size |")
    print("| --- |" + " ---: |" * (len(CLASS_ORDER) + 4))
    for vname in VARIANTS:
        rows = [r["variants"][vname] for r in out.values() if vname in r["variants"]]
        cells = [sum(r["union"] for r in rows), sum(r["ceiling"] for r in rows)]
        for c in CLASS_ORDER:
            u = sum(r["union_by_class"].get(c, 0) for r in rows)
            b = sum(r["ceiling_by_class"].get(c, 0) for r in rows)
            cells.append(f"{u}/{b}")
        cells += [sum(r["n50"]["nc"] for r in rows), sum(r["size"]["nc"] for r in rows)]
        print(f"| {vname} | " + " | ".join(map(str, cells)) + " |")


if __name__ == "__main__":
    main()
