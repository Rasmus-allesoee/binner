"""E050 attribution: which change recovered which genome, by leaving each one out.

Truth is used here, after the scored runs, on dev targets only.

For each target's latest `E050-pool` run, the pool is rebuilt from its
`candidates.npz` (`binner.pipeline.load_pool`), and DAS Tool is rerun offline
(`binner.select.dastool`, the run's own parameters) on:
- `full`: the whole pool. It must give the run's own bins exactly;
- `no-groups`: without the long-contig groups (`G.*`);
- `n50`: the whole pool with DAS Tool's N50 tie-break.

Each is scored with `binbench.metrics.evaluate` in the headline universe. For
every genome NC in `full` but not in E049's run, the report gives its E050
loss class (`classes.json`), the source of its bin (Leiden cluster, long
contig, or group) and the changes without which it is lost. The decision
rule's "drop any change that recovers no genome in its own loss class" reads
from this: groups own the long-contig class, the size tie-break the tie-break
class. Genomes that E049 had and `full` lacks are listed too.

Usage: pixi run python experiments/E050-pool-growth/attribution.py [--targets ...]
Output: attribution.json next to this script, and Markdown on stdout.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from binbench.datasets import cache_dir, load_registry, refs_dir, runs_dir
from binbench.metrics import evaluate
from binbench.runlog import read_runs
from binbench.truth import load_truth
from binner.io import read_bins, read_fasta
from binner.markers import PANELS, find_markers, reference_path
from binner.pipeline import Config, load_pool
from binner.select import DasToolParams, dastool

HERE = Path(__file__).resolve().parent
NC_COMPLETENESS, NC_CONTAMINATION = 0.9, 0.05
TARGETS = ("cami2-oral-mam-s6", "cami2-gastrointestinal-mam-s0", "cami2-skin-mam-s1")
OWN_CLASS = {"no-groups": "long-contig", "n50": "tie-break"}
SOURCES = {"L": "Leiden cluster", "S": "long contig", "G": "group"}


def nc_genomes(report: dict) -> dict[str, str]:
    """NC genome -> bin label, from an evaluate() report."""
    return {
        b["majority_genome"]: b["bin"]
        for b in report["per_bin"]
        if b["majority_genome"]
        and b["completeness"] > NC_COMPLETENESS
        and 1.0 - b["purity"] < NC_CONTAMINATION
    }


def latest(ds_id: str, label: str) -> dict:
    records = [r for r in read_runs() if r["dataset"] == ds_id and r.get("label") == label]
    if not records:
        raise SystemExit(f"no {label} run logged for {ds_id}")
    return records[-1]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets", nargs="*", default=list(TARGETS))
    args = parser.parse_args()
    registry = load_registry()
    classes = json.loads((HERE / "classes.json").read_text())
    out = {}
    for ds_id in args.targets:
        ds = registry[ds_id]
        record = latest(ds_id, "E050-pool")
        run_dir = runs_dir() / record["run_id"] / "binner"
        config = Config.from_yaml(record["config"]["path"])
        if config.digest() != record["config"]["digest"]:
            raise SystemExit(f"{ds_id}: config changed since {record['run_id']}")
        npz = np.load(run_dir / "candidates.npz")
        ids = [str(c) for c in npz["ids"]]
        lengths = npz["lengths"]
        seqs = [s for _, s in read_fasta(ds.path("contigs")) if len(s) >= config.min_contig_length]
        panel = PANELS[config.markers]
        table, _ = find_markers(
            ids, seqs, panel, reference_path(panel, refs_dir()),
            min_hmm_coverage=config.marker_min_hmm_coverage, cache_dir=cache_dir(),
        )  # fmt: skip
        del seqs
        counts = table.counts(len(ids))
        pool = load_pool(run_dir / "candidates.npz", config.singleton_min_bp)
        truth = load_truth(ds.path("truth"))
        min_bin_bp = ds.protocol["min_bin_bp"]
        cls = {g: c["class"] for g, c in classes[ds_id].items()}
        e049_dir = runs_dir() / latest(ds_id, "E049-v0")["run_id"] / "binner"
        e049 = set(
            nc_genomes(evaluate(read_bins(e049_dir / "bins.tsv"), truth, min_bin_bp=min_bin_bp))
        )
        tie = config.dastool_tie_break
        variants = {
            "full": (pool, tie),
            "no-groups": ([c for c in pool if not c[0].startswith("G.")], tie),
            "n50": (pool, "n50"),
        }
        results = {}
        for vname, (vpool, tie_break) in variants.items():
            params = DasToolParams(**{**config.dastool_params().__dict__, "tie_break": tie_break})
            selected, _ = dastool(vpool, counts, lengths, params)
            kept = [s for s in selected if s.size >= config.min_bin_bp]
            binning, source = {}, {}
            for k, s in enumerate(kept, start=1):
                for i in s.contigs:
                    binning[ids[i]] = f"bin_{k:05d}"
                source[f"bin_{k:05d}"] = s.name
            if vname == "full" and binning != read_bins(run_dir / "bins.tsv"):
                raise SystemExit(f"{ds_id}: offline selection differs from the run's bins")
            got = nc_genomes(evaluate(binning, truth, min_bin_bp=min_bin_bp))
            results[vname] = {g: source[b] for g, b in got.items()}
        full = results["full"]
        gained = {
            g: {
                "class": cls.get(g, "other"),
                "source": SOURCES[full[g][0]],
                "needs": [v for v in OWN_CLASS if g not in results[v]],
            }
            for g in sorted(set(full) - e049)
        }
        out[ds_id] = {
            "run_id": record["run_id"],
            "nc": {v: len(r) for v, r in results.items()},
            "e049_nc": len(e049),
            "gained": gained,
            "lost_vs_e049": {g: cls.get(g, "e049-nc") for g in sorted(e049 - set(full))},
            "lost_without": {
                v: sorted(set(full) - set(r)) for v, r in results.items() if v != "full"
            },
            "gained_without": {
                v: sorted(set(r) - set(full)) for v, r in results.items() if v != "full"
            },
            "selected_sources": dict(Counter(SOURCES[n[0]] for n in full.values())),
        }
        print(f"{ds_id}: NC {out[ds_id]['nc']}", flush=True)
    (HERE / "attribution.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    print("\n| Target | E049 | E050 | without groups | with N50 tie-break | lost vs E049 |")
    print("| --- | ---: | ---: | ---: | ---: | --- |")
    for ds_id, r in out.items():
        n = r["nc"]
        lost = ", ".join(r["lost_vs_e049"]) or "none"
        print(
            f"| {ds_id} | {r['e049_nc']} | {n['full']} | {n['no-groups']} | {n['n50']} | {lost} |"
        )
    print("\n| Class | gained | lost without groups | lost with N50 tie-break |")
    print("| --- | ---: | ---: | ---: |")
    rows = [g for r in out.values() for g in r["gained"].values()]
    for c in sorted({g["class"] for g in rows}):
        sub = [g for g in rows if g["class"] == c]
        cells = " | ".join(str(sum(v in g["needs"] for g in sub)) for v in OWN_CLASS)
        print(f"| {c} | {len(sub)} | {cells} |")


if __name__ == "__main__":
    main()
