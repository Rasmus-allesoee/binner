"""E049 selection losses: why DAS Tool missed genomes that its pool could give whole.

Truth is used here, after the scored runs, on dev targets only.

For each target's latest v0 run (label E049-v0) and every genome in the pool's
whole-candidate ceiling that selection did not recover as NC (headline
universe), this reports:
- the selected bin holding most of the genome (`best_bin`): its source
  candidate, whether DAS Tool trimmed it, and its truth completeness and
  contamination;
- the genome's NC candidates in the pool, ranked as DAS Tool ranks them before
  any trimming (score, then N50, then size), with their marker scores;
- whether the selected bin's source candidate ties the genome's best NC
  candidate on score and is a subset of it with a higher N50. This is the
  pattern of E049's toy test: the tie-break prefers a part of a genome that
  drops marker-free short contigs.

Usage: pixi run python experiments/E049-v0-pipeline/selection_loss.py
Output: selection_loss.json next to this script and Markdown on stdout.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from binbench.datasets import cache_dir, load_registry, refs_dir, runs_dir
from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.io import read_bins
from binner.markers import PANELS, find_markers, reference_path
from binner.pipeline import Config
from binner.select import DasToolParams, dastool_score, n50, quality

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ceiling import (  # noqa: E402
    NC_COMPLETENESS,
    NC_CONTAMINATION,
    TARGETS,
    ceiling,
    latest_run,
    rebuild_pool,
    score_candidates,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets", nargs="*", default=list(TARGETS))
    args = parser.parse_args()
    registry = load_registry()
    path = HERE / "selection_loss.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for ds_id in args.targets:
        ds = registry[ds_id]
        record = latest_run(ds_id)
        run_dir = runs_dir() / record["run_id"] / "binner"
        config = Config.from_yaml(record["config"]["path"])
        ids, seqs, candidates, _, _, _ = rebuild_pool(ds, run_dir, config)
        panel = PANELS[config.markers]
        table, _ = find_markers(
            ids, seqs, panel, reference_path(panel, refs_dir()),
            min_hmm_coverage=config.marker_min_hmm_coverage, cache_dir=cache_dir(),
        )  # fmt: skip
        del seqs
        counts = table.counts(len(ids)).tocsc()
        lengths = np.load(run_dir / "candidates.npz")["lengths"]
        params = DasToolParams()
        truth = load_truth(ds.path("truth"))
        nc, _ = score_candidates(ids, candidates, truth, ds.protocol["min_bin_bp"])
        best = ceiling(nc, len(ids))
        report = evaluate(read_bins(run_dir / "bins.tsv"), truth,
                          min_bin_bp=ds.protocol["min_bin_bp"])  # fmt: skip
        bins = {b["bin"]: b for b in report["per_bin"]}
        selected = {
            b["majority_genome"]
            for b in report["per_bin"]
            if b["majority_genome"]
            and b["completeness"] > NC_COMPLETENESS
            and 1.0 - b["purity"] < NC_CONTAMINATION
        }
        rows = {
            r.split("\t")[0]: r.split("\t")
            for r in (run_dir / "selection.tsv").read_text().splitlines()[1:]
        }
        pool = dict(candidates)

        def initial(members: np.ndarray) -> dict:
            q = quality(np.asarray(counts[members].sum(axis=0)).ravel(), counts.shape[1])
            score = dastool_score(q, params) if q.unique else float("-inf")
            return {
                "score": round(score, 4),
                "n50": n50(lengths[members]),
                "size": int(lengths[members].sum()),
                "completeness": round(q.completeness, 1),
                "contamination": round(q.contamination, 1),
            }

        genome_of = {c: g for c, g in truth.contig_genome.items()}
        lost = {}
        for g in sorted(best - selected):
            entry = next(x for x in report["per_genome"] if x["genome"] == g)
            label = entry["best_bin"]
            info = {"best_bin": label}
            if label in bins:
                b = bins[label]
                source = rows[label][1]
                info.update(
                    majority=b["majority_genome"],
                    completeness=round(b["completeness"], 3),
                    contamination=round(1.0 - b["purity"], 3),
                    source=source,
                    trimmed=rows[label][2] == "1",
                    source_initial=initial(pool[source]) if source in pool else None,
                )
            options = sorted(
                ((name, members, initial(members)) for name, gg, members in nc if gg == g),
                key=lambda t: (-t[2]["score"], -t[2]["n50"], -t[2]["size"], t[0]),
            )
            top_name, top_members, top = options[0]
            info["nc_candidates"] = len(options)
            info["best_nc_candidate"] = {"name": top_name, **top}
            src = info.get("source")
            if src in pool and info.get("source_initial"):
                s_members = pool[src]
                info["tie_break_subset"] = bool(
                    info["source_initial"]["score"] == top["score"]
                    and info["source_initial"]["n50"] > top["n50"]
                    and np.isin(s_members, top_members).all()
                )
                info["source_outscores_best_nc"] = bool(
                    info["source_initial"]["score"] > top["score"]
                )
                info["source_majority_is_genome"] = bool(
                    sum(lengths[i] for i in s_members if genome_of[ids[i]] == g)
                    > lengths[s_members].sum() / 2
                )
            lost[g] = info
        out[ds_id] = {"run_id": record["run_id"], "ceiling": len(best), "selected": len(selected),
                      "lost": lost}  # fmt: skip
        print(f"{ds_id}: {len(lost)} ceiling genomes lost in selection", flush=True)
    path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print("\n| Target | genome | best selected bin (source, trimmed) | its completeness / "
          "contamination | source score vs best NC candidate | tie-break subset |")
    print("| --- | --- | --- | --- | --- | --- |")
    for ds_id, r in out.items():
        for g, i in r["lost"].items():
            src = i.get("source_initial") or {}
            print(
                f"| {ds_id} | {g} | {i.get('source')} ({i.get('trimmed')}) | "
                f"{i.get('completeness')} / {i.get('contamination')} | "
                f"{src.get('score')} vs {i['best_nc_candidate']['score']} | "
                f"{i.get('tie_break_subset')} |"
            )


if __name__ == "__main__":
    main()
