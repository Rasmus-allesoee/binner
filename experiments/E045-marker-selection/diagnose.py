"""E045 diagnostics, computed with truth after the selections were made.

For each selection (pool x selector), under the card protocol (200 kb bins):
- where its NC genomes come from, and NC genomes beyond the union;
- why it misses union genomes: every NC input bin failed the marker score or
  filter (`marker estimate`), DAS Tool trimmed the NC bin below NC (`trimmed`),
  or an overlapping bin was taken first and that bin was NC itself
  (`conflict between NC bins`) or not (`selection error`);
- how much input DNA the selection leaves unbinned.

For the input bins of each pool (at least 200 kb), how well the marker
evidence separates truth-NC bins from the rest: the ROC AUC of each selector's
initial score, the precision and recall of the marker NC call (completeness
> 90%, contamination < 5%), and the agreement of marker completeness and
contamination with truth.

Inputs: data/dlbinner-oral-pooled/ (truth, input bins), runs/E045-marker-selection/
(selections and per-bin marker quality from marker_select.py) and ceiling.json.
Output: diagnostics.json next to this script and Markdown on stdout.

Usage: pixi run python experiments/E045-marker-selection/diagnose.py
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.io import read_bins

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = REPO / "data" / "dlbinner-oral-pooled"
RUNS = REPO / "runs" / "E045-marker-selection"
MIN_BIN_BP = 200_000
OUTPUTS = {
    "E032": "e032-post.tsv",
    "E040": "e040-taxonomy-post.tsv",
    "SB": "semibin2-native.tsv",
    "SBpre": "semibin2-prerecluster.tsv",
}
POOLS = {"primary": ("E032", "SB", "SBpre"), "secondary": ("E040", "SB", "SBpre")}
METHODS = ("dastool", "binette")
ELIGIBLE = {
    "dastool": lambda q: q["score"] >= 0.5,
    "binette": lambda q: q["completeness"] >= 40 and q["contamination"] <= 10,
}


def is_nc(b: dict) -> bool:
    return bool(b["majority_genome"]) and b["completeness"] > 0.9 and 1 - b["purity"] < 0.05


def members(binning: dict[str, str], prefix: str = "") -> dict[str, set[str]]:
    out: dict[str, set[str]] = defaultdict(set)
    for contig, label in binning.items():
        out[prefix + label].add(contig)
    return dict(out)


def read_candidates(path: Path) -> dict[str, dict]:
    rows = {}
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            rows[fields[0]] = {k: float(v) for k, v in zip(header[1:], fields[1:], strict=True)}
    return rows


def main() -> None:
    truth = load_truth(DATA / "truth.tsv")
    fragment = {
        g["genome"]
        for g in evaluate({}, truth)["per_genome"]
        if g["longest_contig_fraction"] <= 0.9
    }
    inputs, input_eval = {}, {}
    for name, file in OUTPUTS.items():
        binning = read_bins(DATA / "bins" / file)
        inputs[name] = members(binning, f"{name}:")
        report = evaluate(binning, truth, min_bin_bp=MIN_BIN_BP)
        input_eval[name] = {f"{name}:{b['bin']}": b for b in report["per_bin"]}
    ceiling = json.loads((HERE / "ceiling.json").read_text())
    out: dict = {"selections": {}, "discrimination": {}}

    for pool, sources in POOLS.items():
        pool_bins = {k: v for s in sources for k, v in inputs[s].items()}
        pool_eval = {k: v for s in sources for k, v in input_eval[s].items()}
        nc_inputs: dict[str, list[str]] = defaultdict(list)
        for name, b in pool_eval.items():
            if is_nc(b):
                nc_inputs[b["majority_genome"]].append(name)
        union = set(nc_inputs)
        assert len(union) == ceiling[f"{pool} | primary"]["union"]
        input_contigs = set().union(*pool_bins.values())

        # One marker table for every input bin with markers (Binette's own table
        # merges identical contig sets, which would hide duplicates' scores).
        quality = read_candidates(RUNS / f"{pool}-candidates-dastool.tsv")
        for method in METHODS:
            cand = {
                n: dict(
                    q,
                    score=q["score"]
                    if method == "dastool"
                    else q["completeness"] - 2 * q["contamination"],
                )
                for n, q in quality.items()
            }
            meta = json.loads((RUNS / f"{pool}-{method}.json").read_text())
            trimmed = {b["bin"] for b in meta["bins"] if b.get("trimmed")}
            selection = read_bins(RUNS / f"{pool}-{method}.tsv")
            sel_bins = members(selection)
            report = evaluate(selection, truth, min_bin_bp=MIN_BIN_BP)
            sel_eval = {b["bin"]: b for b in report["per_bin"]}
            sel_nc = {b["majority_genome"]: name for name, b in sel_eval.items() if is_nc(b)}
            owner = {c: name for name, cs in sel_bins.items() for c in cs}

            origin = Counter()
            for name in sel_nc.values():
                kind = name.split("(")[0] if "(" in name else name.split(":")[0]
                origin[kind + (" trimmed" if name in trimmed else "")] += 1
            losses, examples, detail = Counter(), defaultdict(list), []
            for g in sorted(union - set(sel_nc)):
                reason = None
                for name in nc_inputs[g]:
                    if name in sel_bins:
                        reason = "trimmed"
                eligible = [n for n in nc_inputs[g] if n in cand and ELIGIBLE[method](cand[n])]
                if reason is None and not eligible:
                    worst = [cand.get(n) for n in nc_inputs[g]]
                    low = all(q is None or q["completeness"] <= 90 for q in worst)
                    reason = (
                        "marker estimate: completeness" if low else "marker estimate: contamination"
                    )
                if reason is None:
                    taken = {owner[c] for n in eligible for c in pool_bins[n] if c in owner}
                    nc_taken = [t for t in taken if t in sel_eval and is_nc(sel_eval[t])]
                    if nc_taken:
                        reason = "conflict between NC bins"
                    else:
                        same = [
                            t
                            for t in taken
                            if t in sel_eval and sel_eval[t]["majority_genome"] == g
                        ]
                        reason = "selection error: " + (
                            "a worse bin of the same genome"
                            if same
                            else "a bin led by another genome"
                        )
                    best = max(eligible, key=lambda n: cand[n]["score"])
                    detail.append(
                        {
                            "genome": g,
                            "fragment_required": g in fragment,
                            "reason": reason,
                            "nc_bin": best,
                            "nc_bin_marker": {
                                k: cand[best][k] for k in ("score", "completeness", "contamination")
                            },
                            "nc_bin_truth": {
                                k: round(pool_eval[best][k], 3) for k in ("completeness", "purity")
                            },
                            "taken": [
                                {
                                    "bin": t,
                                    "majority_is_genome": sel_eval[t]["majority_genome"] == g
                                    if t in sel_eval
                                    else None,
                                    "truth": {
                                        k: round(sel_eval[t][k], 3)
                                        for k in ("completeness", "purity")
                                    }
                                    if t in sel_eval
                                    else "below 200 kb",
                                    "marker": {
                                        k: v
                                        for k, v in next(
                                            (b for b in meta["bins"] if b["bin"] == t), {}
                                        ).items()
                                        if k
                                        in ("score", "completeness", "contamination", "trimmed")
                                    },
                                }
                                for t in sorted(taken)
                            ],
                        }
                    )
                losses[reason] += 1
                examples[reason].append(g)
            beyond = sorted(set(sel_nc) - union)
            selected_contigs = set(selection)
            dropped = input_contigs - selected_contigs
            dropped_bp = sum(truth.contig_length[c] for c in dropped)
            scored = [b for b in report["per_bin"]]
            impure_bp = sum(b["bp"] for b in scored if b["purity"] < 0.9)
            out["selections"][f"{pool}-{method}"] = {
                "nc": len(sel_nc),
                "nc_fragment_required": len(set(sel_nc) & fragment),
                "nc_single_capable": len(set(sel_nc) - fragment),
                "union": len(union),
                "union_recovered": len(union & set(sel_nc)),
                "beyond_union": len(beyond),
                "beyond_union_fragment_required": len(set(beyond) & fragment),
                "nc_origin": dict(origin),
                "missed_union": dict(losses),
                "missed_union_fragment_required": {
                    k: len(set(v) & fragment) for k, v in examples.items()
                },
                "missed_examples": {k: v[:10] for k, v in examples.items()},
                "missed_detail": detail,
                "selected_bins_scored": len(scored),
                "selected_bins_not_nc": sum(1 for b in scored if not is_nc(b)),
                "bp_share_in_bins_purity_lt_0.9": impure_bp / sum(b["bp"] for b in scored),
                "input_bp_left_unbinned": dropped_bp,
                "input_bp": sum(truth.contig_length[c] for c in input_contigs),
            }

            # Discrimination over input bins >= 200 kb (scored by the harness).
            names = sorted(pool_eval)
            labels = np.array([is_nc(pool_eval[n]) for n in names])
            floor = min(q["score"] for q in cand.values()) - 1
            scores = np.array([cand[n]["score"] if n in cand else floor for n in names])
            have = [n for n in names if n in cand]
            comp_m = np.array([cand[n]["completeness"] for n in have])
            cont_m = np.array([cand[n]["contamination"] for n in have])
            comp_t = np.array([100 * pool_eval[n]["completeness"] for n in have])
            cont_t = np.array([100 * (1 - pool_eval[n]["purity"]) for n in have])
            called = np.array([(comp_m[i] > 90) and (cont_m[i] < 5) for i in range(len(have))])
            true_nc = np.array([is_nc(pool_eval[n]) for n in have])
            by_source = {}
            for s in sources:
                idx = [i for i, n in enumerate(names) if n.startswith(s + ":")]
                if labels[idx].any() and not labels[idx].all():
                    by_source[s] = round(float(roc_auc_score(labels[idx], scores[idx])), 3)
            out["discrimination"][f"{pool}-{method}"] = {
                "input_bins": len(names),
                "truth_nc": int(labels.sum()),
                "auc": round(float(roc_auc_score(labels, scores)), 3),
                "auc_by_source": by_source,
                "marker_nc_called": int(called.sum()),
                "marker_nc_precision": round(float((called & true_nc).sum() / called.sum()), 3),
                "marker_nc_recall": round(float((called & true_nc).sum() / true_nc.sum()), 3),
                "spearman_completeness": round(float(spearmanr(comp_m, comp_t).statistic), 3),
                "spearman_contamination": round(float(spearmanr(cont_m, cont_t).statistic), 3),
                "median_abs_error_completeness_pp": round(
                    float(np.median(np.abs(comp_m - comp_t))), 1
                ),
                "median_abs_error_contamination_pp": round(
                    float(np.median(np.abs(cont_m - cont_t))), 1
                ),
                "truth_nc_marker_completeness_median": round(float(np.median(comp_m[true_nc])), 1),
                "truth_nc_marker_contamination_median": round(float(np.median(cont_m[true_nc])), 1),
            }

    (HERE / "diagnostics.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print("## Selections (card protocol)\n")
    print("| Selection | NC | single | frag | union recovered | beyond union | origin of NC bins |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | --- |")
    for k, v in out["selections"].items():
        print(
            f"| {k} | {v['nc']} | {v['nc_single_capable']} | {v['nc_fragment_required']} | "
            f"{v['union_recovered']}/{v['union']} | {v['beyond_union']} "
            f"({v['beyond_union_fragment_required']} frag) | {v['nc_origin']} |"
        )
    print("\n## Missed union genomes\n")
    for k, v in out["selections"].items():
        print(k, v["missed_union"], "frag:", v["missed_union_fragment_required"])
        print(
            "   not-NC selected bins:",
            v["selected_bins_not_nc"],
            "of",
            v["selected_bins_scored"],
            "| bp share purity<0.9:",
            round(v["bp_share_in_bins_purity_lt_0.9"], 3),
            "| input bp left unbinned:",
            v["input_bp_left_unbinned"],
            "of",
            v["input_bp"],
        )
    print("\n## Discrimination (input bins >= 200 kb)\n")
    for k, v in out["discrimination"].items():
        print(k, v)


if __name__ == "__main__":
    main()
