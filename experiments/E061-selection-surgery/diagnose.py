"""E061 step 1: why v0 loses genomes its pool already holds (truth, dev sites only).

For one multi-split dev site and a baseline (`common.BASELINES`):
1. Reproduction: DAS Tool replayed on the run's pool gives exactly the run's bins.
2. Selection ceiling: E051's `ceilings`, the most distinct genomes (and pairs) that
   disjoint whole NC candidates recover, against the replay.
3. Each "in pool, not selected" copy: its NC candidates' marker quality (the best by
   DAS Tool score) against the selected bin that took most of its bp. The reason is
   "same copy" (selection kept a worse version of this copy), "other copy" (a bin
   whose majority is another copy took part of it) or "unselected" (no kept bin took
   its contigs).
4. Each "contaminated" copy: its best-covering candidate (>= 200 kb), the largest other
   copy in it (bp share, contig count, median length, same species), the candidate's
   marker completeness and contamination, and whether C1 (SemiBin2's split) in v0's
   features, TNF only or depth only leaves an NC part.
5. Surgery ceiling: every distinct candidate >= 200 kb also enters the pool cleaned to
   its majority copy's contigs; DAS Tool on that pool, and its selection ceiling.

Usage: pixi run python experiments/E061-selection-surgery/diagnose.py SITE [--baseline sam]
Output: diagnose-<baseline>-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from collections import Counter, defaultdict

import common as C
import numpy as np
from scipy import sparse
from surgery import semibin_split

from binner.select import dastool_score, quality


def distinct_candidates(site, min_bp: int) -> tuple[list[str], list[np.ndarray]]:
    names, members, seen = [], [], set()
    for name, m in site.pool:
        m = np.sort(np.asarray(m, dtype=np.int64))
        key = m.tobytes()
        if key in seen or site.lengths[m].sum() < min_bp:
            continue
        seen.add(key)
        names.append(name)
        members.append(m)
    return names, members


def copy_bp_matrix(site, members: list[np.ndarray]) -> sparse.csc_matrix:
    """bp of each copy (column; the last column is unknown) in each candidate (row)."""
    sizes = np.array([len(m) for m in members])
    indptr = np.concatenate([[0], np.cumsum(sizes)])
    idx = np.concatenate(members)
    m = sparse.csr_matrix((site.lengths[idx].astype(np.float64), idx, indptr),
                          shape=(len(members), len(site.lengths)))  # fmt: skip
    n_copies = len(site.copies)
    col = np.where(site.copy >= 0, site.copy, n_copies)
    ind = sparse.csr_matrix((np.ones(len(col)), (np.arange(len(col)), col)),
                            shape=(len(col), n_copies + 1))  # fmt: skip
    return (m @ ind).tocsc()


def marker_view(site, members: np.ndarray, params) -> dict:
    q = quality(C.family_counts(site, members), site.n_families)
    return {"completeness": round(q.completeness, 1), "contamination": round(q.contamination, 1),
            "score": round(dastool_score(q, params), 4) if q.unique else None,
            "bp": int(site.lengths[members].sum()), "contigs": len(members)}  # fmt: skip


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("--baseline", default="sam", choices=sorted(C.BASELINES))
    a = p.parse_args()
    t0 = time.perf_counter()
    site = C.load(a.site, a.baseline)
    run, params = site.run, site.run.params()
    min_bp = run.config.min_bin_bp
    out: dict = {"site": a.site, "baseline": a.baseline, "run": run.record["run_id"]}

    # 1. Reproduction and the baseline's classes.
    out["baseline_numbers"] = C.reproduce(site)
    binning, kept = C.replay(site, site.pool)
    classes = C.loss_classes(site, binning, a.baseline)
    out["classes"] = dict(Counter(classes.values()))
    nc_genomes = {g for (_, g), v in classes.items() if v == "NC"}
    print(a.site, out["baseline_numbers"], out["classes"], flush=True)

    # 2. Selection ceiling.
    nc, _ = C.d51.candidate_table(run, site.pool, site.split_truth, site.origin, min_bp)
    genomes, pairs = C.d51.ceilings(nc, len(run.ids))
    out["selection_ceiling"] = {"nc": genomes, "pairs": pairs,
                                "replay_nc": out["baseline_numbers"]["nc"]}  # fmt: skip
    print("selection ceiling", out["selection_ceiling"], flush=True)

    # 3. "In pool, not selected" copies.
    owner = np.full(len(run.ids), -1)
    for b, s in enumerate(kept):
        owner[s.contigs] = b
    kept_q = [C.truth_quality(site, s.contigs) for s in kept]
    by_pair = defaultdict(list)
    for name, pair, members in nc:
        by_pair[pair].append((name, np.sort(members)))
    rows = []
    for pair, cls in classes.items():
        if cls != "in pool, not selected":
            continue
        cands = [(marker_view(site, m, params), n, m) for n, m in by_pair[pair]]
        cands.sort(key=lambda t: -(t[0]["score"] or -9))
        mv, name, members = cands[0]
        tq = C.truth_quality(site, members)
        took = owner[members]
        bp = np.bincount(took[took >= 0], weights=site.lengths[members][took >= 0],
                         minlength=len(kept)) if (took >= 0).any() else np.zeros(1)  # fmt: skip
        row = {"pair": list(pair), "genome_nc_elsewhere": pair[1] in nc_genomes,
               "nc_candidate": {"name": name, "marker": mv,
                                "truth": {k: round(v, 4) if isinstance(v, float) else v
                                          for k, v in tq.items()}},
               "nc_candidates": len(cands),
               "estimated_nc": mv["completeness"] >= 90 and mv["contamination"] <= 5,
               "share_unselected": round(float(site.lengths[members][took < 0].sum()
                                               / site.lengths[members].sum()), 4)}  # fmt: skip
        if (took >= 0).any():
            total = site.lengths[members].sum()
            b = int(np.argmax(bp))
            w, wq = kept[b], kept_q[b]
            same = wq["copy"] == tq["copy"]
            row["winner"] = {"name": w.name, "score": round(w.score, 4),
                             "completeness": round(w.quality.completeness, 1),
                             "contamination": round(w.quality.contamination, 1),
                             "bp": int(w.size), "trimmed": w.trimmed,
                             "share_of_candidate": round(float(bp[b] / total), 4),
                             "truth": {k: round(v, 4) if isinstance(v, float) else v
                                       for k, v in wq.items()},
                             "estimated_nc": w.quality.completeness >= 90
                             and w.quality.contamination <= 5}  # fmt: skip
            row["reason"] = "same copy" if same else "other copy"
            if same:
                row["same_copy_fault"] = ("contaminated" if wq["contamination"] >= 0.05
                                          else "incomplete")  # fmt: skip
        else:
            row["reason"] = "unselected"
        rows.append(row)
    out["in_pool"] = rows
    summary = Counter(r["reason"] + ("/" + r["same_copy_fault"] if "same_copy_fault" in r else "")
                      for r in rows)  # fmt: skip
    out["in_pool_summary"] = {
        "pairs": len(rows), "reasons": dict(summary),
        "genomes_not_nc_anywhere": len({r["pair"][1] for r in rows
                                        if not r["genome_nc_elsewhere"]}),
        "nc_candidate_estimated_nc": sum(r["estimated_nc"] for r in rows),
        "winner_estimated_nc": sum(r.get("winner", {}).get("estimated_nc", False) for r in rows),
        "winner_scored_higher": sum(r.get("winner", {}).get("score", -9)
                                    >= (r["nc_candidate"]["marker"]["score"] or -9) for r in rows),
    }  # fmt: skip
    print("in pool, not selected", out["in_pool_summary"], flush=True)

    # 4. "Contaminated" copies.
    names, members = distinct_candidates(site, min_bp)
    bpm = copy_bp_matrix(site, members)
    n_copies = len(site.copies)
    copy_of = {pair: i for i, pair in enumerate(site.copies)}
    table = C.hr.marker_table(run)
    species = {}
    with open(C.hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == a.site:
                species[rec["genome_id"]] = rec["species_taxid"]
    spaces = {"v0": np.hstack([site.tnf, site.dep]), "tnf": site.tnf, "depth": site.dep}
    rows = []
    for pair, cls in classes.items():
        if cls != "contaminated":
            continue
        j = copy_of[pair]
        col = bpm.getcol(j)
        if col.nnz == 0:
            continue
        r = col.indices[np.argmax(col.data)]
        cand = members[r]
        bp_row = bpm.getrow(r).toarray().ravel()
        mine = bp_row[j]
        bp_row[j] = 0
        other = int(np.argmax(bp_row))
        oc = cand[site.copy[cand] == other] if other < n_copies else cand[site.copy[cand] < 0]
        partner = site.copies[other] if other < n_copies else ("?", "unknown")
        mv = marker_view(site, cand, params)
        fam_mine = C.family_counts(site, cand[site.copy[cand] == j]) > 0
        fam_other = C.family_counts(site, oc) > 0
        row = {"pair": list(pair), "genome_nc_elsewhere": pair[1] in nc_genomes,
               "candidate": names[r], "marker": mv,
               "cover": round(float(mine / site.copy_bp[j]), 4),
               "contamination": round(float(1 - mine / (bp_row.sum() + mine)), 4),
               "partner": {"genome": partner[1],
                           "share": round(float(bp_row[other] / (bp_row.sum() + mine)), 4),
                           "contigs": int(len(oc)),
                           "median_length": int(np.median(site.lengths[oc])) if len(oc) else 0,
                           "same_species": species.get(pair[1]) is not None
                           and species.get(pair[1]) == species.get(partner[1]),
                           "families": int(fam_other.sum()),
                           "families_shared": int((fam_other & fam_mine).sum())},
               "c1": {}}  # fmt: skip
        for space, x in spaces.items():
            parts = semibin_split(table, x, site.lengths, cand)
            best = None
            for part in parts:
                q = C.truth_quality(site, part)
                if q["copy"] == j and (best is None or q["completeness"] > best["completeness"]):
                    best = q
            row["c1"][space] = {"k": len(parts),
                                "nc": bool(best and C.is_nc(best)),
                                "best": None if best is None
                                else {k: round(v, 4) for k, v in best.items()
                                      if k != "copy"}}  # fmt: skip
        rows.append(row)
    out["contaminated"] = rows

    def med(key: str) -> float | None:
        return float(np.median([r["partner"][key] for r in rows])) if rows else None

    out["contaminated_summary"] = {
        "pairs": len(rows),
        "genomes_not_nc_anywhere": len({r["pair"][1] for r in rows
                                        if not r["genome_nc_elsewhere"]}),
        "partner_same_species": sum(r["partner"]["same_species"] for r in rows),
        "partner_share_median": med("share"),
        "partner_contigs_median": med("contigs"),
        "partner_median_length_median": med("median_length"),
        "marker_contamination_over_5": sum(r["marker"]["contamination"] > 5 for r in rows),
        "partner_without_markers": sum(r["partner"]["families"] == 0 for r in rows),
        "c1_split_at_all": {s: sum(r["c1"][s]["k"] > 1 for r in rows) for s in spaces},
        "c1_nc": {s: sum(r["c1"][s]["nc"] for r in rows) for s in spaces},
    }  # fmt: skip
    print("contaminated", out["contaminated_summary"], flush=True)

    # 5. Surgery ceiling: truth-cleaned candidates beside the pool.
    cleaned = []
    for name, m in zip(names, members, strict=True):
        q = C.truth_quality(site, m)
        if q["copy"] < 0:
            continue
        keep = m[site.copy[m] == q["copy"]]
        if len(keep) < len(m) and site.lengths[keep].sum() >= min_bp:
            cleaned.append(("X." + name, keep))
    pool = site.pool + cleaned
    b2, _ = C.replay(site, pool)
    numbers, _ = C.score(site, b2)
    nc2, _ = C.d51.candidate_table(run, pool, site.split_truth, site.origin, min_bp)
    g2, p2 = C.d51.ceilings(nc2, len(run.ids))
    out["surgery_ceiling"] = {"cleaned_candidates": len(cleaned), "dastool": numbers,
                              "selection_ceiling": {"nc": g2, "pairs": p2}}  # fmt: skip
    print("surgery ceiling", out["surgery_ceiling"], flush=True)
    out["seconds"] = round(time.perf_counter() - t0)
    path = C.HERE / f"diagnose-{a.baseline}-{a.site}.json"
    path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
