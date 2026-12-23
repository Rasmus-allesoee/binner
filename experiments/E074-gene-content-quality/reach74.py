"""E074 stage 1 (Mac, offline): fidelity of `checkm2-counts`, selection reach, the truth ceiling.

Usage:
  python reach74.py fidelity            # cohort: our scorer against CheckM2's own report
  python reach74.py selection SITE      # SITE cohort or oral: best pool candidate inside each piece
  python reach74.py ceiling             # oral: truth-perfect cleaning of every piece

Outputs JSON beside this file (`*74-<site>.json`). Truth is read only to score Oral real.
Pieces under 200 kb are not scored, as the cards' protocol (`min_bin_bp`).
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

import lib74 as L
from cm2 import CheckM2

MIN_BIN_BP = 200_000
MODELS = L.SCRATCH / "checkm2-1.1.0"


def quality(comp, cont):
    return comp - 5 * cont


def nc(comp, cont):
    return (comp > 90) & (cont < 5)


def mq(comp, cont):
    return (comp > 50) & (cont < 10)


def score_pieces(model, run, pieces):
    keys = list(pieces)
    comp, cont, used = model.score(L.membership_of(run, [pieces[k] for k in keys]), run.ann)
    return {k: (float(a), float(b), str(u)) for k, a, b, u in zip(keys, comp, cont, used, strict=True)}


def bp(run, idx):
    return int(run.lengths[idx].sum())


def counts(run, scores, pieces, samples=None):
    sel = [k for k in scores if bp(run, pieces[k]) >= MIN_BIN_BP and (samples is None or k[1] in samples)]
    c = np.array([scores[k][0] for k in sel])
    k_ = np.array([scores[k][1] for k in sel])
    m = mq(c, k_)
    return {"nc": int(nc(c, k_).sum()), "mq": int(m.sum()), "q": float((c[m] - 5 * k_[m]).sum() / 100)}


def truth_eval(run, pieces):
    from binbench.metrics import evaluate_universes, summary
    from binbench.truth import load_truth

    if not hasattr(truth_eval, "truth"):
        truth_eval.truth = load_truth(L.SITES["oral"]["truth"])
    head, _ = evaluate_universes(
        L.binning(run, pieces), truth_eval.truth, min_bin_bp=MIN_BIN_BP, split_separator="C"
    )
    s = summary(head)
    return {k: s[k] for k in ("nc", "mq", "quality_sum", "bp_weighted_purity", "assigned_fraction")}


def fidelity() -> None:
    run = L.load("cohort")
    model = CheckM2(MODELS, threads=4)
    rows = json.load(open(L.SCRATCH / "cohort" / "metrics.json"))["rows"]
    keys = [tuple(r["bin"].split("|")) for r in rows]
    have = [k for k in keys if k in run.pieces]
    t = time.time()
    ours = score_pieces(model, run, {k: run.pieces[k] for k in have})
    secs = time.time() - t
    ref = {tuple(r["bin"].split("|")): r for r in rows}
    dc = np.array([ours[k][0] - ref[k]["completeness"] for k in have])
    dk = np.array([ours[k][1] - ref[k]["contamination"] for k in have])
    a = np.array([nc(ours[k][0], ours[k][1]) for k in have])
    b = np.array([nc(ref[k]["completeness"], ref[k]["contamination"]) for k in have])
    same_model = np.mean([ours[k][2] in ref[k]["model"].lower() for k in have])
    out = {
        "pieces": len(keys), "scored": len(have), "seconds": round(secs, 1),
        "median_abs_diff_completeness": float(np.median(np.abs(dc))),
        "median_abs_diff_contamination": float(np.median(np.abs(dk))),
        "p90_abs_diff_completeness": float(np.quantile(np.abs(dc), 0.9)),
        "p90_abs_diff_contamination": float(np.quantile(np.abs(dk), 0.9)),
        "mean_diff_completeness": float(dc.mean()), "mean_diff_contamination": float(dk.mean()),
        "nc_ours": int(a.sum()), "nc_checkm2": int(b.sum()), "nc_agree": float((a == b).mean()),
        "same_completeness_model": float(same_model),
    }  # fmt: skip
    print(json.dumps(out, indent=1))
    L.save_json(out, L.HERE / "fidelity74-cohort.json")


class Clusters:
    """Each Leiden run's clusters as contig index ranges (labels sorted once)."""

    def __init__(self, labels: np.ndarray) -> None:
        self.order = np.argsort(labels, axis=1, kind="stable")
        self.sorted = np.take_along_axis(labels, self.order, axis=1)

    def members(self, r: int, label: int) -> np.ndarray:
        a = np.searchsorted(self.sorted[r], label, side="left")
        b = np.searchsorted(self.sorted[r], label, side="right")
        return self.order[r, a:b]


def subset_candidates(run, clusters, piece, min_keep=0.6, inside=0.95):
    """Pool clusters lying inside the piece (>= `inside` of their bp) that keep at least
    `min_keep` of its bp, as the part inside the piece; distinct sets only."""
    pbp = run.lengths[piece].sum()
    in_piece = np.zeros(len(run.ids), dtype=bool)
    in_piece[piece] = True
    seen, out = set(), []
    for r in range(run.labels.shape[0]):
        for c in np.unique(run.labels[r, piece]):
            members = clusters.members(r, c)
            mbp = run.lengths[members].sum()
            part = np.sort(members[in_piece[members]])
            pb = run.lengths[part].sum()
            if pb < inside * mbp or pb < min_keep * pbp or len(part) == len(piece):
                continue
            key = hash(part.tobytes())
            if key not in seen:
                seen.add(key)
                out.append(part)
    return out


def selection(site: str) -> None:
    run = L.load(site)
    model = CheckM2(MODELS, threads=4)
    pieces = {k: v for k, v in run.pieces.items() if bp(run, v) >= MIN_BIN_BP}
    base = score_pieces(model, run, pieces)
    todo = [k for k, (c, k_, _) in base.items() if c > 70 and k_ >= 3]
    new = dict(pieces)
    newscore = dict(base)
    tried = 0
    clusters = Clusters(run.labels)
    for key in todo:
        cands = subset_candidates(run, clusters, pieces[key])
        if not cands:
            continue
        tried += len(cands)
        comp, cont, used = model.score(L.membership_of(run, cands), run.ann)
        q = quality(comp, cont)
        j = int(np.argmax(q))
        if q[j] >= quality(*base[key][:2]) + 1:
            new[key] = cands[j]
            newscore[key] = (float(comp[j]), float(cont[j]), str(used[j]))
    out = {"site": site, "pieces": len(pieces), "contaminated_considered": len(todo),
           "candidates_scored": tried,
           "replaced": sum(1 for k in pieces if new[k] is not pieces[k]),
           "before": counts(run, base, pieces), "after": counts(run, newscore, new)}  # fmt: skip
    if site == "cohort":
        out["held_out_before"] = counts(run, base, pieces, L.HELD_OUT)
        out["held_out_after"] = counts(run, newscore, new, L.HELD_OUT)
    else:
        out["truth_before"] = truth_eval(run, run.pieces)
        merged = dict(run.pieces)
        merged.update(new)
        out["truth_after"] = truth_eval(run, merged)
    print(json.dumps(out, indent=1))
    L.save_json(out, L.HERE / f"selection74-{site}.json")
    np.save(L.SCRATCH / site / "selection74.npy", np.array([(k, new[k]) for k in new], dtype=object),
            allow_pickle=True)  # fmt: skip


def ceiling() -> None:
    run = L.load("oral")
    clean, clean_known = {}, {}
    for key, idx in run.pieces.items():
        g = run.genome[idx]
        known = g >= 0
        if not known.any():
            clean[key] = clean_known[key] = idx
            continue
        w = np.bincount(g[known], weights=run.lengths[idx][known])
        main = int(np.argmax(w))
        clean[key] = idx[(g == main) | ~known]  # foreign contigs removed, unknown kept
        clean_known[key] = idx[g == main]  # unknown removed too
    out = {"before": truth_eval(run, run.pieces), "foreign_removed": truth_eval(run, clean),
           "foreign_and_unknown_removed": truth_eval(run, clean_known)}  # fmt: skip
    print(json.dumps(out, indent=1))
    L.save_json(out, L.HERE / "ceiling74-oral.json")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "fidelity":
        fidelity()
    elif cmd == "selection":
        selection(sys.argv[2])
    elif cmd == "ceiling":
        ceiling()
    else:
        raise SystemExit(__doc__)
