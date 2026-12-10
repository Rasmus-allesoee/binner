"""E063: the learned recruiter's decisions, from `r2x.py`'s cached outputs (truth scores).

For each score (MSP, logit gap, maximum logit, logsumexp = -energy), gate and alpha:
- Calibration rows (held-out bins' members and fragments) whose network choice is a
  selected bin and that pass the gate are false accepts at score >= theta. Per length
  band, theta is the smallest with a bp-weighted false-accept rate <= alpha (as E062).
- An unbinned contig joins the network's choice if that is a selected bin, it passes the
  gate, its score is >= theta(band), and (eligible contigs) it shares no marker family
  with the bin.
Gates: `none`; `typ` (R1's depth deviance under the choice within R1's chi-square limit);
`comp` (its 4-mer G within the members' 95% limit at its band); `agree` (R1's best
component is the network's choice); and combinations joined by `+`.
The fusion arm's fused contigs are added first, as in the pipeline.

Usage: .pixi/envs/default/bin/python experiments/E063-learned-recruiter/r2rules.py SITE TAG
         [--only SCORE/GATE/ALPHA ...]
  TAG: the cache's tag (`fu_0.7_d2_0.3`, `fu_0.7_d2_0.3-oe`, ...)
Output: lines appended to r2-<site>.jsonl next to this script; a summary on stdout.
"""

from __future__ import annotations

import json
import sys

import numpy as np

import arms63 as A
import base63 as B

SCORES = ("msp", "gap", "maxlogit", "lse")
GATES = ("none", "typ", "comp", "agree", "typ+comp", "agree+typ", "agree+typ+comp")
ALPHAS = (0.005, 0.01, 0.02, 0.05, 0.1)


def gate_ok(z, pre: str, gate: str, band) -> np.ndarray:
    choice = z[f"{pre}choice"]
    ok = np.ones(len(choice), dtype=bool)
    for g in gate.split("+"):
        if g == "typ":
            ok &= z[f"{pre}dev"] <= float(z["chi"])
        elif g == "comp":
            ok &= z[f"{pre}g"] <= z["limits"][band]
        elif g == "agree":
            ok &= z[f"{pre}r1best"] == choice
    return ok


def thresholds(z, score: str, gate: str, alpha: float) -> np.ndarray:
    band = z["cal_band"]
    choice = z["cal_choice"]
    is_bin = (choice >= 0) & z["comp_is_bin"][np.maximum(choice, 0)]
    ok = is_bin & gate_ok(z, "cal_", gate, band)
    theta = np.full(6, np.nan)
    for b in range(6):
        m = band == b
        if m.sum() >= 200:
            theta[b] = B.BR._margin_for(z[f"cal_{score}"][m], ok[m], z["cal_bp"][m], alpha)
    measured = np.flatnonzero(~np.isnan(theta))
    for b in range(6):
        if np.isnan(theta[b]):
            theta[b] = theta[measured[np.argmin(np.abs(measured - b))]]
    return theta


def decide(st, comp, z, score: str, gate: str, theta) -> dict:
    rows = z["q_row"]
    band = B.BR.band_of(st.U.lengths[rows])
    choice = z["q_choice"]
    is_bin = (choice >= 0) & z["comp_is_bin"][np.maximum(choice, 0)]
    pre = {"choice": choice, "dev": z["q_dev"], "g": z["q_g"], "r1best": z["q_r1best"]}
    zz = {f"q_{k}": v for k, v in pre.items()} | {"chi": z["chi"], "limits": z["limits"]}
    ok = is_bin & gate_ok(zz, "q_", gate, band) & (z[f"q_{score}"] >= theta[band])
    out = {}
    m = st.markers
    for i, j in zip(rows[ok], choice[ok], strict=True):
        if i < st.U.n_eligible:
            fam = m.indices[m.indptr[i] : m.indptr[i + 1]]
            if (comp.families[j][fam] > 0).any():
                continue
        out[int(i)] = int(z["comp_bin_index"][j])
    return out


def main(site: str, tag: str, only: list[str]) -> None:
    if site == B.HOLDOUT and not only:
        raise SystemExit("Skin is the holdout: give the frozen rule with --only")
    st = B.setup(site)
    z = dict(np.load(B.SCRATCH / site / f"r2-{tag}.npz"))
    fusion = tag.split("-")[0].replace("_", ":")
    U = B.copy_universe(st.U)
    comp0 = B.BR.components(U, st.pool, st.markers, st.n_bins, st.params)
    fn = A.fusion_fn(fusion)
    fused = B.BR.fuse(comp0, st.params) if fn is None else fn(st, U, comp0)
    for qc, j in fused.items():
        U.bin[comp0.members[qc]] = comp0.bin_index[j]
    comp = B.BR.components(U, st.pool, st.markers, st.n_bins, st.params)
    fused_rows = {int(r): int(b) for r, b in z["fused_rows"]}
    if not np.array_equal(comp.bin_index, z["comp_bin_index"]):
        raise SystemExit("components differ from the cache")
    combos = ([tuple(x.split("/")) for x in only] if only else
              [(s, g, str(a)) for s in SCORES for g in GATES for a in ALPHAS])  # fmt: skip
    for score, gate, alpha in combos:
        theta = thresholds(z, score, gate, float(alpha))
        rec = decide(st, comp, z, score, gate, theta)
        name = f"R2[{tag}]:{score}/{gate}/{alpha}"
        res = B.evaluate(st, name, fused_rows | rec, quiet=True)
        print(f"{site} {name}: nc={res['nc']} purity={res['purity']} recruited={len(rec)} "
              f"precision={res['precision_bp']}", flush=True)  # fmt: skip
        with open(B.HERE / f"r2-{site}.jsonl", "a") as fh:
            fh.write(json.dumps({"arm": name, "theta": theta.round(4).tolist(),
                                 "recruited_contigs": len(rec)} | res) + "\n")  # fmt: skip


if __name__ == "__main__":
    args = sys.argv[1:]
    only = args[args.index("--only") + 1 :] if "--only" in args else []
    main(args[0], args[1], only)
