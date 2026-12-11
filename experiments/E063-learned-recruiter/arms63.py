"""E063 step 2: fusion and calibration arms with the likelihood recruiter (truth scores).

Arms (operating points are chosen on GI and Oral; Skin only for frozen arms):
- `r1t:<alpha_c>`: the default plus a 4-mer typicality gate. A contig may join a bin only
  if its 4-mer G statistic against the bin is within the bin's own members' and
  fragments' 1 - alpha_c quantile at its length band. The gate also applies in the
  leave-one-bin-out calibration, so the margins are re-set with it (`base63.run`).
- `f2grid`: fusion by recruitment, fusion only (no recruitment after it). For each
  background component q, R1 scores q's members with q removed from the competitors
  (all 20 depth columns, the default's tau). j* is the bin that is the best component
  for the largest share of q's bp (counting only members whose depth deviance passes R1's
  chi-square limit); a is that share. q joins j* if a >= f and the marker rule passes
  (`d0`: no shared family; `d1`: at most one; `d2`: at most two; `das`: DAS Tool's score of
  bin plus q at least the bin's; `d1das`: both). Optionally the default's plain-depth
  shape <= 0.5 and JSD <= 0.002 are also required (`+old`).
- `f2:<f>:<marker>[:old][:asm<s>][:t<alpha_c>]`: that fusion, then R1 (optionally with the
  gate); `f2nd:...` counts members without R1's deviance test (`nodev`).
- `fasm:<s>[:t<alpha_c>]`: the default's fusion with the per-assembly EM shape <= s too.
- `...:g<e1>-<e2>` on `default` or `fu`: grouped calibration (`base63.grouped_margins`),
  bins grouped by how many samples cover them (plain depth >= 1), cut at e1, e2.
- `fugrid`, `fu:<f>:<marker>:<s|None>[:t<alpha_c>]`: the union of F2nd and the default's
  fusion (its pairs with EM shape <= s), fusion only or then R1.

Usage: .pixi/envs/default/bin/python experiments/E063-learned-recruiter/arms63.py SITE ARM...
Output: arms-<site>.jsonl next to this script (one line per arm), a summary on stdout.
"""

from __future__ import annotations

import json
import pickle
import sys
import time

import numpy as np
from scipy import stats

import base63 as B
from diag63 import pair_stats

MARKERS = ("d0", "d1", "d2", "das", "d1das", "any")


def f2_stats(st: B.State, U, comp0) -> dict:
    """Per background component: j*, a (deviance-passing members), a without the deviance
    test, and the pair's marker and depth statistics. Cached per site."""
    path = B.SCRATCH / st.site / "f2stats.pkl"
    if path.exists():
        with open(path, "rb") as fh:
            return pickle.load(fh)
    t0 = time.perf_counter()
    p = st.params
    noise0 = B.BR.fit_noise(U, comp0, B.BR.column_weights(U.depth.shape[1], "both"), p.seed)
    chi = float(stats.chi2.ppf(1 - p.alpha_t, df=float(noise0.weight.sum())))
    out = {}
    for s in np.unique(comp0.sample):
        bgs = np.flatnonzero(~comp0.is_bin & (comp0.sample == s))
        if not len(bgs):
            continue
        rows = np.concatenate([comp0.members[k] for k in bgs])
        excl = np.concatenate([np.full(len(comp0.members[k]), k) for k in bgs])
        sc = B.score_x(U, s, rows, comp0, noise0, p.tau, excl)
        bp = U.lengths[rows].astype(np.float64)
        isbin = (sc["best"] >= 0) & comp0.is_bin[np.maximum(sc["best"], 0)]
        dev_ok = sc["deviance"] <= chi
        for k in bgs:
            sel = excl == k
            tot = bp[sel].sum()
            rec = {}
            for tag, good in (("", sel & isbin & dev_ok), ("nd_", sel & isbin)):
                if not good.any():
                    rec |= {f"{tag}j": -1, f"{tag}a": 0.0}
                    continue
                js, inv = np.unique(sc["best"][good], return_inverse=True)
                share = np.bincount(inv, weights=bp[good]) / tot
                j = int(js[np.argmax(share)])
                fc_q, fc_j = comp0.families[k], comp0.families[j]
                merged = B.BR._das_score(fc_j + fc_q) >= B.BR._das_score(fc_j)
                rec |= {f"{tag}j": j, f"{tag}a": float(share.max()), f"{tag}das_ok": bool(merged)}
                rec |= {f"{tag}{kk}": vv for kk, vv in pair_stats(comp0, k, j).items()}
            out[int(k)] = rec
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        pickle.dump(out, fh)
    print(f"{st.site}: fusion statistics for {len(out)} components in "
          f"{time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip
    return out


def marker_ok(s: dict, rule: str, t: str = "") -> bool:
    dup = s[f"{t}dup"]
    return {"d0": dup == 0, "d1": dup <= 1, "d2": dup <= 2, "das": s[f"{t}das_ok"],
            "d1das": dup <= 1 and s[f"{t}das_ok"], "any": True}[rule]  # fmt: skip


def f2_rule(fs: dict, f: float, marker: str, old: bool = False, asm: float | None = None,
            nodev: bool = False) -> dict:  # fmt: skip
    """`nodev`: j* and a count every member whose best component is a bin (no deviance)."""
    t = "nd_" if nodev else ""
    out = {}
    for k, s in fs.items():
        if s[f"{t}j"] < 0 or s[f"{t}a"] < f or not marker_ok(s, marker, t):
            continue
        if old and (s[f"{t}shape_plain"] > 0.5 or s[f"{t}jsd"] > 0.002):
            continue
        if asm is not None and s[f"{t}shape_asm"] > asm:
            continue
        out[k] = s[f"{t}j"]
    return out


def fasm_rule(st, U, comp0, s_max: float) -> dict:
    """The default's fusion, keeping pairs whose per-assembly EM shape is <= s_max."""
    fused = B.BR.fuse(comp0, st.params)
    return {q: j for q, j in fused.items() if pair_stats(comp0, q, j)["shape_asm"] <= s_max}


def union_rule(st, U, comp0, f: float, marker: str, s_max: float | None) -> dict:
    """F2nd(f, marker), plus the default's pairs (with EM shape <= s_max if given) for the
    components F2nd leaves alone."""
    out = f2_rule(f2_stats(st, U, comp0), f, marker, nodev=True)
    for q, j in B.BR.fuse(comp0, st.params).items():
        if q not in out and (s_max is None or pair_stats(comp0, q, j)["shape_asm"] <= s_max):
            out[q] = j
    return out


def fused_extra(comp0, fused: dict) -> dict:
    return {int(r): int(comp0.bin_index[j]) for q, j in fused.items() for r in comp0.members[q]}


def write(site: str, name: str, rec: dict) -> None:
    with open(B.HERE / f"arms-{site}.jsonl", "a") as fh:
        fh.write(json.dumps({"arm": name} | rec) + "\n")


def full(st, name: str, fuse_fn=None, alpha_c=None, groups=None) -> None:
    t0 = time.perf_counter()
    res = B.run(st, fuse_fn=fuse_fn, alpha_c=alpha_c, groups=groups)
    rec = B.evaluate(st, name, res.fused_rows | res.recruits)
    rec |= {"fused_components": len(res.fused), "fused_bp": int(sum(
        st.U.lengths[r] for r in res.fused_rows)), "recruited_contigs": len(res.recruits),
        "margins": {str(k): round(v, 2) for k, v in res.margins.items()},
        "limits": res.limits, "seconds": round(time.perf_counter() - t0)}  # fmt: skip
    write(st.site, name, rec)


def main(site: str, arms: list[str]) -> None:
    if site == B.HOLDOUT and not all(a.startswith("frozen") for a in arms):
        raise SystemExit("Skin is the holdout: only frozen arms")
    st = B.setup(site)
    for arm in arms:
        arm = arm.removeprefix("frozen:")  # Skin: frozen arms only (the note lists them)
        parts = arm.split(":")
        tag = [x for x in parts if x.startswith("t")]
        alpha_c = float(tag[0][1:]) if tag else None
        gtag = [x for x in parts if x.startswith("g")]
        groups = tuple(int(e) for e in gtag[0][1:].split("-")) if gtag else None
        if parts[0] == "default":
            full(st, arm, alpha_c=alpha_c, groups=groups)
        elif parts[0] == "r1t":
            full(st, arm, alpha_c=float(parts[1]))
        elif parts[0] == "f2grid":
            U = B.copy_universe(st.U)
            comp0 = B.BR.components(U, st.pool, st.markers, st.n_bins, st.params)
            fs = f2_stats(st, U, comp0)
            for nodev in (True, False):
                for f in (0.3, 0.5, 0.7, 0.9):
                    for marker in MARKERS:
                        for old in (False, True):
                            fused = f2_rule(fs, f, marker, old, nodev=nodev)
                            name = (f"F2{'nd' if nodev else ''}-only:{f}:{marker}"
                                    f"{':old' if old else ''}")  # fmt: skip
                            rec = B.evaluate(st, name, fused_extra(comp0, fused), quiet=True)
                            write(site, name, rec | {"fused_components": len(fused)})
                            print(f"{name}: nc={rec['nc']} purity={rec['purity']} fused "
                                  f"{rec['recruited_bp'] / 1e6:.1f} Mb precision "
                                  f"{rec['precision_bp']}", flush=True)  # fmt: skip
            fused = B.BR.fuse(comp0, st.params)
            rec = B.evaluate(st, "Fdefault-only", fused_extra(comp0, fused))
            write(site, "Fdefault-only", rec | {"fused_components": len(fused)})
            for s_max in (0.3, 0.5, 0.8):
                fused = fasm_rule(st, U, comp0, s_max)
                name = f"Fasm-only:{s_max}"
                rec = B.evaluate(st, name, fused_extra(comp0, fused))
                write(site, name, rec | {"fused_components": len(fused)})
        elif parts[0] == "fugrid":
            U = B.copy_universe(st.U)
            comp0 = B.BR.components(U, st.pool, st.markers, st.n_bins, st.params)
            for f in (0.5, 0.7, 0.9):
                for marker in ("d1", "d2"):
                    for s_max in (None, 0.8, 0.5, 0.3):
                        fused = union_rule(st, U, comp0, f, marker, s_max)
                        name = f"FU-only:{f}:{marker}:{s_max}"
                        rec = B.evaluate(st, name, fused_extra(comp0, fused), quiet=True)
                        write(site, name, rec | {"fused_components": len(fused)})
                        print(f"{name}: nc={rec['nc']} purity={rec['purity']} fused "
                              f"{rec['recruited_bp'] / 1e6:.1f} Mb precision "
                              f"{rec['precision_bp']}", flush=True)  # fmt: skip
        elif parts[0] == "fu":
            f, marker = float(parts[1]), parts[2]
            s_max = None if parts[3] == "None" else float(parts[3])
            full(st, arm, fuse_fn=lambda st_, U_, c_, f=f, m=marker, s=s_max:
                 union_rule(st_, U_, c_, f, m, s), alpha_c=alpha_c, groups=groups)  # fmt: skip
        elif parts[0] in ("f2", "f2nd"):
            f, marker, old = float(parts[1]), parts[2], "old" in parts
            asm = [float(x[3:]) for x in parts if x.startswith("asm")]
            nodev = parts[0] == "f2nd"

            def fuse_fn(st_, U_, comp0_, f=f, marker=marker, old=old, nodev=nodev, asm=asm):
                return f2_rule(f2_stats(st_, U_, comp0_), f, marker, old,
                               asm[0] if asm else None, nodev)  # fmt: skip

            full(st, arm, fuse_fn=fuse_fn, alpha_c=alpha_c)
        elif parts[0] == "fasm":
            s_max = float(parts[1])
            full(st, arm, fuse_fn=lambda st_, U_, c_, s=s_max: fasm_rule(st_, U_, c_, s),
                 alpha_c=alpha_c)  # fmt: skip
        else:
            raise SystemExit(f"unknown arm {arm}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])


def fusion_fn(arm: str):
    """The fuse_fn of a fusion arm name (`default` gives None: the default's rule)."""
    parts = arm.split(":")
    if parts[0] == "default":
        return None
    if parts[0] == "fu":
        f, marker = float(parts[1]), parts[2]
        s_max = None if parts[3] == "None" else float(parts[3])
        return lambda st_, U_, c_: union_rule(st_, U_, c_, f, marker, s_max)
    if parts[0] in ("f2", "f2nd"):
        f, marker, old = float(parts[1]), parts[2], "old" in parts
        return lambda st_, U_, c_: f2_rule(f2_stats(st_, U_, c_), f, marker, old,
                                           nodev=parts[0] == "f2nd")  # fmt: skip
    raise SystemExit(f"unknown fusion arm {arm}")
