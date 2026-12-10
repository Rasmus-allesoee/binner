"""E062 steps 2.2-2.3 and 3: run recruiters on the `sam` runs and score them (truth).

For each site and arm, the recruits are added to the run's bins and scored with the
harness's evaluator. Each recruit is also judged against truth:
- correct: the contig's genome copy is its new bin's majority copy;
- otherwise by the contig's genome against the bin's majority genome: another strain
  (same species), same genus, more distant, or no genome in truth; and by whether the
  contig's copy has a bin of its own in the sample.

Arms:
- `R0-t<t>`: E059's distance recruiter (`recruit.distance`), from 500 bp and from 1 kb;
- `R1-...`: the likelihood recruiter (`recruit.Likelihood` pieces), with its
  leave-one-bin-out margins at each alpha; grid over tau (composition temperature) and
  the depth columns used.

Usage: pixi run python experiments/E062-recruitment/arms.py ARM_SET [site ...]
  ARM_SET: r0 | r1grid | r1 (frozen settings, see FROZEN)
Output: arms-<set>-<site>.json next to this script; a summary on stdout.
"""

from __future__ import annotations

import json
import sys
import time
from collections import defaultdict

import numpy as np

import fragments as F
import recruit as R
from common import HERE, SCRATCH, SITES, best_bin, bin_majority, d51, load, relation, score

REL = ("same genome", "strain", "same genus", "distant", "no genome")


def judge(u, extra: dict, major: np.ndarray, has_bin: set) -> dict:
    """bp of recruits by category; precision (correct bp / recruited bp) by length band."""
    if not extra:
        return {"recruited": 0, "recruited_bp": 0, "precision_bp": None}
    rows = np.array(list(extra.keys()))
    bins = np.array([extra[i] for i in rows])
    target_copy = major[bins]
    # a representative row of the bin's majority copy, for taxonomy
    keys, first = np.unique(u.copy, return_index=True)
    first_row = dict(zip(keys.tolist(), first.tolist(), strict=True))
    rep = np.array([first_row.get(c, -1) if c >= 0 else -1 for c in target_copy])
    rel = relation(u, rows, rep)
    bp = u.lengths[rows].astype(np.float64)
    out = {"recruited": int(len(rows)), "recruited_bp": int(bp.sum()),
           "precision_bp": round(float(bp[rel == 0].sum() / bp.sum()), 4)}  # fmt: skip
    cats = defaultdict(float)
    for r, c, b in zip(rel, u.copy[rows], bp, strict=True):
        if r == 0:
            key = "correct"
        elif c < 0:
            key = "no genome"
        else:
            key = f"{REL[r]}, {'has a bin' if c in has_bin else 'no bin'}"
        cats[key] += b
    out["mb_by_category"] = {k: round(v / 1e6, 2) for k, v in sorted(cats.items())}
    band = R.band_of(u.lengths[rows])
    out["precision_by_band"] = {
        int(b): [round(float(bp[(band == b) & (rel == 0)].sum() / bp[band == b].sum()), 3),
                 round(float(bp[band == b].sum() / 1e6), 2)]
        for b in np.unique(band)
    }  # fmt: skip
    return out


def save_extra(u, name: str, extra: dict) -> None:
    """Keep a variant's recruits ({row: bin index}) for later analysis (scratch)."""
    path = SCRATCH / u.name / "extras"
    path.mkdir(parents=True, exist_ok=True)
    rows = np.array(list(extra), dtype=np.int64)
    np.savez(path / f"{name}.npz", rows=rows, bins=np.array([extra[i] for i in rows], dtype=np.int64))


def report(site, name, numbers, base, j):
    keep = ("nc", "nc_2kb", "mq", "purity", "assigned")
    print(f"{site} {name}: " + " ".join(f"{k}={numbers[k]}" for k in keep)
          + f" (base {base['nc']}) recruited {j.get('recruited_bp', 0) / 1e6:.1f} Mb "
          f"precision {j.get('precision_bp')}", flush=True)  # fmt: skip


def run_r0(u, base, major, has_bin) -> dict:
    out = {}
    for floor in (500, 1000):
        res = R.distance(u, min_length=floor)
        for t, extra in res.items():
            numbers, _ = score(u, u.binning(extra))
            j = judge(u, extra, major, has_bin)
            name = f"R0-t{t}-from{floor}"
            out[name] = numbers | j
            report(u.name, name, numbers, base, j)
    return out


COLUMNS = {"both": None, "plain": "plain", "asm": "asm", "both-half": "half"}
TAUS = (0.0, 0.1, 0.25, 0.5, 1.0)
ALPHAS = (0.005, 0.01, 0.02, 0.05, 0.1)
ALPHA_T = 0.01
FRAGMENTS = True  # calibrate bands below 1 kb on simulated fragments (else borrow)


def col_weight(d: int, kind: str | None) -> np.ndarray:
    w = np.ones(d)
    if kind == "plain":
        w[d // 2:] = 0
    elif kind == "asm":
        w[: d // 2] = 0
    elif kind == "half":
        w[:] = 0.5
    return w


def run_r1(u, base, major, has_bin, grid, extra_base: dict | None = None) -> dict:
    markers = d51.marker_counts(u.run)
    t0 = time.perf_counter()
    comp = R.components(u, markers)
    print(f"{u.name}: {int(comp.is_bin.sum())} bins, {int((~comp.is_bin).sum())} background "
          f"components in {time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip
    out = {}
    for cols, tau in grid:
        noise = R.fit_noise(u, comp, col_weight(u.depth.shape[1], COLUMNS[cols]))
        t0 = time.perf_counter()
        if FRAGMENTS:
            bank = F.build(u)
            ua = F.augmented(u, bank, F.simulate(u, bank, noise))
            cal = R.lobo(ua, comp, noise, tau, ALPHAS, ALPHA_T,
                         rows=np.flatnonzero(ua.bin >= 0))  # fmt: skip
        else:
            cal = R.lobo(u, comp, noise, tau, ALPHAS, ALPHA_T)
        rows = np.flatnonzero((u.bin < 0) & (u.lengths >= 500))
        sc = R.score_rows(u, comp, noise, tau, rows)
        chi = R.chi_limit(noise, ALPHA_T)
        for alpha in ALPHAS:
            extra = R.apply(u, comp, rows, sc, cal[alpha]["margin"], chi, markers)
            numbers, _ = score(u, u.binning(extra))
            if extra_base:  # judge recruits and fusion together, against the run's bins
                extra = extra_base | extra
            tag = "F+" if extra_base else ""
            save_extra(u, f"{tag}R1-{cols}-tau{tau}-a{alpha}{getattr(u, '_fusion_tag', '')}", extra)
            j = judge(u, extra, major, has_bin)
            name = f"R1-{cols}-tau{tau}-a{alpha}"
            out[name] = numbers | j | {"margins": cal[alpha]["margin"],
                                       "lobo_recall": cal[alpha]["recall"]}  # fmt: skip
            report(u.name, name, numbers, base, j)
        print(f"  noise NB size={np.round(noise.size[[0, -1]], 1).tolist()} "
              f"v_o={noise.v_o:.4f} bias={noise.bias:.1f}; "
              f"{time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip
    return out


FUSION_GRID = [(sh, js, dm, un) for sh in (0.1, 0.2, 0.3, 0.5) for js in (5e-4, 2e-3, 1e-2)
               for dm in ("d0", "d1", "das", "d1das") for un in (0.0,)]  # fmt: skip


def run_fusion(u, base, major, has_bin) -> dict:
    markers = d51.marker_counts(u.run)
    comp = R.components(u, markers)
    st = R.fusion_stats(u, comp, markers)
    out = {}
    for sh, js, dm, un in FUSION_GRID:
        extra = R.fuse(u, comp, st, sh, 10.0, js, dm, un)
        numbers, _ = score(u, u.binning(extra))
        j = judge(u, extra, major, has_bin)
        name = f"F-shape{sh}-jsd{js}-{dm}-u{un}"
        out[name] = numbers | j
        report(u.name, name, numbers, base, j)
    return out


def run_fusion_r1(u, base, major, has_bin, sh, js, dm, grid) -> dict:
    markers = d51.marker_counts(u.run)
    comp = R.components(u, markers)
    st = R.fusion_stats(u, comp, markers)
    fused = R.fuse(u, comp, st, sh, 10.0, js, dm)
    numbers, _ = score(u, u.binning(fused))
    j = judge(u, fused, major, has_bin)
    out = {f"F-shape{sh}-jsd{js}-{dm}": numbers | j}
    report(u.name, f"F-shape{sh}-jsd{js}-{dm}", numbers, base, j)
    v = R.with_recruits(u, fused)
    v._fusion_tag = f"-F{sh}-{js}-{dm}"
    save_extra(u, f"F-shape{sh}-jsd{js}-{dm}", fused)
    out |= {k.replace("R1-", "F+R1-"): val for k, val in run_r1(v, base, major, has_bin,
            grid, extra_base=fused).items()}  # fmt: skip
    return out


def main(arm_set: str, sites) -> None:
    for site in sites:
        u = load(site)
        base, _ = score(u, u.binning())
        major, _ = bin_majority(u)
        has_bin = set(best_bin(u))
        if arm_set == "r0":
            out = run_r0(u, base, major, has_bin)
        elif arm_set == "r1grid":
            grid = [(c, t) for c in ("both", "plain", "asm", "both-half") for t in TAUS]
            out = run_r1(u, base, major, has_bin, grid)
        elif arm_set == "fusion":
            out = run_fusion(u, base, major, has_bin)
        elif arm_set.startswith("fr1:"):  # fr1:<shape>:<jsd>:<dup>:<columns>/<tau>,...
            _, sh, js, dm, settings = arm_set.split(":")
            grid = [(c, float(t)) for c, t in (x.split("/") for x in settings.split(","))]
            out = run_fusion_r1(u, base, major, has_bin, float(sh), float(js), dm, grid)
        elif arm_set.startswith("r1list:"):  # r1list:<columns>/<tau>,<columns>/<tau>,...
            grid = [(c, float(t)) for c, t in (x.split("/") for x in arm_set[7:].split(","))]
            out = run_r1(u, base, major, has_bin, grid)
        elif arm_set.startswith("r1:"):  # r1:<columns>:<tau>, one grid point
            _, cols, tau = arm_set.split(":")
            out = run_r1(u, base, major, has_bin, [(cols, float(tau))])
        else:
            raise SystemExit(f"unknown arm set {arm_set}")
        path = HERE / f"arms-{arm_set.replace(':', '-').replace('/', '_').replace(',', '+')}-{site}.json"
        path.write_text(json.dumps({"run": u.record["run_id"], "base": base} | out, indent=1)
                        + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:] or SITES)
