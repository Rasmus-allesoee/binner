"""E063 step 1: where D041's default still loses, on the design sites (truth).

Reads `default63.py`'s cache. Three parts:
1. *The remaining ceiling.* Perfect recruitment into S4's bins (each unbinned contig of a
   genome copy joins the copy's largest bin, E062's rule) against the default. For each
   copy the ceiling makes NC and the default does not: whether its bin ends incomplete or
   contaminated, and where its missing bp are, by length band:
   - fused or recruited into another bin;
   - in a background component that was not fused, by the fusion test that refused the
     pair (shape, JSD, a shared marker family);
   - eligible and in no component;
   - not recruited, by R1's reason (best component, margin, deviance, marker).
2. *Fusion's pairs.* Every background component of the sample, paired with the bin it
   was fused into, or (if it was not fused) with the bin of its majority copy when that
   copy has one. Per pair: truth (same genome, strain, genus, distant), the plain and
   per-assembly EM depth shape and scale, 4-mer JSD, shared marker families, size, and the
   share of its bp R1 would accept into that bin if the component were not a competitor
   (`a`, with the default's margins).
3. *Calibration exposure* (truth-free): the leave-one-bin-out false accepts at the
   default's margins, by landing bin; and for each bin, its closest competitor in the
   sample (4-mer JSD, plain shape). Truth only labels which component pairs are strains.

Usage: .pixi/envs/default/bin/python experiments/E063-learned-recruiter/diag63.py SITE
Output: diag-<site>.json and diag-pairs-<site>.tsv next to this script.
"""

from __future__ import annotations

import json
import pickle
import sys
from collections import Counter, defaultdict

import numpy as np

import base63 as B
from common import component_majority, component_purity

REL = ("same genome", "strain", "same genus", "distant", "unknown")


def pair_stats(comp, q: int, j: int, eps: float = 0.05) -> dict:
    """Fusion's statistics for one pair (as binner.recruit.fuse), plain and EM columns."""
    half = comp.abund.shape[1] // 2
    out = {}
    for name, cols in (("plain", slice(0, half)), ("asm", slice(half, None))):
        aq, ab = comp.abund[q, cols] + eps, comp.abund[j, cols] + eps
        lr = np.log(aq / ab)
        w = np.sqrt(aq * ab)
        t = float((w * lr).sum() / w.sum())
        out[f"shape_{name}"] = float(np.sqrt((w * (lr - t) ** 2).sum() / w.sum()))
        out[f"scale_{name}"] = t
    fq, fb = np.exp(comp.logp[q]), np.exp(comp.logp[j])
    out["jsd"] = float(B.BR._jsd(fb[None, :], fq[None, :])[0])
    out["dup"] = int(((comp.families[j] > 0) & (comp.families[q] > 0)).sum())
    return out


def main(site: str) -> None:
    if site == B.HOLDOUT:
        raise SystemExit("Skin is the holdout: no diagnosis there")
    st = B.setup(site)
    with open(B.SCRATCH / site / "default.pkl", "rb") as fh:
        d = pickle.load(fh)
    v, U = st.v, st.U
    comp0, comp, fused = d["comp0"], d["comp"], d["fused"]
    extra = d["fused_rows"] | d["recruits"]
    best = B.best_bin(v)
    target = np.array([best.get(c, -1) if c >= 0 else -1 for c in v.copy])
    ceil = {int(i): int(target[i]) for i in np.flatnonzero((v.bin < 0) & (target >= 0))}
    _, base_pairs = B.score(v, v.binning())
    ceil_num, ceil_pairs = B.score(v, v.binning(ceil))
    _, def_pairs = B.score(v, v.binning(extra))
    missed = (ceil_pairs - def_pairs)
    print(f"{site}: ceiling {ceil_num['nc']} NC; default {d['numbers']['nc']}; the ceiling has "
          f"{len(missed)} NC copies the default lacks, the default {len(def_pairs - ceil_pairs)} "
          f"the ceiling lacks", flush=True)  # fmt: skip
    after = v.bin.copy()
    for r, b in extra.items():
        after[r] = b
    # Where each row sits before recruitment.
    comp_of = np.full(v.n, -1, dtype=np.int64)
    for k in np.flatnonzero(~comp0.is_bin):
        comp_of[comp0.members[k]] = k
    bin_comp0 = {int(b): k for k, b in enumerate(comp0.bin_index) if b >= 0}
    qrow = {int(r): i for i, r in enumerate(d["q"]["row"])}
    band_all = B.BR.band_of(v.lengths)
    margins = d["margins"]
    key_copy = {v.copy_origin[c]: c for c in range(len(v.copy_bp))}
    classes = Counter()
    miss = defaultdict(float)
    for pair in missed:
        c = key_copy[pair]
        b = best[c]
        m = after == b
        bp_in = v.lengths[m & (v.copy == c)].sum()
        compl = bp_in / v.copy_bp[c]
        cont = 1 - bp_in / v.lengths[m].sum()
        cls = ("contaminated" if compl > 0.9 else "both") if cont >= 0.05 else "incomplete"
        classes[cls] += 1
        if cls == "contaminated":
            continue
        for r in np.flatnonzero((v.copy == c) & (after != b) & (v.bin < 0)):
            bd = int(band_all[r])
            if r in d["fused_rows"]:
                place = "fused into another bin"
            elif r in d["recruits"]:
                place = "recruited into another bin"
            elif comp_of[r] >= 0:
                ps = pair_stats(comp0, comp_of[r], bin_comp0[b])
                why = [n for n, bad in (("shape", ps["shape_plain"] > 0.5),
                                        ("jsd", ps["jsd"] > 0.002), ("marker", ps["dup"] > 0))
                       if bad]  # fmt: skip
                place = "background, not fused: " + ("+".join(why) or "closer bin chosen")
            elif r < U.n_eligible and r not in qrow:
                place = "eligible, below min length"  # not expected
            else:
                i = qrow[r]
                bc = d["q"]["best"][i]
                if bc < 0:
                    place = "not recruited: no score"
                elif comp.bin_index[bc] != b:
                    kind = "a bin" if comp.is_bin[bc] else "background"
                    place = f"not recruited: best is {kind}"
                    if r < U.n_eligible:
                        place += " (eligible)"
                elif d["q"]["margin"][i] < margins.get(bd, np.inf):
                    place = "not recruited: margin"
                elif d["q"]["deviance"][i] > d["chi"]:
                    place = "not recruited: deviance"
                else:
                    place = "not recruited: marker"
            miss[(bd, place)] += v.lengths[r]
    print(f"  missed copies: {dict(classes)}", flush=True)
    by_place = defaultdict(float)
    for (bd, place), bp in miss.items():
        by_place[place] += bp
    for place, bp in sorted(by_place.items(), key=lambda t: -t[1]):
        bands = {int(bd): round(x / 1e6, 2) for (bd, p2), x in sorted(miss.items()) if p2 == place}
        print(f"  {place}: {bp / 1e6:.1f} Mb {bands}", flush=True)
    # 2. Fusion's pairs.
    maj0 = component_majority(v, comp0.members)
    rows_out = []
    noise0 = B.BR.fit_noise(U, comp0, B.BR.column_weights(U.depth.shape[1], "both"), st.params.seed)
    for s in np.unique(comp0.sample):
        bgs = np.flatnonzero(~comp0.is_bin & (comp0.sample == s))
        if not len(bgs):
            continue
        rows = np.concatenate([comp0.members[k] for k in bgs])
        excl = np.concatenate([np.full(len(comp0.members[k]), k) for k in bgs])
        sc = B.score_x(U, s, rows, comp0, noise0, st.params.tau, excl)
        band = B.BR.band_of(U.lengths[rows])
        need = np.array([margins.get(int(b), np.inf) for b in band])
        bestc = np.maximum(sc["best"], 0)
        ok = (sc["best"] >= 0) & comp0.is_bin[bestc] & (sc["margin"] >= need) & (
            sc["deviance"] <= d["chi"])
        for k in bgs:
            sel = excl == k
            if k in fused:
                j = fused[k]
                status = "fused"
            else:
                c = maj0[k]
                if c < 0 or c not in best or best[c] not in bin_comp0:
                    continue
                j = bin_comp0[best[c]]
                if comp0.sample[j] != s:
                    continue
                status = "not fused"
            bp = U.lengths[rows[sel]].astype(float)
            acc = ok[sel] & (sc["best"][sel] == j)
            rep_q = comp0.members[k][np.argmax(U.lengths[comp0.members[k]])]
            rep_j = comp0.members[j][np.argmax(U.lengths[comp0.members[j]])]
            maj_j = component_majority(v, [comp0.members[j]])[0]
            rel = int(B.relation(v, np.array([rep_q]), np.array([rep_j]))[0])
            if maj0[k] >= 0 and maj0[k] == maj_j:
                rel = 0
            elif maj0[k] >= 0 and maj_j >= 0 and v.copy_origin[maj0[k]][1] == v.copy_origin[maj_j][1]:
                rel = 0
            rows_out.append({
                "sample": int(s), "q": int(k), "bin": int(comp0.bin_index[j]), "status": status,
                "truth": REL[rel], "q_has_bin": bool(maj0[k] in best),
                "q_purity": round(component_purity(v, comp0.members[k]), 3),
                "q_bp": int(bp.sum()), "q_contigs": int(sel.sum()),
                "q_families": int((comp0.families[k] > 0).sum()),
                "a": round(float(bp[acc].sum() / bp.sum()), 3),
                "a_best_is_j": round(float(bp[sc["best"][sel] == j].sum() / bp.sum()), 3),
            } | {kk: round(vv, 4) if isinstance(vv, float) else vv
                 for kk, vv in pair_stats(comp0, k, j).items()})  # fmt: skip
    with open(B.HERE / f"diag-pairs-{site}.tsv", "w") as fh:
        keys = list(rows_out[0])
        fh.write("\t".join(keys) + "\n")
        for r in rows_out:
            fh.write("\t".join(str(r[k]) for k in keys) + "\n")
    summary = defaultdict(lambda: [0, 0.0])
    for r in rows_out:
        summary[(r["status"], r["truth"])][0] += 1
        summary[(r["status"], r["truth"])][1] += r["q_bp"] / 1e6
    print("  fusion pairs (count, Mb):", {f"{a}/{b}": [n, round(x, 1)]
                                          for (a, b), (n, x) in sorted(summary.items())})  # fmt: skip
    # 3. Calibration exposure (truth-free).
    cal = d["cal"]
    need = np.array([margins.get(int(b), np.inf) for b in cal["band"]])
    fa = cal["ok"] & (cal["margin"] >= need)
    land = Counter()
    for j, bp in zip(cal["best"][fa], cal["bp"][fa], strict=True):
        land[int(j)] += bp
    total = sum(land.values())
    top = sorted(land.values(), reverse=True)
    n_bins = int(comp.is_bin.sum())
    conc = {f"top{p}%": round(sum(top[: max(1, int(round(n_bins * p / 100)))]) / total, 3)
            for p in (1, 5, 10, 25)} if total else {}  # fmt: skip
    print(f"  false accepts at the default margins: {total / 1e6:.2f} Mb of "
          f"{cal['bp'].sum() / 1e6:.0f} Mb held out, on {len(land)} of {n_bins} bins; "
          f"concentration {conc}", flush=True)  # fmt: skip
    # Closest competitor per bin (after fusion), and truth labels of those pairs.
    majc = component_majority(v, comp.members)
    near = []
    freq = np.exp(comp.logp)
    half = comp.abund.shape[1] // 2
    for j in np.flatnonzero(comp.is_bin):
        others = np.flatnonzero((comp.sample == comp.sample[j]) & (np.arange(len(comp.sample)) != j))
        if not len(others):
            continue
        jsd = B.BR._jsd(freq[others], freq[j][None, :])
        aq, ab = comp.abund[others, :half] + 0.05, comp.abund[j, :half] + 0.05
        lr = np.log(aq / ab[None, :])
        w = np.sqrt(aq * ab[None, :])
        t = (w * lr).sum(axis=1) / w.sum(axis=1)
        shape = np.sqrt((w * (lr - t[:, None]) ** 2).sum(axis=1) / w.sum(axis=1))
        o = others[np.argmin(jsd)]
        same_species = False
        if majc[j] >= 0 and majc[o] >= 0:
            gj, go = v.copy_origin[majc[j]][1], v.copy_origin[majc[o]][1]
            rj = comp.members[j][0]
            ro = comp.members[o][0]
            same_species = gj != go and v.species[rj] >= 0 and v.species[rj] == v.species[ro]
        near.append({"bin": int(j), "fa_bp": float(land.get(int(j), 0.0)),
                     "jsd_min": float(jsd.min()), "shape_at_jsd_min": float(shape[np.argmin(jsd)]),
                     "strain_competitor": bool(same_species),
                     "competitor_is_bin": bool(comp.is_bin[o])})  # fmt: skip
    fa_strain = sum(n["fa_bp"] for n in near if n["strain_competitor"])
    print(f"  bins whose closest 4-mer competitor is a strain (truth): "
          f"{sum(n['strain_competitor'] for n in near)} of {len(near)}; they take "
          f"{fa_strain / max(total, 1):.2f} of the false-accept bp", flush=True)  # fmt: skip
    for lo, hi in ((0, 5e-4), (5e-4, 1e-3), (1e-3, 2e-3), (2e-3, 5e-3), (5e-3, 1)):
        sel = [n for n in near if lo <= n["jsd_min"] < hi]
        if sel:
            print(f"    closest JSD in [{lo}, {hi}): {len(sel)} bins, strain share "
                  f"{np.mean([n['strain_competitor'] for n in sel]):.2f}, false-accept share "
                  f"{sum(n['fa_bp'] for n in sel) / max(total, 1):.2f}", flush=True)  # fmt: skip
    out = {"ceiling": ceil_num["nc"], "default": d["numbers"]["nc"], "missed": dict(classes),
           "missing_mb": {f"{bd}|{p}": round(x / 1e6, 3) for (bd, p), x in sorted(miss.items())},
           "fa_total_mb": round(total / 1e6, 3), "fa_concentration": conc, "near": near}  # fmt: skip
    (B.HERE / f"diag-{site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
