"""E062 step 2.1: the recruitment ceiling under the `sam` depth (truth).

Perfect recruitment, as E059's `recruit_oracle.py` defined it on D037's runs: every
unbinned contig of a genome copy (one genome in one sample) joins that copy's largest bin
among the bins whose majority copy it is. Contig sets: unbinned contigs >= 1 kb (v0's
eligible contigs that selection left out), contigs of 500-999 bp, and both. Scored by the
harness's evaluator. Also reported:
- the base run rescored (must equal the logged NC);
- the copies gained (NC pairs), and for them the bp each needed beyond its bin (the
  shortfall to 90% completeness) and the bp recruited into its bin;
- how the missed reachable copies split: a bin exists for the copy (recruitment can
  help) or not.

Usage: pixi run python experiments/E062-recruitment/ceiling.py [site ...]
Output: ceiling-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import json
import sys

import numpy as np

from common import HERE, SITES, best_bin, load, score

SETS = {
    "unbinned >= 1 kb": lambda u: u.eligible,
    "500-999 bp": lambda u: ~u.eligible,
    "unbinned >= 500 bp": lambda u: np.ones(u.n, dtype=bool),
}


def main(sites) -> None:
    for site in sites:
        u = load(site)
        base_binning = u.binning()
        base, base_pairs = score(u, base_binning)
        if base["nc"] != u.record["metrics"]["nc"]:
            raise SystemExit(f"{site}: rescored NC {base['nc']} != logged {u.record['metrics']['nc']}")
        best = best_bin(u)
        target = np.array([best.get(c, -1) if c >= 0 else -1 for c in u.copy])
        out = {"run": u.record["run_id"], "base": base, "copies_with_bin": len(best)}
        bp_in_bin = np.zeros(len(u.copy_bp))
        for i in np.flatnonzero((u.bin >= 0) & (u.copy >= 0)):
            if best.get(u.copy[i]) == u.bin[i]:
                bp_in_bin[u.copy[i]] += u.lengths[i]
        for name, chooser in SETS.items():
            m = chooser(u) & (u.bin < 0) & (target >= 0)
            extra = {int(i): int(target[i]) for i in np.flatnonzero(m)}
            numbers, pairs = score(u, u.binning(extra))
            gained = pairs - base_pairs
            lost = base_pairs - pairs
            # bp each gained copy needed (to 90%) and received.
            key_copy = {u.copy_origin[c]: c for c in range(len(u.copy_bp))}
            need, got = [], []
            for p in gained:
                c = key_copy.get(p)
                if c is None:
                    continue
                need.append(max(0.0, 0.9 * u.copy_bp[c] - bp_in_bin[c]))
                got.append(float(u.lengths[(target == best.get(c, -2)) & m &
                                           (u.copy == c)].sum()))  # fmt: skip
            out[name] = numbers | {
                "recruited_contigs": len(extra),
                "recruited_bp": int(u.lengths[m].sum()),
                "gained": len(gained), "lost": len(lost),
                "gained_need_bp_median": float(np.median(need)) if need else 0.0,
                "gained_got_bp_median": float(np.median(got)) if got else 0.0,
            }  # fmt: skip
            print(site, name, {k: out[name][k] for k in ("nc", "nc_2kb", "mq", "purity",
                  "recruited_contigs", "recruited_bp", "gained", "lost",
                  "gained_need_bp_median")}, "base", base["nc"], flush=True)  # fmt: skip
        # Unbinned bp by length band and by whether the contig's copy has a bin.
        band = u.band()
        unb = (u.bin < 0) & (u.copy >= 0)
        out["unbinned_mb"] = {
            "copy has a bin": [round(float(u.lengths[unb & (target >= 0) & (band == b)].sum())
                                     / 1e6, 1) for b in range(band.max() + 1)],
            "copy has no bin": [round(float(u.lengths[unb & (target < 0) & (band == b)].sum())
                                      / 1e6, 1) for b in range(band.max() + 1)],
            "no genome": round(float(u.lengths[(u.bin < 0) & (u.copy < 0)].sum()) / 1e6, 1),
        }  # fmt: skip
        print(site, "unbinned Mb by band", out["unbinned_mb"], flush=True)
        (HERE / f"ceiling-{site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:] or SITES)
