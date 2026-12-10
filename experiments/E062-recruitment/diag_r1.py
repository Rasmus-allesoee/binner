"""E062 diagnosis of the likelihood recruiter (truth; design sites).

For one setting (columns, tau, alpha), where do contigs whose genome copy has a bin
(targets) fail: their best component is another bin, a background component (and whose
majority copy it holds), or their bin wins but the margin, the depth deviance or a marker
conflict refuses them. And the same for non-target contigs that would be accepted.

Usage: pixi run python experiments/E062-recruitment/diag_r1.py SITE COLUMNS TAU ALPHA
"""

from __future__ import annotations

import json
import sys
from collections import Counter

import numpy as np

import recruit as R
from arms import ALPHA_T, col_weight
from common import HERE, best_bin, bin_majority, d51, load


def main(site, cols, tau, alpha) -> None:
    u = load(site)
    markers = d51.marker_counts(u.run)
    comp = R.components(u, markers)
    noise = R.fit_noise(u, comp, col_weight(u.depth.shape[1], {"both": None, "plain": "plain",
                        "asm": "asm", "both-half": "half"}[cols]))  # fmt: skip
    cal = R.lobo(u, comp, noise, tau, (alpha,), ALPHA_T)[alpha]
    best = best_bin(u)
    rows = np.flatnonzero((u.bin < 0) & (u.lengths >= 500))
    sc = R.score_rows(u, comp, noise, tau, rows)
    chi = R.chi_limit(noise, ALPHA_T)
    target = np.array([best.get(c, -1) if c >= 0 else -1 for c in u.copy[rows]])
    # majority copy of each component
    comp_major = []
    for m in comp.members:
        c = u.copy[m]
        c = c[c >= 0]
        if len(c):
            bp = np.bincount(np.searchsorted(np.unique(c), c), weights=u.lengths[m][u.copy[m] >= 0])
            comp_major.append(int(np.unique(c)[np.argmax(bp)]))
        else:
            comp_major.append(-1)
    comp_major = np.array(comp_major)
    b = np.maximum(sc["best"], 0)
    band = R.band_of(u.lengths[rows])
    mband = np.array([cal["margin"].get(int(x), np.inf) for x in band])
    out = {"noise": {"size": noise.size[[0, -1]].tolist(), "v_o": noise.v_o, "bias": noise.bias},
           "margins": cal["margin"], "lobo_recall": cal["recall"]}
    for name, sel in (("targets", target >= 0), ("non-targets", target < 0)):
        cats = Counter()
        for i in np.flatnonzero(sel):
            bp = int(u.lengths[rows[i]])
            if sc["best"][i] < 0:
                k = "no component"
            elif comp.is_bin[b[i]]:
                right = comp.bin_index[b[i]] == target[i]
                tag = "own bin" if right else "other bin"
                if sc["margin"][i] < mband[i]:
                    k = f"{tag} best, margin too small"
                elif sc["maha"][i] > chi:
                    k = f"{tag} best, deviance too high"
                else:
                    k = f"{tag} best, accepted"
            else:
                same = target[i] >= 0 and comp_major[b[i]] == u.copy[rows[i]]
                k = "background best" + (" (its own copy)" if same else "")
            cats[(int(band[i]), k)] += bp
        table = {}
        for (bd, k), v in sorted(cats.items()):
            table.setdefault(k, {})[R.BAND_NAMES[bd] if hasattr(R, "BAND_NAMES") else bd] = round(v / 1e6, 2)
        out[name] = table
        print(site, name)
        for k, v in table.items():
            print(f"  {k:42s} {v}")
    print("margins", cal["margin"], "lobo recall", {k: round(v, 3) for k, v in cal["recall"].items()})
    (HERE / f"diag-r1-{site}-{cols}-{tau}-{alpha}.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]))
