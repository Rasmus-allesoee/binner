"""E062: why a recruiter misses genomes the ceiling recovers (truth).

For a saved variant's recruits (`scratch/E062/<site>/extras/<name>.npz`), each genome copy
that perfect recruitment from 500 bp makes NC (in its largest bin) but the variant does
not is classed by its bin after the variant:
- "contaminated": completeness > 90% but contamination >= 5%;
- "incomplete": contamination < 5% but completeness <= 90%, with the missing bp by
  length band and by where those contigs went (unbinned, or another bin);
- "both".

Usage: pixi run python experiments/E062-recruitment/gap.py SITE NAME
"""

from __future__ import annotations

import sys
from collections import Counter

import numpy as np

import recruit as R
from common import SCRATCH, best_bin, load, score


def main(site: str, name: str) -> None:
    u = load(site)
    z = np.load(SCRATCH / site / "extras" / f"{name}.npz")
    extra = dict(zip(z["rows"].tolist(), z["bins"].tolist(), strict=True))
    best = best_bin(u)
    target = np.array([best.get(c, -1) if c >= 0 else -1 for c in u.copy])
    ceil = {int(i): int(target[i]) for i in np.flatnonzero((u.bin < 0) & (target >= 0))}
    _, base_pairs = score(u, u.binning())
    _, ceil_pairs = score(u, u.binning(ceil))
    _, var_pairs = score(u, u.binning(extra))
    missed = (ceil_pairs - base_pairs) - var_pairs
    v = R.with_recruits(u, extra)
    key_copy = {u.copy_origin[c]: c for c in range(len(u.copy_bp))}
    classes = Counter()
    miss_bp = Counter()
    for p in missed:
        c = key_copy[p]
        b = best[c]
        m = v.bin == b
        bp_in = u.lengths[m & (u.copy == c)].sum()
        comp = bp_in / u.copy_bp[c]
        cont = 1 - bp_in / u.lengths[m].sum()
        k = ("contaminated" if comp > 0.9 else "both") if cont >= 0.05 else "incomplete"
        classes[k] += 1
        if k != "contaminated":
            rows = np.flatnonzero((u.copy == c) & (v.bin != b))
            band = R.band_of(u.lengths[rows])
            for r, bd in zip(rows, band, strict=True):
                where = "unbinned" if v.bin[r] < 0 else "other bin"
                miss_bp[(int(bd), where)] += int(u.lengths[r])
    print(f"{site} {name}: ceiling gains {len(ceil_pairs - base_pairs)} pairs, variant keeps "
          f"{len((ceil_pairs - base_pairs) & var_pairs)}, misses {len(missed)}: {dict(classes)}")
    print("  missing bp of incomplete copies (Mb) by band and place:",
          {f"{R.BAND_NAMES[b] if hasattr(R, 'BAND_NAMES') else b}/{w}": round(v_ / 1e6, 1)
           for (b, w), v_ in sorted(miss_bp.items())})  # fmt: skip


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
