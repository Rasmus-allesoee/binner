"""E062: statistics of every (background component, selected bin) pair of a sample.

Truth-free statistics (as `recruit.fusion_stats` computes them for the fusion arm), plus
the truth label: does the component's majority genome copy equal the bin's majority copy
(a correct merge), and would the merge make that copy NC (truth, scoring only).

Usage: pixi run python experiments/E062-recruitment/fusion_pairs.py [site ...]
Output: scratch/E062/<site>/fusion-pairs.npz
"""

from __future__ import annotations

import sys

import numpy as np

import recruit as R
from common import SCRATCH, SITES, bin_majority, component_majority, component_purity, d51, load


def main(sites) -> None:
    for site in sites:
        u = load(site)
        markers = d51.marker_counts(u.run)
        comp = R.components(u, markers)
        st = R.fusion_stats(u, comp, markers)
        major_b, _ = bin_majority(u)
        major_c = component_majority(u, comp.members)
        q, b = st["q"], st["b"]
        label = (major_c[q] >= 0) & (major_c[q] == major_b[comp.bin_index[b]])
        purity = np.array([component_purity(u, m) for m in comp.members])
        np.savez(SCRATCH / site / "fusion-pairs.npz", label=label, purity_q=purity[q],
                 **{k: v for k, v in st.items()})  # fmt: skip
        print(f"{site}: {len(q)} pairs, {int(label.sum())} correct, "
              f"{len(np.unique(q))} components", flush=True)  # fmt: skip


if __name__ == "__main__":
    main(sys.argv[1:] or SITES)
