"""E061: which genomes a variant gains and loses against DAS Tool, and why (truth, dev only).

For one site, pool (`pool` or a surgery kind) and selector, replay both, then for every
genome NC in one binning and not the other, list the bins holding most of that copy in
each binning: marker completeness, contamination and DAS Tool score, truth
completeness and contamination, size, and (for S2) whether the integer program chose it.

Usage: pixi run python experiments/E061-selection-surgery/compare.py SITE SELECTOR [--pool P]
Output: compare-<baseline>-<site>-<pool>+<selector>.json next to this script.
"""

from __future__ import annotations

import argparse
import json

import common as C
import numpy as np
import variants as V


def describe(site, kept, pair_copy) -> list:
    owner = np.full(len(site.run.ids), -1)
    for b, s in enumerate(kept):
        owner[s.contigs] = b
    mine = np.flatnonzero(site.copy == pair_copy)
    bins = owner[mine]
    rows = []
    if not (bins >= 0).any():
        return rows
    bp = np.bincount(bins[bins >= 0], weights=site.lengths[mine][bins >= 0])
    for b in np.argsort(-bp)[:2]:
        if bp[b] <= 0:
            continue
        s = kept[b]
        tq = C.truth_quality(site, s.contigs)
        share = round(float(bp[b] / site.copy_bp[pair_copy]), 4)
        rows.append({"bin": s.name, "share_of_copy": share,
                     "marker": [round(s.quality.completeness, 1), round(s.quality.contamination, 1),
                                round(s.score, 4)],
                     "truth": [round(tq["completeness"], 4), round(tq["contamination"], 4),
                               tq["copy"] == pair_copy],
                     "bp": int(s.size), "trimmed": s.trimmed})  # fmt: skip
    return rows


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("selector")
    p.add_argument("--pool", default="pool")
    p.add_argument("--baseline", default="sam", choices=sorted(C.BASELINES))
    a = p.parse_args()
    site = C.load(a.site, a.baseline)
    pool = site.pool if a.pool == "pool" else site.pool + V.surgery_pool(site, a.pool)
    base_binning, base_kept = C.replay(site, site.pool)
    _, base_pairs = C.score(site, base_binning)
    binning, kept = C.replay(site, pool, selector=V.selectors(site)[a.selector])
    _, pairs = C.score(site, binning)
    copy_of = {pair: i for i, pair in enumerate(site.copies)}
    out = {"site": a.site, "pool": a.pool, "selector": a.selector, "gained": [], "lost": []}
    for label, have, lack in (("gained", pairs, base_pairs), ("lost", base_pairs, pairs)):
        for pair in sorted(have - lack):
            j = copy_of[pair]
            out[label].append({"pair": list(pair), "genome_nc_other": pair[1] in
                               {g for _, g in (lack if label == "gained" else pairs)},
                               "copy_bp": int(site.copy_bp[j]),
                               "baseline": describe(site, base_kept, j),
                               "variant": describe(site, kept, j)})  # fmt: skip
    path = C.HERE / f"compare-{a.baseline}-{a.site}-{a.pool}+{a.selector}.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    for label in ("gained", "lost"):
        print(label, len(out[label]))
        for r in out[label]:
            print(" ", r["pair"], "nc elsewhere" if r["genome_nc_other"] else "")
            for side in ("baseline", "variant"):
                for b in r[side]:
                    print(
                        f"    {side:8s} {b['bin']:28s} share {b['share_of_copy']:.3f} "
                        f"marker {b['marker']} truth {b['truth']} bp {b['bp']} "
                        f"{'trimmed' if b['trimmed'] else ''}"
                    )


if __name__ == "__main__":
    main()
