"""E061 step 2: truth-free selection and surgery variants, offline on the logged pools.

Truth is used here only to score, on dev sites. The variants themselves (`selection.py`,
`surgery.py`) see no truth.

For one multi-split dev site and a baseline (`common.BASELINES`):
1. Checks: DAS Tool replayed on the run's pool reproduces the run's bins, and
   `selection.ranked_dastool` with DAS Tool's own order gives exactly the same bins.
2. Each variant: a pool (the run's, or the run's plus surgery candidates) and a selector
   (DAS Tool, S1, S2, S3). Scored with the harness's evaluator: NC on all contigs, at
   >= 2 kb, pairs, MQ, purity, assigned; and the genomes it gains and loses against the
   baseline, by the baseline's loss class (E054's classes).

Usage: pixi run python experiments/E061-selection-surgery/variants.py SITE [--baseline sam]
       [--only NAME ...]
Output: variants-<baseline>-<site>.json next to this script (merged with earlier runs),
and a summary on stdout.
"""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from functools import partial

import common as C
import numpy as np
import selection as S
import surgery as X

from binner.select import dastool


def selectors() -> dict:
    return {
        "dastool": dastool,
        "S1-nc-first": partial(S.ranked_dastool, rank=S.nc_first),
        "S2-global": S.global_nc,
        "S3-nc-first-by-size": partial(S.ranked_dastool, rank=S.nc_first_by_size),
    }


SURGERY = ("C1-v0", "C1-tnf", "C1-depth", "C3", "C4")


def surgery_pool(site, kind: str) -> list:
    """Extra candidates: one surgery applied to every distinct candidate >= min_bin_bp."""
    v0 = np.hstack([site.tnf, site.dep])
    space = {"C1-v0": v0, "C1-tnf": site.tnf, "C1-depth": site.dep}
    table = C.hr.marker_table(site.run) if kind.startswith("C1") else None
    min_bp = site.run.config.min_bin_bp
    out, seen = [], set()
    t0 = time.perf_counter()
    for name, members in site.pool:
        m = np.sort(np.asarray(members, dtype=np.int64))
        key = m.tobytes()
        if key in seen or site.lengths[m].sum() < min_bp:
            continue
        seen.add(key)
        if kind.startswith("C1"):
            parts = X.semibin_split(table, space[kind], site.lengths, m)
        elif kind == "C3":
            parts = X.purify(site.counts, v0, site.lengths, m)
        else:
            parts = X.drop_short_redundant(site.counts, site.lengths, m)
        for k, part in enumerate(parts):
            out.append((f"{kind}.{name}.{k}", part))
    print(f"  {kind}: {len(out)} extra candidates from {len(seen)} distinct, "
          f"{time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip
    return out


def gained_lost(site, pairs: set, classes: dict) -> dict:
    base = {g for (_, g), v in classes.items() if v == "NC"}
    now = {g for _, g in pairs}
    best: dict[str, str] = {}
    order = ["in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
             "long-contig", "not reachable"]  # fmt: skip
    for (_, g), v in classes.items():
        if g in base or v not in order:
            continue
        if g not in best or order.index(v) < order.index(best[g]):
            best[g] = v
    gained = now - base
    return {"gained": len(gained), "lost": len(base - now),
            "gained_by_class": dict(Counter(best.get(g, "unknown") for g in gained))}  # fmt: skip


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("--baseline", default="sam", choices=sorted(C.BASELINES))
    p.add_argument("--only", nargs="*", help="variant names to run (default: all)")
    a = p.parse_args()
    t0 = time.perf_counter()
    site = C.load(a.site, a.baseline)
    path = C.HERE / f"variants-{a.baseline}-{a.site}.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    out |= {"site": a.site, "baseline": a.baseline, "run": site.run.record["run_id"]}
    base_numbers = C.reproduce(site)
    base_binning, _ = C.replay(site, site.pool)
    same, _ = C.replay(site, site.pool, selector=S.ranked_dastool)
    if C._partition(same) != C._partition(base_binning):
        raise SystemExit("ranked_dastool with DAS Tool's order differs from dastool")
    classes = C.loss_classes(site, base_binning, a.baseline)
    out["baseline"] = base_numbers
    print(a.site, "baseline", base_numbers, flush=True)

    pools = {"pool": lambda: site.pool}
    for kind in SURGERY:
        pools[kind] = partial(lambda k: site.pool + surgery_pool(site, k), kind)
    variants = out.setdefault("variants", {})
    built: dict = {}
    for pool_name, make in pools.items():
        for sel_name, selector in selectors().items():
            name = f"{pool_name}+{sel_name}"
            if name == "pool+dastool" or (a.only and name not in a.only):
                continue
            t1 = time.perf_counter()
            if pool_name not in built:
                built = {pool_name: make()}  # keep one surgery pool in memory at a time
            binning, kept = C.replay(site, built[pool_name], selector=selector)
            numbers, pairs = C.score(site, binning)
            entry = numbers | gained_lost(site, pairs, classes) | {
                "delta_nc": numbers["nc"] - base_numbers["nc"],
                "delta_purity": round(numbers["purity"] - base_numbers["purity"], 4),
                "pool_size": len(built[pool_name]),
                "seconds": round(time.perf_counter() - t1)}  # fmt: skip
            variants[name] = entry
            print(name, {k: entry[k] for k in ("nc", "delta_nc", "nc_2kb", "pairs", "purity",
                                                "gained", "lost", "gained_by_class",
                                                "seconds")}, flush=True)  # fmt: skip
            path.write_text(json.dumps(out, indent=1) + "\n")
    out["seconds"] = round(time.perf_counter() - t0)
    path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
