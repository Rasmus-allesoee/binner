"""E062: the `src` recruiter (`binner.recruit.recruit`) on a logged `sam` run (truth scores).

Calls the product's code exactly as the pipeline does (`binner.pipeline._v0`): the
eligible contigs in the run's order, then the 500-999 bp contigs; sequences from the
dataset's FASTA; the depth table's rows as float64; the run's pool and marker table; the
run's selected bins (or E061's S4 bins from `s4_bins.py`) in their bin-name order. So a
logged end-to-end run with the same config must reproduce these numbers.

Usage: pixi run python experiments/E062-recruitment/final.py SITE NAME [--s4]
         [--alpha A] [--tau T] [--columns both|plain|asm] [--fusion d0|d1|das|d1das|off]
         [--shape S] [--jsd J]
Output: final-<name>-<site>.json (numbers, judgements, the recruiter's statistics).
"""

from __future__ import annotations

import argparse
import json
import time

import numpy as np

from arms import judge, report, save_extra
from binner.io import read_bins, read_depth, read_fasta
from binner.recruit import RecruitParams, recruit
from common import HERE, SCRATCH, best_bin, bin_majority, c61, d51, load, score


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("site")
    ap.add_argument("name")
    ap.add_argument("--s4", action="store_true")
    ap.add_argument("--alpha", type=float, default=0.02)
    ap.add_argument("--tau", type=float, default=0.25)
    ap.add_argument("--columns", default="both")
    ap.add_argument("--fusion", default="d0")
    ap.add_argument("--shape", type=float, default=0.5)
    ap.add_argument("--jsd", type=float, default=0.002)
    a = ap.parse_args()
    t0 = time.perf_counter()
    u = load(a.site)
    run_id = u.record["run_id"]
    if a.s4:
        bins = read_bins(SCRATCH / a.site / f"bins-S4-{run_id}.tsv")
    else:
        bins = read_bins(u.run.dir / "bins.tsv")
    names = sorted(set(bins.values()))
    row = {c: i for i, c in enumerate(u.ids)}
    members = [[] for _ in names]
    index = {b: i for i, b in enumerate(names)}
    for c, b in bins.items():
        members[index[b]].append(row[c])
    members = [np.array(sorted(m), dtype=np.int64) for m in members]
    base, _ = score(u, bins)
    wanted = set(u.ids)
    seq_of = {name: s for name, s in read_fasta(u.ds.path("contigs")) if name in wanted}
    seqs = [seq_of[c] for c in u.ids]
    del seq_of
    depth = read_depth(c61.depth_path(u.record)).rows(u.ids)
    params = RecruitParams(alpha=a.alpha, tau=a.tau, depth_columns=a.columns, fusion=a.fusion,
                           fusion_max_shape=a.shape, fusion_max_jsd=a.jsd,
                           seed=u.run.config.seed)  # fmt: skip
    print(f"{a.site}: inputs ready in {time.perf_counter() - t0:.0f} s; {params}", flush=True)
    res = recruit(seqs, u.lengths, u.sample, depth, int(u.eligible.sum()), members, u.run.pool(),
                  d51.marker_counts(u.run), params)  # fmt: skip
    binning = dict(bins)
    for r, b in res.bin_of.items():
        binning[u.ids[r]] = names[b]
    numbers, _ = score(u, binning)
    # Judge recruits against the run's own bins' majority copies (for S4 bins: their own).
    v = u if not a.s4 else _with_bins(u, members)
    major, _ = bin_majority(v)
    j = judge(v, res.bin_of, major, set(best_bin(v)))
    report(a.site, a.name, numbers, base, j)
    save_extra(v, f"final-{a.name}", res.bin_of)
    out = {"run": run_id, "base": base, "params": vars(a), "numbers": numbers, "judge": j,
           "recruit_stats": res.stats, "seconds": round(time.perf_counter() - t0, 1)}  # fmt: skip
    (HERE / f"final-{a.name}-{a.site}.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(res.stats), flush=True)


def _with_bins(u, members):
    import dataclasses

    b = np.full(u.n, -1, dtype=np.int64)
    for i, m in enumerate(members):
        b[m] = i
    names = [f"bin_{i + 1:05d}" for i in range(len(members))]
    bs = np.array([u.sample[m[0]] for m in members], dtype=np.int64)
    return dataclasses.replace(u, bin=b, bin_names=names, bin_sample=bs)


if __name__ == "__main__":
    main()
