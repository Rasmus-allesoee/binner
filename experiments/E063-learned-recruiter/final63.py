"""E063: the `src` recruiter (`binner.recruit.recruit`) on a logged `sam` run with S4's bins.

As E062's `final.py --s4`, with E063's parameters: it calls the product's code exactly as
the pipeline does, so a logged end-to-end run with the same config must give these
numbers. Default parameters are the frozen non-learned configuration: fusion "union"
(min share 0.7, at most 2 shared families, EM shape <= 0.3) and the 4-mer gate at 0.05.

Usage: .pixi/envs/default/bin/python experiments/E063-learned-recruiter/final63.py SITE NAME
         [--fusion union|d0] [--alpha-composition A] [--recruiter likelihood|learned]
         [--learned-alpha A]
Output: final-<name>-<site>.json next to this script.
"""

from __future__ import annotations

import argparse
import json
import time

import base63 as B
from binner.io import read_fasta
from binner.recruit import RecruitParams, recruit


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("site")
    ap.add_argument("name")
    ap.add_argument("--fusion", default="union")
    ap.add_argument("--alpha-composition", type=float, default=0.05)
    ap.add_argument("--recruiter", default="likelihood")
    ap.add_argument("--learned-alpha", type=float, default=0.02)
    a = ap.parse_args()
    if a.site == B.HOLDOUT and not a.name.startswith("frozen"):
        raise SystemExit("Skin is the holdout: frozen configurations only")
    t0 = time.perf_counter()
    st = B.setup(a.site)
    v = st.v
    wanted = set(v.ids)
    seq_of = {name: s for name, s in read_fasta(v.ds.path("contigs")) if name in wanted}
    seqs = [seq_of[c] for c in v.ids]
    del seq_of
    members = [st.U.bin.__eq__(b).nonzero()[0] for b in range(st.n_bins)]
    params = RecruitParams(fusion=a.fusion, seed=st.params.seed, recruiter=a.recruiter,
                           alpha_composition=a.alpha_composition if a.recruiter == "likelihood"
                           else 0.0, learned_alpha=a.learned_alpha)  # fmt: skip
    res = recruit(seqs, st.U.lengths, st.U.samples, st.U.depth, st.U.n_eligible, members,
                  st.pool, st.markers, params)  # fmt: skip
    out = B.evaluate(st, a.name, res.bin_of)
    rec = {"run": v.record["run_id"], "base": st.base, "params": vars(a), "numbers": out,
           "recruit_stats": res.stats, "seconds": round(time.perf_counter() - t0, 1)}  # fmt: skip
    (B.HERE / f"final-{a.name}-{a.site}.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(res.stats), flush=True)


if __name__ == "__main__":
    main()
