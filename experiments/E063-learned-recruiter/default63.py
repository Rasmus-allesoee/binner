"""E063: D041's default recruitment on S4's bins, step by step, checked and cached.

Runs `base63.run` with no hooks. Its NC, purity and recruits must equal E062's
`final.py --s4` (`final-frozen-s4-<site>.json`), which equal the logged default runs.
Caches the intermediate state for the diagnoses and the learned arm:
`scratch/E063/<site>/default.pkl` (components before and after fusion, fusion pairs,
noise, calibration rows, margins, R1's query scores, recruits).

Usage: .pixi/envs/default/bin/python experiments/E063-learned-recruiter/default63.py SITE
"""

from __future__ import annotations

import json
import pickle
import sys

import base63 as B


def main(site: str) -> None:
    st = B.setup(site)
    res = B.run(st)
    extra = res.fused_rows | res.recruits
    out = B.evaluate(st, "default", extra)
    ref = json.loads((B.E062 / f"final-frozen-s4-{site}.json").read_text())["numbers"]
    same = all(out[k] == ref[k] for k in ("nc", "nc_2kb", "mq", "purity", "assigned"))
    print(f"{site}: equal to final.py --s4: {same} ({ref['nc']}, {ref['purity']})", flush=True)
    if not same:
        raise SystemExit("the step-by-step default differs from final.py --s4")
    path = B.SCRATCH / site / "default.pkl"
    path.parent.mkdir(parents=True, exist_ok=True)
    keep = {"comp0": res.comp0, "fused": res.fused, "comp": res.comp, "noise": res.noise,
            "cal": res.cal, "margins": res.margins, "q": res.q, "chi": res.chi,
            "fused_rows": res.fused_rows, "recruits": res.recruits, "bin_after_fusion": res.U.bin,
            "numbers": out}  # fmt: skip
    with open(path, "wb") as fh:
        pickle.dump(keep, fh, protocol=5)


if __name__ == "__main__":
    main(sys.argv[1])
