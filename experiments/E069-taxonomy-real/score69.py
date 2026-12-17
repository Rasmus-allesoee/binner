"""E069: every measure of E069's rule for binnings of a real-assembly site (truth).

Per arm: NC, NC at >= 2 kb, MQ, the completeness/contamination grid, bp-weighted purity, the
quality sum Q (`binbench.metrics`, E069), real NC (E066's gains66) and genomes won and lost
against the first arm. The numbers are the harness's; each arm is also logged with
`binbench eval` for its run id.

Usage: python score69.py REAL_DATASET GSA_DATASET OUT_JSON NAME=BINS [NAME=BINS ...]
OUT_JSON is merged with earlier arms.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402

from binbench.metrics import evaluate_universes  # noqa: E402
from binbench.truth import load_truth  # noqa: E402
from binner.io import read_bins  # noqa: E402


def main(real_name: str, gsa_name: str, out_path: str, *arms: str) -> None:
    gsa = G.Copies(gsa_name)
    length, share = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    truth = load_truth(real.ds.path("truth"))
    proto = real.ds.protocol
    path = Path(out_path)
    out = json.loads(path.read_text()) if path.exists() else {}
    out |= {"site": real_name, "gold_standard": gsa_name}
    base = None
    for arm in arms:
        name, bins_path = arm.split("=", 1)
        bins = read_bins(bins_path)
        numbers, sets = G.score(real, truth, bins, length, share)
        head, second = evaluate_universes(
            bins, truth, min_bin_bp=proto["min_bin_bp"], split_separator="C",
            min_contig_bp=proto.get("min_contig_bp", 0),
            secondary_min_contig_bp=proto.get("secondary_min_contig_bp"))  # fmt: skip
        numbers |= {"quality_sum": head["quality_sum"], "grid": head["recovered"],
                    "bins": head["bins_scored"], "quality_sum_2kb": second["quality_sum"],
                    "mq_2kb": second["mq"]}  # fmt: skip
        if base is None:
            base = (name, sets)
        else:
            numbers["vs"] = base[0]
            for k in ("nc", "real"):
                numbers[f"won_{k}"] = len(sets[k] - base[1][k])
                numbers[f"lost_{k}"] = len(base[1][k] - sets[k])
        out.setdefault("arms", {})[name] = numbers
        print(
            f"{name}: " + json.dumps({k: v for k, v in numbers.items() if k != "grid"}), flush=True
        )
    path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
