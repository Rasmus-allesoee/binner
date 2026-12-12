"""E065: tables from `separability-<site>.json` (see separability.py).

Usage: python report.py SITE [SITE ...]
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BANDS = ("150-299", "300-499", "500-999", "1-2.5 kb", "2.5-5 kb")
COVS = ("<1x", "1-2x", "2-3x", "3-5x", "5-10x", ">=10x")
# fmt: off
SHOW = ("none/3/1.0", "none/5/1.0", "none/7/1.0", "plain/None/0.0", "asm/None/0.0",
        "both/None/0.0", "both/3/0.25", "both/3/1.0", "both/5/0.5", "both/5/1.0", "both/7/1.0")
# fmt: on


def main(site: str) -> None:
    r = json.loads((HERE / f"separability-{site}.json").read_text())
    bp = np.array(r["bp"])[: len(BANDS)]
    print(f"\n## {site}\n\nGenome-model oracle: bp-weighted accuracy by contig length")
    print("variant (depth/chain order/weight)  " + "  ".join(f"{b:>9s}" for b in BANDS))
    print(f"{'Mb':34s}  " + "  ".join(f"{x:9.1f}" for x in bp.sum(axis=1) / 1e6))
    for v in SHOW:
        ok = np.array(r["correct_bp"][v])[: len(BANDS)]
        print(f"{v:34s}  " + "  ".join(f"{x:9.3f}" for x in ok.sum(axis=1) / bp.sum(axis=1)))
    for v in sorted(x for x in r["correct_bp"] if x.startswith("vote")):
        floor = int(v.split("@")[1])
        ok = np.array(r["correct_bp"][v])[: len(BANDS)].sum(axis=1) / bp.sum(axis=1)
        low = [int(b.split("-")[0]) if "kb" not in b else 1000 for b in BANDS]
        cells = [
            f"{x:9.3f}" if lo >= floor else " " * 8 + "-" for x, lo in zip(ok, low, strict=True)
        ]
        print(f"{v + ' (true neighbour labels)':34s}  " + "  ".join(cells))
    best = max(r["variants"], key=lambda v: np.array(r["correct_bp"][v])[:3].sum())
    ok = np.array(r["correct_bp"][best])[: len(BANDS)]
    print(f"\nBest variant under 1 kb ({best}) by the genome copy's real coverage")
    print(f"{'':10s}" + "  ".join(f"{c:>7s}" for c in COVS))
    for b, name in enumerate(BANDS):
        cells = ok[b] / np.maximum(bp[b], 1)
        print(f"{name:10s}" + "  ".join(f"{x:7.3f}" if n else "      -" for x, n in
                                        zip(cells, bp[b], strict=True)))  # fmt: skip
    print("\nNC genomes with every longer contig right (by class of the best copy)")
    for floor in (150, 300, 500, 1000):
        for kind in (False, True):
            got = [x for x in r["oracle"]
                   if x["floor"] == floor and x["variant"].startswith("vote") == kind]  # fmt: skip
            if not got:
                continue
            x = max(got, key=lambda x: x["nc"])
            print(
                f"  from {floor:5d} bp, {'neighbour votes' if kind else 'genome models  '}: "
                f"NC {x['nc']} (real {x['nc_real']}), by class {x['by_class']} of "
                f"{list(r['classes'].values())}; {x['variant']} margin {x['margin']}"
            )
    print("\nkNN in v0's features: same-genome share of the 10 nearest, by real coverage")
    for floor in sorted({x["floor"] for x in r["knn"]}):
        for b in BANDS:
            rows = {x["coverage"]: x for x in r["knn"] if x["floor"] == floor and x["band"] == b}
            if rows:
                n = sum(x["contigs"] for x in rows.values())
                mean = sum(x["same10"] * x["contigs"] for x in rows.values()) / n
                cells = "  ".join(f"{rows[c]['same10']:.2f}" if c in rows else "   -" for c in COVS)
                print(f"  floor {floor:5d} {b:>9s}: {mean:.3f} ({n:7d} contigs) | {cells}")


if __name__ == "__main__":
    for name in sys.argv[1:]:
        main(name)
