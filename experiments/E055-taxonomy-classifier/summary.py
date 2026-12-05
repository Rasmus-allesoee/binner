"""E055: tables and the decision from headroom-cami2-skin.json (and quality-cami2-skin.json).

Prints a Markdown table of every pre-registered combination (NC on all contigs and at
>= 2 kb, gain over D032, fragment-required, purity, gained pairs by D032 loss class,
lost pairs), E054's oracle rows on Skin for comparison, and the note's decision rule.

Usage: python experiments/E055-taxonomy-classifier/summary.py
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITE = "cami2-skin"
FLAT = ("M", "M2k", "MG2k", "MP")
USES = ("(a) graph", "(b) split", "(d) label candidates", "all")
COMBINATIONS = [f"{m} {u}" for m in FLAT for u in USES] + ["MH2k (a) graph", "M2k-raw (a) graph"]
CLASSES = ("in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
           "long-contig")  # fmt: skip
ORACLE = ("S (a) graph", "S2k all", "S2k (a) graph", "G2k (a) graph")


def main() -> None:
    data = json.loads((HERE / f"headroom-{SITE}.json").read_text())
    base = data["base"]
    print(f"D032 base: {base['nc']} NC on all contigs, {base['nc_2kb']} at >= 2 kb\n")
    print("| Labels | Use | NC | Gain | ≥ 2 kb | Frag. | Purity | "
          + " | ".join(CLASSES) + " | Lost |")  # fmt: skip
    print("| --- | --- |" + " ---: |" * (5 + len(CLASSES) + 1))
    oracle = json.loads((HERE.parent / "E054-taxonomy-headroom" / f"headroom-{SITE}.json")
                        .read_text())["uses"]  # fmt: skip
    rows = [(*k.split(" ", 1), data["uses"][k]) for k in COMBINATIONS if k in data.get("uses", {})]
    for k in ORACLE:
        if k in oracle:
            model, use = k.split(" ", 1)
            rows.append((f"oracle {model}", use, oracle[k]))
    for model, use, r in rows:
        gained = " | ".join(str(r["gained_pairs"].get(c, 0)) for c in CLASSES)
        print(f"| {model} | {use} | {r['nc']} | {r['nc'] - base['nc']:+d} | {r['nc_2kb']} | "
              f"{r['frag']} | {r['purity']:.1%} | {gained} | {r['lost_pairs']} |")  # fmt: skip

    done = [k for k in COMBINATIONS if k in data.get("uses", {})]
    if len(done) < len(COMBINATIONS):
        print(f"\nDecision: incomplete ({len(done)} of {len(COMBINATIONS)} combinations)")
        return
    best = max(done, key=lambda k: (data["uses"][k]["nc"], data["uses"][k]["nc_2kb"]))
    h, at2k = data["uses"][best]["nc"] - base["nc"], data["uses"][best]["nc_2kb"]
    print(f"\nBest: {best}: H = {h:+d}, {at2k} at >= 2 kb (D032 {base['nc_2kb']})")
    if h >= 18 and at2k >= base["nc_2kb"]:
        print("Decision: KEEP")
    elif h >= 9:
        print("Decision: CHANGE" + (" (H >= 18 but it loses at >= 2 kb)" if h >= 18 else ""))
    else:
        print("Decision: DROP")


if __name__ == "__main__":
    main()
