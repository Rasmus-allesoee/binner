"""E054: tables and the decision from the three sites' headroom-<site>.json.

Prints Markdown tables (per label model and use: NC on all contigs per site and
summed, the gain H over D032, NC at >= 2 kb, fragment-required, purity; gained
pairs by loss class), the loss classes of D032, and the note's decision rule
applied to the best use under `S2k` and `G2k`.

Usage: python experiments/E054-taxonomy-headroom/summary.py
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITES = ("cami2-gastrointestinal", "cami2-skin", "cami2-oral")
SHORT = {"cami2-gastrointestinal": "GI", "cami2-skin": "Skin", "cami2-oral": "Oral"}
MODELS = ("S", "S2k", "S5k", "G", "G2k", "N")
USES = ("(a) graph", "(b) split", "(c) groups", "(d) label candidates", "all")
CLASSES = ("in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
           "long-contig")  # fmt: skip


def main() -> None:
    data = {s: json.loads((HERE / f"headroom-{s}.json").read_text()) for s in SITES}
    base = {s: data[s]["base"] for s in SITES}
    base_nc = sum(b["nc"] for b in base.values())
    print(f"D032 base: {[base[s]['nc'] for s in SITES]} = {base_nc} NC; "
          f"{sum(b['nc_2kb'] for b in base.values())} at >= 2 kb\n")  # fmt: skip

    print("| Model | Use | GI | Skin | Oral | Sum | H | ≥ 2 kb | Frag. | Pairs | Purity |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    best: dict[str, tuple[int, str]] = {}
    for model in MODELS:
        for use in USES:
            key = f"{model} {use}"
            if not all(key in data[s].get("uses", {}) for s in SITES):
                continue
            rows = [data[s]["uses"][key] for s in SITES]
            total = sum(r["nc"] for r in rows)
            h = total - base_nc
            if h > best.get(model, (-(10**9), ""))[0]:
                best[model] = (h, use)
            purity = sum(r["purity"] for r in rows) / 3
            print(f"| {model} | {use} | " + " | ".join(str(r["nc"]) for r in rows)
                  + f" | {total} | {h:+d} | {sum(r['nc_2kb'] for r in rows)}"
                  + f" | {sum(r['frag'] for r in rows)} | {sum(r['pairs'] for r in rows)}"
                  + f" | {purity:.1%} |")  # fmt: skip

    print("\nGained genome-sample pairs by D032 loss class (summed over sites; lost in brackets)")
    print("| Model | Use | " + " | ".join(CLASSES) + " | lost |")
    print("| --- | --- |" + " ---: |" * (len(CLASSES) + 1))
    for model in MODELS:
        for use in USES:
            key = f"{model} {use}"
            if not all(key in data[s].get("uses", {}) for s in SITES):
                continue
            gained = Counter()
            for s in SITES:
                gained.update(data[s]["uses"][key]["gained_pairs"])
            lost = sum(data[s]["uses"][key]["lost_pairs"] for s in SITES)
            print(f"| {model} | {use} | " + " | ".join(str(gained.get(c, 0)) for c in CLASSES)
                  + f" | {lost} |")  # fmt: skip

    print("\nD032's missed pairs and genomes by loss class")
    for what in ("missed_pairs", "missed_genomes"):
        print(f"| {what} | " + " | ".join(SHORT[s] for s in SITES) + " | Sum |")
        print("| --- |" + " ---: |" * 4)
        for c in CLASSES:
            v = [data[s]["loss_classes"][what].get(c, 0) for s in SITES]
            print(f"| {c} | " + " | ".join(map(str, v)) + f" | {sum(v)} |")
    partner = Counter()
    for s in SITES:
        partner.update(data[s]["loss_classes"]["mixed_partner_taxon"])
    print("\nMixed partner's taxon (pairs):", dict(sorted(partner.items())))
    print("Labelled bp share:", {SHORT[s]: data[s]["labelled_bp"] for s in SITES})

    print("\nBest use per model:", {m: f"{h:+d} ({u})" for m, (h, u) in best.items()})
    s2k, g2k = best.get("S2k", (None, ""))[0], best.get("G2k", (None, ""))[0]
    if s2k is None or g2k is None:
        print("Decision: incomplete")
    elif s2k >= 28 and g2k >= 11:
        print(f"Decision: KEEP (H(S2k) = {s2k} >= 28 and H(G2k) = {g2k} >= 11)")
    elif s2k >= 28:
        print(f"Decision: CHANGE (H(S2k) = {s2k} >= 28 but H(G2k) = {g2k} < 11)")
    else:
        print(f"Decision: DROP (H(S2k) = {s2k} < 28)")


if __name__ == "__main__":
    main()
