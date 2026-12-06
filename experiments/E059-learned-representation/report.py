"""E059: Markdown tables from diagnose-<site>.json and ceiling-<site>.json (for the note).

Usage: python experiments/E059-learned-representation/report.py diagnose|ceiling
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITES = (("cami2-gastrointestinal", "GI"), ("cami2-skin", "Skin"), ("cami2-oral", "Oral"))
BANDS = ("1-1.5 kb", "1.5-2.5 kb", "2.5-5 kb", "5-10 kb", "10-50 kb", ">=50 kb")
MISSED = ("in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
          "long-contig")  # fmt: skip


def load(kind: str) -> dict:
    out = {}
    for site, short in SITES:
        path = HERE / f"{kind}-{site}.json"
        if path.exists():
            out[short] = json.loads(path.read_text())
    return out


def f(x) -> str:
    return "—" if x is None else f"{x:.3f}"


def diagnose() -> None:
    d = load("diagnose")
    spaces = ("v0", "tnf", "depth", "v0-eb", "v0-pca10", "v0-pca30")
    print("Normalised kNN same-genome share, all contigs of known genome (by count; by bp):\n")
    print("| Space | " + " | ".join(d) + " |")
    print("| --- |" + " ---: |" * len(d))
    for s in spaces:
        cells = [f"{f(d[x][s]['all'].get('norm'))}; {f(d[x][s]['all'].get('norm_bp'))}"
                 if s in d[x] else "—" for x in d]  # fmt: skip
        print(f"| {s} | " + " | ".join(cells) + " |")
    for x, r in d.items():
        print(f"\n**{x}** by band: contigs, missed copies' Mb, normalised share per space,"
              " wrong neighbours of v0 (same species / genus / distant / unknown):\n")
        print("| Band | contigs | missed Mb | " + " | ".join(spaces) + " | wrong: sp / ge / far / unk |")
        print("| --- | ---: | ---: |" + " ---: |" * len(spaces) + " --- |")
        for b in BANDS:
            n = r["v0"]["by_band"][b].get("n", 0)
            missed = sum(r["bp_by_class_band"][c][b] for c in MISSED) / 1e6
            cells = [f(r[s]["by_band"][b].get("norm")) for s in spaces if s in r]
            w = r["wrong_neighbours"]["by_band"][b]
            wrong = " / ".join(f"{w[k]:.3f}" for k in ("same species", "same genus",
                                                        "more distant", "unknown origin"))  # fmt: skip
            print(f"| {b} | {n} | {missed:.1f} | " + " | ".join(cells) + f" | {wrong} |")
        print(f"\n**{x}** by class: contigs, Mb, normalised share (v0, best label-free), wrong"
              " neighbours of v0:\n")
        print("| Class | contigs | Mb | v0 | v0-eb | v0-pca30 | wrong: sp / ge / far / unk |")
        print("| --- | ---: | ---: | ---: | ---: | ---: | --- |")
        for c, v in r["v0"]["by_class"].items():
            if not v.get("n"):
                continue
            w = r["wrong_neighbours"]["by_class"][c]
            wrong = " / ".join("—" if w[k] is None else f"{w[k]:.3f}" for k in
                               ("same species", "same genus", "more distant", "unknown origin"))  # fmt: skip
            print(f"| {c} | {v['n']} | {v['bp'] / 1e6:.1f} | {f(v.get('norm'))} | "
                  f"{f(r['v0-eb']['by_class'][c].get('norm'))} | "
                  f"{f(r['v0-pca30']['by_class'][c].get('norm'))} | {wrong} |")  # fmt: skip


def ceiling() -> None:
    d = load("ceiling")
    models = ("raw", "linear-base", "mlp-base", "mlp-rich")
    print("Held-out species: normalised kNN share among the test fold's contigs (by count):\n")
    print("| Site | Stratum | " + " | ".join(models) + " |")
    print("| --- | --- |" + " ---: |" * len(models))
    for x, r in d.items():
        rows = [("all", r[m]["all"] if m in r else {}) for m in models]
        print(f"| {x} | all | " + " | ".join(f(v.get("norm")) for _, v in rows) + " |")
        for b in BANDS:
            print(f"| {x} | {b} | " + " | ".join(
                f(r[m]["by_band"][b].get("norm")) if m in r else "—" for m in models) + " |")
        for c in MISSED:
            if r["raw"]["by_class"][c].get("n"):
                print(f"| {x} | {c} | " + " | ".join(
                    f(r[m]["by_class"][c].get("norm")) if m in r else "—" for m in models) + " |")


if __name__ == "__main__":
    {"diagnose": diagnose, "ceiling": ceiling}[sys.argv[1]]()
