"""E064: the marine numbers for the decision rule, from the logged runs and the offline outputs.

Reads `results/runs.jsonl` (E064-sam, E064-default, E064-semibin2(-prerecluster),
E064-oracle), E063's `final-frozen-*-cami2-marine.json` (the frozen arms through `src`),
`r2-cami2-marine.jsonl` (network against linear), E062's `ceiling-cami2-marine.json`, this
folder's `ceiling-all-*` and `losses-*` files, and the S4 replay's line in its step log
(`--s4-log`). Prints the tables of the note and applies the pre-registered rule (README):
Q1 (the default against SemiBin2), Q2 (each mechanism: transfers, neutral or fails).

Usage: pixi run python experiments/E064-marine-dev-site/summary.py [--s4-log PATH]
"""

from __future__ import annotations

import argparse
import ast
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SITE = "cami2-marine"
KEYS = ("nc", "nc_2kb", "mq", "purity", "assigned")


def runs() -> dict[str, dict]:
    out = {}
    for line in open(ROOT / "results" / "runs.jsonl"):
        r = json.loads(line)
        if r["dataset"] == SITE:
            out[r["label"]] = r  # the latest per label
    return out


def row(m: dict, m2: dict | None = None) -> dict:
    return {"nc": m["nc"], "nc_2kb": (m2 or {}).get("nc", m.get("nc_2kb")), "mq": m["mq"],
            "purity": round(m.get("bp_weighted_purity", m.get("purity", 0)), 4),
            "assigned": round(m.get("assigned_fraction", m.get("assigned", 0)), 4)}  # fmt: skip


def verdict(d_nc: int, d_purity: float) -> str:
    if d_nc <= -3 or d_purity < -0.01:
        return "fails"
    return "transfers" if d_nc >= 3 else "neutral"


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--s4-log", type=Path)
    a = p.parse_args()
    r = runs()
    table = {}
    for label in ("E064-oracle", "E064-semibin2", "E064-semibin2-prerecluster", "E064-sam",
                  "E064-default"):  # fmt: skip
        if label in r:
            table[label] = row(r[label]["metrics"], r[label].get("metrics_secondary"))
            table[label]["run"] = r[label]["run_id"]
    arms = {"sam (D032)": table.get("E064-sam")}
    if a.s4_log and a.s4_log.exists():
        for line in a.s4_log.read_text().splitlines():
            if line.startswith(f"{SITE} S4 "):
                arms["+ S4 (D040)"] = ast.literal_eval(line.split(" S4 ", 1)[1].rsplit("}", 1)[0] + "}")
    for name, arm in (("+ fusion d0 + R1 (D041)", "frozen-d041"),
                      ("union fusion + R1 + 4-mer gate (E063)", "frozen-nonlearned"),
                      ("union fusion + learned (D043)", "frozen-learned")):  # fmt: skip
        path = ROOT / "experiments" / "E063-learned-recruiter" / f"final-{arm}-{SITE}.json"
        if path.exists():
            arms[name] = json.loads(path.read_text())["numbers"]
    print("== logged runs")
    for k, v in table.items():
        print(f"  {k:28s} {v}")
    print("== arms (offline on E064-sam's pool) and the rule")
    prev = None
    for name, n in arms.items():
        if n is None:
            continue
        line = f"  {name:40s} NC {n['nc']:4d}  2kb {n.get('nc_2kb')}  purity {n['purity']}"
        if prev is not None:
            d_nc, d_p = n["nc"] - prev["nc"], round(n["purity"] - prev["purity"], 4)
            line += f"  dNC {d_nc:+d} dpurity {d_p:+.4f} -> {verdict(d_nc, d_p)}"
        print(line)
        prev = n
    learned = arms.get("union fusion + learned (D043)")
    if learned and "E064-default" in table:
        same = all(learned[k] == table["E064-default"][k] for k in ("nc", "mq", "purity"))
        print(f"  replay check: src arm {learned['nc']} vs logged default "
              f"{table['E064-default']['nc']}: {'equal' if same else 'DIFFERENT'}")  # fmt: skip
    if "E064-default" in table and "E064-semibin2" in table:
        d, s = table["E064-default"]["nc"], table["E064-semibin2"]["nc"]
        ratio = d / max(s, 1)
        word = "beats" if d > s else "does not beat"
        kept = "kept" if ratio >= 1.2 else "a gap"
        print(f"== Q1: the default {word} SemiBin2: {d} against {s} (ratio {ratio:.2f}; lead {kept})")
    r2 = ROOT / "experiments" / "E063-learned-recruiter" / f"r2-{SITE}.jsonl"
    if r2.exists():
        print("== Q2b: network against linear (PyTorch, union fusion's components)")
        rows = [json.loads(x) for x in r2.read_text().splitlines()]
        for x in rows:
            print(f"  {x['arm']:55s} NC {x['nc']} purity {x['purity']} precision {x['precision_bp']}")
        net = [x for x in rows if x["arm"] == "R2[fu_0.7_d2_0.3]:gap/agree+typ/0.02"]
        lin = [x for x in rows if x["arm"] == "R2[fu_0.7_d2_0.3-linear]:gap/agree+typ/0.02"]
        if net and lin:
            d = net[-1]["nc"] - lin[-1]["nc"]
            dp = net[-1]["purity"] - lin[-1]["purity"]
            word = ("depth matters: D042 reopened" if d >= 3 and dp >= -0.01 else
                    "D042 stands" if d >= -2 else "D042 stands, with more evidence")  # fmt: skip
            print(f"  network - linear: {d:+d} NC ({dp:+.4f} purity): {word}")
    for name in (f"ceiling-all-{SITE}-E064-default.json", f"losses-{SITE}-E064-default.json"):
        path = HERE / name
        if path.exists():
            d = json.loads(path.read_text())
            print(f"== {name}")
            for k in ("missed_by_class", ">= 1000 bp", ">= 500 bp", ">= 0 bp"):
                if k in d:
                    v = d[k]
                    print(f"  {k}: {v if k == 'missed_by_class' else {x: v[x] for x in KEYS}}")


if __name__ == "__main__":
    main()
