"""E077: the probe's verdict inputs from reasm77.py's scores (Mac).

Usage: python sum77.py COHORT_SCORES COHORT_METRICS ORAL_SCORES OUT_JSON

Policies (each picks one version per probed bin; missing versions fall back to O):
- `O`: the originals (CheckM2 rerun on the same files);
- `fixed:V`: always version V;
- `ours:{...}`: the version with the best DAS Tool score by our 107 markers among a set
  (the product's choice; ties keep O);
- `oracle`: by CheckM2 (cohort) or truth (Oral): NC first, then completeness - 5 x
  contamination. Reported only; it inflates its scorer (E074).
Cohort numbers are over all bins of D10, D20 and D24 (non-probed bins keep the run's CheckM2);
Oral numbers are over the probed bins only, by truth (completeness: the covered fraction of the
majority genome's gold-standard contigs; purity bp-weighted).
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict

VERSIONS = ["O", "RS", "RP", "RPs", "RB", "RBc"]
SETS = {
    "ours:O+RS+RP": ["O", "RS", "RP"],
    "ours:O+RP": ["O", "RP"],
    "ours:O+RB": ["O", "RB"],
    "ours:O+RBc": ["O", "RBc"],
    "ours:O+RPs": ["O", "RPs"],
    "ours:O+RS+RP+RB+RBc": ["O", "RS", "RP", "RB", "RBc"],
    "ours:all": VERSIONS,
}


def nc_mq_q(comp: float, cont: float) -> tuple[bool, bool, float]:
    mq = comp > 50 and cont < 10
    return comp > 90 and cont < 5, mq, (comp - 5 * cont) / 100 if mq else 0.0


def by_bin(scores: dict) -> dict[str, dict[str, dict]]:
    out: dict[str, dict[str, dict]] = defaultdict(dict)
    for v in scores.values():
        out[v["bin"]][v["version"]] = v
    return out


def pick(versions: dict[str, dict], allowed: list[str], key) -> str:
    best, best_key = "O", key(versions["O"])
    for name in allowed:
        if name != "O" and name in versions and key(versions[name]) > best_key:
            best, best_key = name, key(versions[name])
    return best


def ours_key(v: dict) -> float:
    return v["ours"][2]


def cm2_key(v: dict):
    if v["checkm2"] is None:
        return (False, -1e9)
    comp, cont = v["checkm2"]
    return (comp > 90 and cont < 5, comp - 5 * cont)


def truth_key(v: dict):
    t = v["truth"]
    comp, cont = 100 * t["completeness"], 100 * (1 - t["purity"])
    return (comp > 90 and cont < 5, comp - 5 * cont)


def policies(bins: dict, oracle_key) -> dict[str, dict[str, str]]:
    out = {"O": {b: "O" for b in bins}}
    for v in VERSIONS[1:]:
        out[f"fixed:{v}"] = {b: (v if v in vs else "O") for b, vs in bins.items()}
    for name, allowed in SETS.items():
        out[name] = {b: pick(vs, allowed, ours_key) for b, vs in bins.items()}
    out["oracle"] = {b: pick(vs, VERSIONS, oracle_key) for b, vs in bins.items()}
    return out


def cohort(scores: dict, metrics: dict, targets_class: dict) -> dict:
    bins = by_bin(scores)
    rows = [r for r in metrics["rows"] if r["sample"] in {"D10", "D20", "D24"}]
    result = {}
    for name, choice in policies(bins, cm2_key).items():
        nc = mq = 0
        q = 0.0
        changed, gains = 0, defaultdict(int)
        for r in rows:
            key = r["bin"].replace("|", "_")  # reasm77 names files and bins with "_"
            if key in choice:
                v = bins[key][choice[key]]
                comp, cont = v["checkm2"]
                changed += choice[key] != "O"
                was = nc_mq_q(*bins[key]["O"]["checkm2"])[0]
                now = nc_mq_q(comp, cont)[0]
                gains[targets_class[r["bin"]]] += int(now) - int(was)
            else:
                comp, cont = r["completeness"], r["contamination"]
            a, b, c = nc_mq_q(comp, cont)
            nc, mq, q = nc + a, mq + b, q + c
        result[name] = {"nc": nc, "mq": mq, "q": round(q, 2), "changed": changed, "nc_gain_by_class": dict(gains)}
    base = sum(r["nc"] for r in rows)
    result["run_checkm2_nc"] = base
    return result


def oral(scores: dict, targets_class: dict) -> dict:
    bins = by_bin(scores)
    result = {}
    for name, choice in policies(bins, truth_key).items():
        nc = cm2_nc = 0
        pur_num = pur_den = 0.0
        dcomp, changed = [], 0
        for b, ver in choice.items():
            v, o = bins[b][ver], bins[b]["O"]
            t = v["truth"]
            nc += t["completeness"] > 0.9 and t["purity"] > 0.95
            if v["checkm2"] is not None:
                cm2_nc += nc_mq_q(*v["checkm2"])[0]
            pur_num += t["purity"] * v["bp"]
            pur_den += v["bp"]
            if ver != "O":
                changed += 1
                dcomp.append(t["completeness"] - o["truth"]["completeness"])
        result[name] = {
            "truth_nc": nc,
            "checkm2_nc": cm2_nc,
            "purity": round(pur_num / max(pur_den, 1), 4),
            "changed": changed,
            "mean_truth_completeness_change_on_changed": round(sum(dcomp) / len(dcomp), 4) if dcomp else None,
        }
    return result


def version_table(scores: dict) -> dict:
    out = defaultdict(lambda: defaultdict(float))
    for v in scores.values():
        a = v.get("asm") or {}
        t = out[v["version"]]
        t["n"] += 1
        t["seconds"] += a.get("seconds") or 0
        t["pairs"] += a.get("pairs") or 0
        t["bp"] += v["bp"]
    return {k: {kk: round(vv, 1) for kk, vv in d.items()} for k, d in out.items()}


def main(cohort_scores: str, cohort_metrics: str, oral_scores: str, out: str) -> None:
    res = {}
    for site, path in (("cohort", cohort_scores), ("oral", oral_scores)):
        if path == "-":
            continue
        scores = json.load(open(path))
        cls = {}
        with open(f"{sys.path[0]}/targets-{site}.tsv") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                cls[f[0]] = f[2]
        res[site] = {"versions": version_table(scores)}
        if site == "cohort":
            res[site]["policies"] = cohort(scores, json.load(open(cohort_metrics)), cls)
        else:
            res[site]["policies"] = oral(scores, cls)
    json.dump(res, open(out, "w"), indent=1)
    for site, r in res.items():
        print(site)
        for name, p in r["policies"].items():
            print(f"  {name:24s} {p}")


if __name__ == "__main__":
    main(*sys.argv[1:])
