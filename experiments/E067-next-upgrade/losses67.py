"""E067: where a binning loses genomes on a real-assembly site, and what each fix could add (truth).

For every genome copy (one genome in one sample) of at least `min_bin_bp` labelled bp, with
bins split by sample as the harness scores them:
- `best`: the share of the copy's bp in its best bin, and that bin's purity (unlabelled bp
  count against it, as in the evaluator);
- class, for copies that are not NC: *contaminated* (best share > 0.9, purity <= 0.95),
  *split* (best < 0.9 but the copy's bp in bins >= 95% its own reach 0.9), *partial* (the
  rest: too much of the copy is unbinned or in impure bins);
- the copy's unbinned bp by contig length (< 500 bp, 500-999, >= 1 kb).
A genome takes the class of its best copy (NC > contaminated > split > partial, then share).

Ceilings, each a perfect version of one mechanism on top of the binning (a genome counts if
any copy becomes NC):
- `recruit_1k`, `recruit_500`, `recruit_all`: the copy's unbinned contigs of at least that
  length join its best bin;
- `merge`: the copy's bins that are >= 95% this genome join;
- `clean`: the best bin loses every other genome's bp;
- `merge+recruit_500+clean`: all three.
`genomes_with_a_copy`: genomes with a copy of at least `min_bin_bp`, i.e. perfect binning
of these contigs. *Real* restricts every count to copies holding 90% of the genome's length
(gains66's L), so gains that only AMBER's assembled-bp sizing rewards are left out.
For contaminated copies: the share of the best bin's foreign bp that is unlabelled
(chimeric, ambiguous or unaligned contigs) rather than another genome's.

Usage: python losses67.py REAL_DATASET GSA_DATASET NAME=BINS [NAME=BINS ...]
Prints a table and writes losses67-REAL_DATASET.json beside this file.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402

from binner.io import read_bins  # noqa: E402

ORDER = {"nc": 0, "contaminated": 1, "split": 2, "partial": 3}


def analyse(real: G.Copies, bins: dict, min_bp: int, length: dict) -> dict:
    code: dict[tuple, int] = {}
    b = np.array([code.setdefault((bins[c], s), len(code)) if c in bins else -1
                  for c, s in zip(real.ids, real.sample.tolist(), strict=True)])  # fmt: skip
    n = real.length.astype(np.float64)
    tot = np.bincount(b[b >= 0], n[b >= 0], len(code))
    unl = np.bincount(b[(b >= 0) & (real.genome < 0)], n[(b >= 0) & (real.genome < 0)], len(code))
    copy_bp, _ = real.sizes()
    # per copy: bp by bin, and unbinned bp by length class
    per: dict[tuple, dict] = {}
    for i in np.flatnonzero(real.key >= 0):
        k = (real.samples[real.sample[i]], int(real.genome[i]))
        if copy_bp[k] < min_bp:
            continue
        d = per.setdefault(k, {"bins": {}, "unb": [0.0, 0.0, 0.0]})
        if b[i] >= 0:
            d["bins"][int(b[i])] = d["bins"].get(int(b[i]), 0.0) + n[i]
        else:
            d["unb"][0 if n[i] < 500 else 1 if n[i] < 1000 else 2] += n[i]

    def nc(share: float, purity: float, size: float) -> bool:
        return share > 0.9 and purity > 0.95 and size >= min_bp

    copies = {}
    for k, d in per.items():
        size = copy_bp[k]
        if d["bins"]:
            j, x = max(d["bins"].items(), key=lambda t: t[1])
            share, pur, tj = x / size, x / tot[j], tot[j]
        else:
            x, share, pur, tj = 0.0, 0.0, 0.0, 0.0
        pure = [(y, tot[i]) for i, y in d["bins"].items() if y / tot[i] >= 0.95]
        pure_bp = sum(y for y, _ in pure)
        if nc(share, pur, tj):
            cls = "nc"
        elif share > 0.9:
            cls = "contaminated"
        elif pure_bp / size > 0.9:
            cls = "split"
        else:
            cls = "partial"
        u500, u1k = d["unb"][1] + d["unb"][2], d["unb"][2]
        ceil = {
            "recruit_1k": nc((x + u1k) / size, (x + u1k) / (tj + u1k) if tj + u1k else 0, tj + u1k),
            "recruit_500": nc((x + u500) / size, (x + u500) / (tj + u500) if tj + u500 else 0,
                              tj + u500),
            "recruit_all": nc((x + sum(d["unb"])) / size,
                              (x + sum(d["unb"])) / (tj + sum(d["unb"])) if tj + sum(d["unb"]) else 0,
                              tj + sum(d["unb"])),
            "merge": nc(pure_bp / size, pure_bp / sum(t for _, t in pure) if pure else 0,
                        sum(t for _, t in pure)),
            "clean": nc(share, 1.0 if x else 0.0, x),
        }
        allx = max(pure_bp, x) + u500
        ceil["merge+recruit_500+clean"] = nc(allx / size, 1.0, allx)
        unl_share = unl[j] / (tj - x) if d["bins"] and tj > x else 0.0
        copies[k] = {"size": size, "share": share, "purity": pur, "class": cls,
                     "real": size >= 0.9 * length[k[1]], "impurity_unlabelled": unl_share,
                     "unbinned": [round(v) for v in d["unb"]], "ceil": ceil}  # fmt: skip
    return copies


def summarise(copies: dict) -> dict:
    best: dict[int, dict] = {}
    for (_, g), c in copies.items():
        r = (ORDER[c["class"]], -c["share"])
        if g not in best or r < best[g]["rank"]:
            best[g] = {"rank": r, **c}
    classes = {k: 0 for k in ORDER}
    unb = {k: np.zeros(3) for k in ORDER}
    for c in best.values():
        classes[c["class"]] += 1
        unb[c["class"]] += np.array(c["unbinned"], dtype=float) / c["size"]
    genomes_nc = {g for (_, g), c in copies.items() if c["class"] == "nc"}
    ceilings = {}
    for name in next(iter(copies.values()))["ceil"]:
        won = {g for (_, g), c in copies.items() if c["ceil"][name]} | genomes_nc
        ceilings[name] = len(won)
    real_ceil = {}
    for name in next(iter(copies.values()))["ceil"]:
        real_ceil[name] = len({g for (_, g), c in copies.items()
                               if c["real"] and (c["ceil"][name] or c["class"] == "nc")})
    cont = [c for c in copies.values() if c["class"] == "contaminated"]
    return {
        "real_eligible_genomes": len({g for (_, g), c in copies.items() if c["real"]}),
        "real_nc_genomes": len({g for (_, g), c in copies.items() if c["real"] and c["class"] == "nc"}),
        "real_ceilings_nc_genomes": real_ceil,
        "contaminated_copies_impurity_unlabelled_median": round(float(np.median(
            [c["impurity_unlabelled"] for c in cont])), 3) if cont else None,
        "contaminated_copies_purity_median": round(float(np.median([c["purity"] for c in cont])), 3)
        if cont else None,
        "genomes_with_a_copy": len(best),
        "copies": len(copies),
        "nc_genomes": len(genomes_nc),
        "nc_copies": sum(c["class"] == "nc" for c in copies.values()),
        "genome_classes": classes,
        "copy_classes": {k: sum(c["class"] == k for c in copies.values()) for k in ORDER},
        "mean_unbinned_share_by_class (<500, 500-999, >=1k)": {
            k: [round(v / max(1, classes[k]), 3) for v in unb[k]] for k in ORDER},
        "ceilings_nc_genomes": ceilings,
        "near_misses_partial_share_0.7_0.9": sum(
            1 for c in best.values() if c["class"] == "partial" and 0.7 <= c["share"] < 0.9),
    }  # fmt: skip


def main(real_name: str, gsa_name: str, *arms: str) -> None:
    gsa = G.Copies(gsa_name)
    length, _ = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    min_bp = real.ds.protocol["min_bin_bp"]
    out = {"site": real_name, "min_bin_bp": min_bp, "arms": {}}
    sets = {}
    for arm in arms:
        name, path = arm.split("=", 1)
        copies = analyse(real, read_bins(path), min_bp, length)
        s = summarise(copies)
        sets[name] = {g for (_, g), c in copies.items() if c["class"] == "nc"}
        out["arms"][name] = s
        print(name, json.dumps(s, indent=1), flush=True)
    names = list(sets)
    for a in names:
        for b in names:
            if a < b:
                out.setdefault("pairs", {})[f"{a}|{b}"] = {
                    f"only_{a}": len(sets[a] - sets[b]), f"only_{b}": len(sets[b] - sets[a])}
    (HERE / f"losses67-{real_name}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
