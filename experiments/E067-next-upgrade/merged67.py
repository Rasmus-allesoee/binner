"""E067: which genomes a binning merges into the bins of the real genomes it loses (truth).

For every real genome (gains66's L) that the binning does not recover as NC, its best
copy's best bin (bins split by sample) and the genome contributing the most foreign bp:
- the taxonomic relation (same species, same genus, other; CAMI's genome taxonomy);
- whether the bin is a pooled version (`pooled_` ids) or a per-sample bin;
- how differently the two genomes are abundant across the site's samples (CAMI's true
  relative abundances): the Pearson correlation of log abundance over the samples where
  either is present, and the largest |log2 ratio| between them;
- how much of the foreign bp that genome makes up.

Usage: python merged67.py REAL_DATASET GSA_DATASET SITE NAME=BINS [...]
(SITE names the folders under data/cami2-taxonomy, e.g. cami2-oral.)
"""

from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402

from binbench.datasets import data_root  # noqa: E402
from binner.io import read_bins  # noqa: E402


def taxonomy(site: str) -> dict:
    out = {}
    with open(data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t"), strict=True))
            if r["site"] == site:
                out[r["genome_id"]] = (r["species_taxid"], r["genus_taxid"], r["species"])
    return out


def abundance(site: str, samples: list[str]) -> dict:
    ab: dict[str, np.ndarray] = defaultdict(lambda: np.zeros(len(samples)))
    for j, s in enumerate(samples):
        with open(data_root() / "cami2-taxonomy" / "abundance" / site / f"abundance{s[1:]}.tsv") as fh:
            for line in fh:
                g, a = line.split()
                ab[g][j] = float(a)
    return ab


def main(real_name: str, gsa_name: str, site: str, *arms: str) -> None:
    gsa = G.Copies(gsa_name)
    length, _ = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    names = {i: g for g, i in real.names.items()}
    tax = taxonomy(site)
    ab = abundance(site, real.samples)
    min_bp = real.ds.protocol["min_bin_bp"]
    copy_bp, _ = real.sizes()
    idx = {c: i for i, c in enumerate(real.ids)}
    out = {}
    for arm in arms:
        name, path = arm.split("=", 1)
        bins = read_bins(path)
        members = defaultdict(list)
        for c, b in bins.items():
            i = idx[c]
            members[(b, int(real.sample[i]))].append(i)
        comp = {}  # bin -> Counter(genome -> bp), total
        for key, ii in members.items():
            cnt = Counter()
            for i in ii:
                cnt[int(real.genome[i])] += int(real.length[i])
            comp[key] = (cnt, sum(cnt.values()))
        best_bin: dict[tuple, tuple] = {}
        for key, (cnt, tot) in comp.items():
            for g, x in cnt.items():
                if g >= 0 and x > best_bin.get((key[1], g), (None, 0))[1]:
                    best_bin[(key[1], g)] = (key, x)
        rows = []
        for g in range(len(real.names)):
            cands = [s for s in range(len(real.samples))
                     if copy_bp.get((real.samples[s], g), 0) >= max(min_bp, 0.9 * length[g])]  # fmt: skip
            if not cands:
                continue
            best, lost = None, True
            for s in cands:
                size = copy_bp[(real.samples[s], g)]
                key, x = best_bin.get((s, g), (None, 0))
                if key is None:
                    continue
                cnt, tot = comp[key]
                share, pur = x / size, x / tot
                if share > 0.9 and pur > 0.95 and tot >= min_bp:
                    lost = False
                    break
                if best is None or share > best[1]:
                    best = (key, share, pur)
            if not lost or best is None:
                continue
            key, share, pur = best
            cnt, tot = comp[key]
            foreign = {h: x for h, x in cnt.items() if h != g and h >= 0}
            if not foreign:
                continue
            h = max(foreign, key=foreign.get)
            gi, hi = names[g], names[h]
            tg, th = tax.get(gi), tax.get(hi)
            rel = ("same species" if tg and th and tg[0] == th[0] else
                   "same genus" if tg and th and tg[1] == th[1] else "other")  # fmt: skip
            a, b = ab[gi], ab[hi]
            both = (a > 0) | (b > 0)
            la, lb = np.log2(a[both] + 1e-6), np.log2(b[both] + 1e-6)
            corr = float(np.corrcoef(la, lb)[0, 1]) if both.sum() > 2 and la.std() > 0 and lb.std() > 0 else None
            pres = (a > 0) & (b > 0)
            ratio = float(np.max(np.abs(np.log2(a[pres] / b[pres])))) if pres.any() else None
            rows.append({"genome": gi, "contaminant": hi, "relation": rel,
                         "bin": key[0], "sample": real.samples[key[1]],
                         "species": tg[2] if tg else None, "pooled": key[0].startswith("pooled_"),
                         "share": round(share, 3), "purity": round(pur, 3),
                         "contaminant_share_of_foreign": round(foreign[h] / sum(foreign.values()), 3),
                         "contaminant_bp": int(foreign[h]),
                         "samples_both_present": int(pres.sum()),
                         "samples_only_one": int((both & ~pres).sum()),
                         "abundance_log_corr": None if corr is None else round(corr, 3),
                         "max_abs_log2_ratio_where_both": None if ratio is None else round(ratio, 2)})  # fmt: skip
        summary = {
            "lost_with_foreign": len(rows),
            "relation": dict(Counter(r["relation"] for r in rows)),
            "pooled_bins": sum(r["pooled"] for r in rows),
            "median_contaminant_share_of_foreign": float(np.median([r["contaminant_share_of_foreign"] for r in rows])),
            "pairs_with_a_sample_where_only_one_is_present": sum(r["samples_only_one"] > 0 for r in rows),
            "pairs_with_2fold_difference_somewhere": sum((r["max_abs_log2_ratio_where_both"] or 0) >= 1 for r in rows),
            "pairs_abundance_corr_below_0.5": sum((r["abundance_log_corr"] is not None and r["abundance_log_corr"] < 0.5) for r in rows),
        }  # fmt: skip
        out[name] = {"summary": summary, "rows": rows}
        print(name, json.dumps(summary, indent=1))
        for r in rows[:60]:
            print(f"  {r['relation']:12} pooled={int(r['pooled'])} share={r['share']:.2f} "
                  f"pur={r['purity']:.2f} cshare={r['contaminant_share_of_foreign']:.2f} "
                  f"both={r['samples_both_present']} one={r['samples_only_one']} "
                  f"corr={r['abundance_log_corr']} maxlog2={r['max_abs_log2_ratio_where_both']} {r['species']}")  # fmt: skip
    (HERE / f"merged67-{real_name}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
