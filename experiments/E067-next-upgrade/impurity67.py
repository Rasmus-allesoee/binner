"""E067: what a binning's lost real genomes look like on a real-assembly site (truth).

For every genome with a *real* copy (labelled bp >= 90% of the genome's length L, gains66)
that the binning does not recover as NC, the best copy's best bin (bins split by sample):
its share of the copy, its purity, and the foreign bp by label status (another genome's
labelled contigs, chimeric, ambiguous, unaligned; label.py) and contig length (< 5 kb or
>= 5 kb, DeepMM's floor). Ambiguous contigs whose best or second genome is this genome are
counted apart: they hold sequence the genome shares with a strain, so calling them foreign
is a property of truth by alignment.

Ceilings on these genomes (a genome counts if its best copy becomes NC):
- `no_chimeric_5k`: chimeric contigs >= 5 kb leave the bin (a perfect DeepMM-like step);
- `no_chimeric`: every chimeric contig leaves;
- `shared_ambiguous_ok`: ambiguous contigs naming this genome count as its own;
- `no_other_genomes`: another genome's labelled contigs leave (perfect strain separation);
- `clean`: every foreign bp leaves; `clean+recruit_500`: and its unbinned contigs >= 500 bp join.

Usage: python impurity67.py REAL_DATASET GSA_DATASET LABELS_DIR NAME=BINS [...]
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402

from binner.io import read_bins  # noqa: E402


def labels(folder: Path, names: dict) -> dict:
    out = {}
    for f in sorted(folder.glob("*.labels.tsv.gz")):
        with gzip.open(f, "rt") as fh:
            fh.readline()
            for line in fh:
                c, n, status, g, _, _, second, _ = line.rstrip("\n").split("\t")
                out[c] = (status, names.get(g, -1), names.get(second, -1))
    return out


def main(real_name: str, gsa_name: str, label_dir: str, *arms: str) -> None:
    gsa = G.Copies(gsa_name)
    length, _ = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    lab = labels(Path(label_dir), real.names)
    min_bp = real.ds.protocol["min_bin_bp"]
    copy_bp, _ = real.sizes()
    idx = {c: i for i, c in enumerate(real.ids)}
    out = {}
    for arm in arms:
        name, path = arm.split("=", 1)
        bins = read_bins(path)
        members = defaultdict(list)  # (bin, sample) -> contig indices
        for c, b in bins.items():
            i = idx[c]
            members[(b, int(real.sample[i]))].append(i)
        by_copy = defaultdict(lambda: defaultdict(float))  # copy -> bin -> bp
        for key, ii in members.items():
            for i in ii:
                if real.genome[i] >= 0:
                    by_copy[(int(real.sample[i]), int(real.genome[i]))][key] += real.length[i]
        unbinned = defaultdict(float)
        for i in range(len(real.ids)):
            if real.ids[i] not in bins and real.genome[i] >= 0 and real.length[i] >= 500:
                unbinned[(int(real.sample[i]), int(real.genome[i]))] += real.length[i]
        rows, ceil = [], Counter()
        for g in range(len(real.names)):
            cands = [(s, g) for s in range(len(real.samples))
                     if copy_bp.get((real.samples[s], g), 0) >= max(min_bp, 0.9 * length[g])]  # fmt: skip
            if not cands:
                continue
            best = None
            for s, _ in cands:
                size = copy_bp[(real.samples[s], g)]
                d = by_copy.get((s, g), {})
                if not d:
                    r = {"share": 0.0, "purity": 0.0, "size": size, "bin": None, "s": s}
                else:
                    key, x = max(d.items(), key=lambda t: t[1])
                    tot = sum(real.length[i] for i in members[key])
                    r = {"share": x / size, "purity": x / tot, "size": size, "bin": key, "s": s,
                         "x": x, "tot": tot}  # fmt: skip
                if best is None or (r["share"] > 0.9 and r["purity"] > 0.95) or r["share"] > best["share"]:
                    best = r
                    if r["share"] > 0.9 and r["purity"] > 0.95:
                        break
            nc = best["share"] > 0.9 and best["purity"] > 0.95 and best.get("tot", 0) >= min_bp
            if nc:
                ceil["nc"] += 1
                continue
            foreign = Counter()
            if best["bin"] is not None:
                for i in members[best["bin"]]:
                    if real.genome[i] == g:
                        continue
                    status, lg, l2 = lab.get(real.ids[i], ("unaligned", -1, -1))
                    big = "5k+" if real.length[i] >= 5000 else "<5k"
                    if status == "ambiguous" and g in (lg, l2):
                        cls = "ambiguous_shared"
                    elif status == "labelled":
                        cls = "other_genome"
                    else:
                        cls = status
                    foreign[f"{cls} {big}"] += int(real.length[i])
            x, tot, size = best.get("x", 0.0), best.get("tot", 0.0), best["size"]
            ub = unbinned.get((best["s"], g), 0.0)

            def ok(keep_x, drop, add=0.0):
                t = tot - drop + add
                return (keep_x + add) / size > 0.9 and t > 0 and (keep_x + add) / t > 0.95 and t >= min_bp

            f = foreign
            ch5, ch = f["chimeric 5k+"], f["chimeric 5k+"] + f["chimeric <5k"]
            sh = f["ambiguous_shared 5k+"] + f["ambiguous_shared <5k"]
            oth = f["other_genome 5k+"] + f["other_genome <5k"]
            allf = sum(f.values())
            ceil["no_chimeric_5k"] += ok(x, ch5)
            ceil["no_chimeric"] += ok(x, ch)
            ceil["shared_ambiguous_ok"] += ok(x + sh, 0) if tot else 0
            ceil["no_other_genomes"] += ok(x, oth)
            ceil["clean"] += ok(x, allf)
            ceil["clean+recruit_500"] += ok(x, allf, ub)
            rows.append({"genome": g, "share": round(best["share"], 3),
                         "purity": round(best["purity"], 3), "foreign": dict(f),
                         "unbinned_500_share": round(ub / size, 3)})  # fmt: skip
        tot_f = Counter()
        for r in rows:
            tot_f.update(r["foreign"])
        kinds = Counter()
        for r in rows:
            if r["share"] > 0.9:
                kinds["complete, impure"] += 1
            elif r["purity"] > 0.95:
                kinds["pure, incomplete"] += 1
            elif r["share"] > 0.0:
                kinds["impure and incomplete"] += 1
            else:
                kinds["unbinned"] += 1
        res = {"real_genomes": int(ceil["nc"]) + len(rows), "real_nc": int(ceil["nc"]), "lost": len(rows),
               "lost_kinds": dict(kinds),
               "lost_ceilings_added": {k: int(v) for k, v in ceil.items() if k != "nc"},
               "foreign_bp_of_lost_best_bins": {k: int(v) for k, v in tot_f.most_common()},
               "lost_share_median": float(np.median([r["share"] for r in rows])),
               "lost_purity_median": float(np.median([r["purity"] for r in rows])),
               "lost_unbinned_500_share_median": float(np.median([r["unbinned_500_share"]
                                                                  for r in rows]))}  # fmt: skip
        out[name] = res
        print(name, json.dumps(res, indent=1), flush=True)
    (HERE / f"impurity67-{real_name}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
