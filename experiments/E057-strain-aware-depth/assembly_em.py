"""E057 diagnosis: why EM over the concatenated assemblies hurt, and depths per assembly.

Truth is used here only, on dev sites, for the summary; the depth tables use none.

Multi-split maps each sample's reads to the concatenation of all sample assemblies, which
holds a copy of each genome in every assembly that assembled it. strobealign --aemb
splits a read tied over n placements 1/n each; the patched EM (strobealign-em.patch)
splits it by contig abundance over all n. A copy that another assembly also holds, in a
longer or better-covered contig, then loses its reads to that copy (EM's maximum-
likelihood answer for redundant references), whatever its genome.

From the equivalence classes the patched strobealign wrote for each sample
(`<sample>.classes.tsv.gz`: mate-1 bases, mate-2 bases, placements as contig indices
c1,c2,c1,c2,... in reference order), this script
1. checks that the 1/n split over each class reproduces the plain --aemb column;
2. splits each class into its placements per assembly (the sample prefix of the contig
   name) and gives every assembly the read's full bases, as if the reads were mapped to
   that assembly alone (tied placements are those tied for the best score over all
   assemblies, so this approximates per-assembly mapping):
   - asm-split: 1/n over the assembly's placements;
   - asm-em: EM within each assembly (the patch's rule: a placement's share is
     proportional to sqrt(abundance(c1) * abundance(c2)); up to 1000 iterations, or
     until the bases moved fall below 1e-6 of all bases), started from asm-split;
3. writes `depth-asm-split.tsv.gz` and `depth-asm-em.tsv.gz` (the card's header and rows);
4. summarises, on v0's eligible contigs of a known genome (E053's run): the share of
   mapped bases tied within one assembly and across assemblies; the ratio of EM to
   plain depth (summed over samples) by the contig's share of cross-assembly ties, for
   contigs of twin genomes (E054) and of the others; and each genome-sample target's
   bp-weighted spread in the z-scored log1p depth block (as ceiling.py), per table.

Usage: python assembly_em.py SITE AEMB_DIR OUT_DIR [--oracle PATH] [--workers N]
Output: the two depth tables in OUT_DIR, assembly-em-<site>.json next to this script.
"""

from __future__ import annotations

import argparse
import gzip
import importlib.util
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.io import read_depth, read_fasta

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MAX_ITERATIONS = 1000
TOLERANCE = 1e-6
BINS = (0.0, 0.25, 0.5, 0.75, 1.0001)

_spec = importlib.util.spec_from_file_location(
    "e051_diagnostics", ROOT / "experiments" / "E051-multisplit" / "diagnostics.py"
)
d51 = importlib.util.module_from_spec(_spec)
sys.modules["e051_diagnostics"] = d51
_spec.loader.exec_module(d51)


def read_classes(path: Path) -> tuple[np.ndarray, ...]:
    """Mate-1 bases and mate-2 bases per class; c1, c2 and the class of each placement."""
    b1, b2, counts, parts = [], [], [], []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            a, b, c = line.rstrip("\n").split("\t")
            b1.append(float(a))
            b2.append(float(b))
            parts.append(c)
            counts.append(c.count(",") + 1)
    flat = np.fromstring(",".join(parts), dtype=np.int64, sep=",")
    del parts
    n_placements = np.array(counts, dtype=np.int64) // 2
    if flat.size != 2 * n_placements.sum():
        raise SystemExit(f"{path}: {flat.size} contig indices, expected {2 * n_placements.sum()}")
    cls = np.repeat(np.arange(len(counts)), n_placements)
    return np.array(b1), np.array(b2), flat[0::2], flat[1::2], cls


def split_bases(b1, b2, c1, c2, cls, group, n_contigs, share=None):
    """Bases per contig when each group's bases go to its placements by `share` (1/n)."""
    if share is None:
        share = 1.0 / np.bincount(group)[group]
    return np.bincount(c1, b1[cls] * share, n_contigs) + np.bincount(c2, b2[cls] * share, n_contigs)


def em_within(b1, b2, c1, c2, cls, group, lengths, start) -> tuple[np.ndarray, int]:
    """The patch's EM, run within groups (a class's placements in one assembly)."""
    n = len(lengths)
    size = np.bincount(group)
    single = size[group] == 1
    fixed = np.bincount(c1[single], b1[cls[single]], n) + np.bincount(
        c2[single], b2[cls[single]], n
    )
    m = ~single
    c1m, c2m = c1[m], c2[m]
    bm1, bm2 = b1[cls[m]], b2[cls[m]]
    _, gm = np.unique(group[m], return_inverse=True)
    even = 1.0 / np.bincount(gm)[gm]
    total = float((b1[cls] / size[group]).sum() + (b2[cls] / size[group]).sum())
    theta = start / lengths
    prev = None
    for it in range(1, MAX_ITERATIONS + 1):
        w = np.sqrt(theta[c1m] * theta[c2m])
        denom = np.bincount(gm, w)[gm]
        share = np.divide(w, denom, out=even.copy(), where=denom > 0)
        moved = np.bincount(c1m, bm1 * share, n) + np.bincount(c2m, bm2 * share, n)
        theta = (fixed + moved) / lengths
        if prev is not None and np.abs(moved - prev).sum() / 2 < TOLERANCE * total:
            return theta, it
        prev = moved
    return theta, MAX_ITERATIONS


def one_sample(path: Path, asm: np.ndarray, n_asm_total: int, lengths: np.ndarray,
               plain: np.ndarray) -> dict:  # fmt: skip
    """Per-assembly depths (asm-split, asm-em) and base shares for one sample's classes."""
    t0 = time.perf_counter()
    n = len(lengths)
    b1, b2, c1, c2, cls = read_classes(path)
    n_cls = len(b1)
    a1, a2 = asm[c1], asm[c2]
    # Plain: 1/n over all placements of a class.
    n_pl = np.bincount(cls, minlength=n_cls)
    plain_bases = split_bases(b1, b2, c1, c2, cls, cls, n)
    rel = np.abs(plain_bases / np.maximum(lengths, 1) - plain) / (1 + plain)
    if rel.max() > 1e-5:
        raise SystemExit(f"{path}: classes do not reproduce the plain column ({rel.max():.2e})")
    # Classes by the assemblies they touch.
    uniq, group = np.unique(cls * n_asm_total + a1, return_inverse=True)
    n_asm = np.bincount(uniq // n_asm_total, minlength=n_cls)
    size = np.bincount(group)
    class_bases = b1 + b2
    total = class_bases.sum()
    across = n_asm[cls] > 1
    across_bases = split_bases(b1, b2, c1[across], c2[across], cls[across], cls[across], n,
                               1.0 / n_pl[cls[across]])  # fmt: skip
    split = split_bases(b1, b2, c1, c2, cls, group, n)
    theta, iterations = em_within(b1, b2, c1, c2, cls, group, lengths, split)
    competing = np.bincount(cls, size[group] > 1, minlength=n_cls) > 0
    stats = {
        "classes": n_cls,
        "placements": len(c1),
        "pairs_across_assemblies": int((a1 != a2).sum()),
        "bases_unique": round(float(class_bases[n_pl == 1].sum() / total), 4),
        "bases_tied_within_one_assembly": round(
            float(class_bases[(n_pl > 1) & (n_asm == 1)].sum() / total), 4
        ),
        "bases_tied_across_assemblies": round(float(class_bases[n_asm > 1].sum() / total), 4),
        "bases_with_ties_inside_an_assembly": round(float(class_bases[competing].sum() / total), 4),
        "asm_em_iterations": iterations,
        "seconds": round(time.perf_counter() - t0),
    }
    return {"stats": stats, "split": split / np.maximum(lengths, 1), "em": theta,
            "across": across_bases, "plain": plain_bases}  # fmt: skip


def spreads(dep: np.ndarray, members: dict, lengths: np.ndarray) -> list[float]:
    out = []
    for m in members.values():
        if len(m) < 5:
            continue
        x, w = dep[m], lengths[m]
        centre = np.average(x, axis=0, weights=w)
        out.append(float(np.average(np.linalg.norm(x - centre, axis=1), weights=w)))
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("aemb_dir", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--oracle", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    ds = load_registry()[args.site]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with open(ds.path("depth")) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    samples = header[1:]

    t0 = time.perf_counter()
    names, plain, em = [], {}, {}
    for s in samples:
        with open(args.aemb_dir / f"{s}.tsv") as fh:
            rows = [line.rstrip("\n").split("\t") for line in fh]
        if not names:
            names = [r[0] for r in rows]
        elif [r[0] for r in rows] != names:
            raise SystemExit(f"{s}: contig order differs")
        plain[s] = np.array([float(r[1]) for r in rows])
        em[s] = np.array([float(r[2]) for r in rows])
    index = {c: i for i, c in enumerate(names)}
    lengths = np.zeros(len(names))
    for name, seq in read_fasta(ds.path("contigs")):
        lengths[index[name]] = len(seq)
    asm_names, asm = np.unique([c.split(d51.SEPARATOR, 1)[0] for c in names],
                               return_inverse=True)  # fmt: skip
    n = len(names)
    print(f"{n} contigs in {len(asm_names)} assemblies; read in {time.perf_counter() - t0:.0f} s",
          flush=True)  # fmt: skip

    out: dict = {"site": args.site, "samples": {}}
    tables = {"asm-split": {}, "asm-em": {}}
    across_bases = np.zeros(n)
    plain_bases_all = np.zeros(n)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            s: pool.submit(
                one_sample,
                args.aemb_dir / f"{s}.classes.tsv.gz",
                asm,
                len(asm_names),
                lengths,
                plain[s],
            )  # fmt: skip
            for s in samples
        }
        for s in samples:
            r = futures[s].result()
            tables["asm-split"][s] = r["split"]
            tables["asm-em"][s] = r["em"]
            across_bases += r["across"]
            plain_bases_all += r["plain"]
            out["samples"][s] = r["stats"]
            print(s, r["stats"], flush=True)

    for name, cols in tables.items():
        with gzip.open(args.out_dir / f"depth-{name}.tsv.gz", "wt", compresslevel=6) as fh:
            fh.write("\t".join(header) + "\n")
            for i, c in enumerate(names):
                fh.write(c + "\t" + "\t".join(f"{cols[s][i]:.6f}" for s in samples) + "\n")

    # Truth-side summary on v0's eligible contigs (E053's run).
    run = d51.Run(d51.latest(args.site, "E053"))
    ids, elig_len = run.ids, run.lengths.astype(float)
    rows = np.array([index[c] for c in ids])
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    keys = np.array([split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    known = keys != UNKNOWN_GENOME
    members = {}
    for key, p in origin.items():
        m = np.flatnonzero(keys == key)
        if len(m):
            members[p] = m
    with open(ROOT / "experiments" / "E054-taxonomy-headroom" / f"twins-{args.site}.json") as fh:
        twin_pairs = [r for r in json.load(fh)["pairs"] if r["twin_like"]]
    twin_targets = {tuple(r["pair"]) for r in twin_pairs} | {
        (r["pair"][0], r["partner"]) for r in twin_pairs
    }
    twin = np.zeros(len(ids), dtype=bool)
    for p in twin_targets:
        if p in members:
            twin[members[p]] = True

    plain_sum = sum(plain[s][rows] for s in samples)
    em_sum = sum(em[s][rows] for s in samples)
    ratio = (em_sum + 1e-3) / (plain_sum + 1e-3)
    across_share = across_bases[rows] / np.maximum(plain_bases_all[rows], 1e-9)
    by_share = {}
    for lo, hi in zip(BINS[:-1], BINS[1:], strict=True):
        for label, sel in (("twin", twin), ("other", ~twin)):
            m = known & sel & (across_share >= lo) & (across_share < hi)
            by_share[f"{label} {lo:.2f}-{min(hi, 1):.2f}"] = {
                "contigs": int(m.sum()),
                "median_em_over_plain": round(float(np.median(ratio[m])), 3) if m.any() else None,
                "share_below_quarter": round(float((ratio[m] < 0.25).mean()), 4)
                if m.any()
                else None,
            }
    out["em_over_plain_by_cross_assembly_share"] = by_share
    out["median_cross_assembly_share"] = {
        "twin": round(float(np.median(across_share[known & twin])), 4),
        "other": round(float(np.median(across_share[known & ~twin])), 4),
    }

    depth_paths = {"card": ds.path("depth")}
    depth_paths |= {k: args.out_dir / f"depth-{k}.tsv.gz" for k in tables}
    em_path = args.aemb_dir.parent / "depth-em.tsv.gz"
    if em_path.exists():
        depth_paths["em"] = em_path
    if args.oracle:
        depth_paths["oracle"] = args.oracle
    out["target_spread"] = {}
    for name, path in depth_paths.items():
        dep = standardize(np.log1p(read_depth(path).rows(ids)))
        sp = spreads(dep, members, elig_len)
        out["target_spread"][name] = {"targets": len(sp),
                                      "median": round(float(np.median(sp)), 4)}  # fmt: skip
    print(json.dumps({k: v for k, v in out.items() if k != "samples"}, indent=1), flush=True)
    (HERE / f"assembly-em-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
