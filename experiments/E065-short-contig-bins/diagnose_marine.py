"""E065: marine's real coverage, and perfect overlap linking across samples (truth).

CAMI's mapping files give each gold-standard contig's reference sequence, position and read
count. From them, per genome copy (one genome in one sample):
1. the share of the genome that its contigs cover, against `common65.copies`' estimate
   from contig lengths alone. A genome's length is the sum over its reference sequences of
   the last position any contig of the ten samples reaches (a slight underestimate for
   genomes seen in few places);
2. *perfect overlap linking*: the contigs of all ten samples merged wherever two overlap by
   at least `MIN_OVERLAP` bp on the same reference sequence, as a perfect overlap graph
   would. A contig then counts with the length of its merged piece. How many genomes
   would be reachable (E064's classes) if v0's length floors applied to the pieces?

Usage: python diagnose_marine.py MAPPING_DIR
Output: marine-linking.json beside this script.
"""

from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common65 as C  # noqa: E402

MIN_OVERLAP = 31
COLUMNS = ("#anonymous_contig_id", "genome_id", "contig_id", "number_reads",
           "start_position", "end_position")  # fmt: skip


def main(mapping_dir: str) -> None:
    s = C.load("cami2-marine", sequences=False)
    cp = C.copies(s)
    where = {c: i for i, c in enumerate(s.ids)}
    where_g = {g: i for i, g in enumerate(s.genome_names)}
    ref: dict[tuple[int, str], int] = {}
    seq = np.full(s.n, -1, dtype=np.int64)
    lo, hi = np.zeros(s.n, dtype=np.int64), np.zeros(s.n, dtype=np.int64)
    reads = np.zeros(s.n)
    for path in sorted(Path(mapping_dir).glob("*.gsa_mapping.tsv.gz")):
        with gzip.open(path, "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            a, g, r, c, b, e = (head.index(x) for x in COLUMNS)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                i = where[f[a]]
                seq[i] = ref.setdefault((where_g[f[g]], f[r]), len(ref))
                lo[i], hi[i], reads[i] = int(f[b]), int(f[e]), float(f[c])
    if (seq < 0).any():
        raise SystemExit(f"{(seq < 0).sum()} contigs without a position")
    print(f"{len(ref)} reference sequences; e.g. {list(ref)[:3]}")
    # 1. covered share of the reference, per copy
    last = np.zeros(len(ref))
    np.maximum.at(last, seq, hi)
    owner = np.array([g for g, _ in ref])
    glen = np.bincount(owner, last, len(s.genome_names))
    ok = s.copy >= 0
    coverage = np.bincount(s.copy[ok], reads[ok] * C.READ, len(cp["size"])) / glen[s.copy_genome]
    known = glen[s.copy_genome] > 0
    covered = np.where(known, cp["size"] / np.maximum(glen[s.copy_genome], 1), np.nan)
    est = cp["covered"]
    use = known & (cp["size"] >= 50_000)
    diff = est[use] - covered[use]
    agree = (est[use] >= 0.9) == (covered[use] >= 0.9)
    print(f"estimate - truth over {use.sum()} copies: median {np.median(diff):+.3f}, "
          f"5-95% {np.percentile(diff, 5):+.3f} to {np.percentile(diff, 95):+.3f}; "
          f"same side of 90%: {agree.mean():.3f}")  # fmt: skip
    low = use & (coverage < 8)
    print(f"coverage estimate / truth under 8x: median "
          f"{np.median(cp['coverage'][low] / coverage[low]):.2f}")  # fmt: skip
    # 2. merged pieces over all samples
    order = np.lexsort((lo, seq))
    q, b, e = seq[order], lo[order], hi[order]
    piece = np.zeros(s.n, dtype=np.int64)
    start = np.zeros(s.n, dtype=np.int64)
    end = np.zeros(s.n, dtype=np.int64)
    k, cur_q, cur_b, cur_e = -1, -1, 0, 0
    for t in range(s.n):
        if q[t] != cur_q or b[t] > cur_e - MIN_OVERLAP + 1:
            if k >= 0:
                start[k], end[k] = cur_b, cur_e
            k, cur_q, cur_b, cur_e = k + 1, q[t], b[t], e[t]
        else:
            cur_e = max(cur_e, e[t])
        piece[order[t]] = k
    start[k], end[k] = cur_b, cur_e
    linked = (end - start + 1)[piece]
    print(f"{k + 1} merged pieces from {s.n} contigs")
    out = {"copies": len(est), "median_difference": float(np.median(diff)),
           "same_side_of_90": float(agree.mean())}  # fmt: skip
    n = s.length[ok].astype(np.float64)
    best: dict[str, np.ndarray] = {}
    for kind, size_by in (("contigs", s.length), ("linked pieces", linked)):
        for floor in (500, 1000, 2500):
            bp = np.bincount(s.copy[ok], n * (size_by[ok] >= floor), len(est))
            reach = (bp > 0.9 * cp["size"]) & (bp >= C.FLOOR_BP)
            genomes = np.unique(s.copy_genome[reach])
            real = np.unique(s.copy_genome[reach & (covered >= 0.9)])
            best[f"{kind} >= {floor}"] = genomes
            out[f"{kind} >= {floor}"] = {"genomes": len(genomes), "real": len(real)}
            print(f"  reachable from {kind} >= {floor}: {len(genomes)} genomes, "
                  f"{len(real)} with a reachable copy covering 90% of its genome")  # fmt: skip
    # the classes of genomes by their best copy, with true coverage
    for c, name in enumerate(C.CLASSES):
        ids = {}
        for j in np.flatnonzero(known):
            g = s.copy_genome[j]
            key = (cp["class"][j], -covered[j])
            if g not in ids or key < ids[g]:
                ids[g] = key
        share = np.array([-x[1] for x in ids.values() if x[0] == c])
        top = [np.max(coverage[(s.copy_genome == g)]) for g, x in ids.items() if x[0] == c]
        if len(share):
            out[name] = {"genomes": len(share), "median_covered": float(np.median(share)),
                         "covered_90": int((share >= 0.9).sum()),
                         "median_best_coverage": float(np.median(top))}  # fmt: skip
            print(f"  {name}: {len(share)} genomes, median share sequenced {np.median(share):.2f}, "
                  f"{(share >= 0.9).sum()} at 90% or more, median best coverage "
                  f"{np.median(top):.2f}")  # fmt: skip
    (C.HERE / "marine-linking.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
