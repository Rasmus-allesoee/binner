"""E070, research for the next upgrade: can an unsupervised split clean mixed bins? (truth)

Usage: python split70.py REAL_DATASET GSA_DATASET BINS OUT_JSON

On a real-assembly site with truth (Oral's), the default's final bins (per sample). Each bin's
contigs are described by v0's features: canonical tetranucleotide frequencies (log, centred)
and log1p depth in every plain depth column, standardised in the bin and reduced to at most
10 principal components, then split by k-means (k = 2, 3, 4) weighted by contig length.

- *Ceiling:* for each genome copy the bins do not make NC but whose best bin holds > 90% of it
  (cleaning alone could rescue it), does some set of clusters make it NC (truth as pool67.py)?
  That is a perfect decision over the split; it bounds any rule built on these splits.
- *A truth-free rule:* in every bin of at least 20 contigs, split with k = 2 and, if the
  clusters' silhouette (on up to 1,500 contigs) is at least t, keep the larger cluster by bp
  and drop the other. NC and real NC over all bins, against the bins as they are: genomes
  gained and genomes broken, for t in 0.15 … 0.5.
E061 (gold standard) found a nearest-neighbour vote frees 8 of 30 mixtures; on real assemblies
the partners are mostly other species (E067), which may split better.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import gains66 as G  # noqa: E402


from binner.features.composition import kmer_frequencies  # noqa: E402
from binner.io import read_bins, read_depth, read_fasta  # noqa: E402

THRESHOLDS = (0.15, 0.2, 0.25, 0.3, 0.4, 0.5)


def main(real_name, gsa_name, bins_path, out) -> None:
    gsa = G.Copies(gsa_name)
    length, _ = G.genome_lengths(gsa)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    min_bp = real.ds.protocol["min_bin_bp"]
    copy_bp, _ = real.sizes()
    where = {c: i for i, c in enumerate(real.ids)}
    L, key = real.length, real.key

    by = defaultdict(list)
    for c, b in read_bins(bins_path).items():
        by[(b, c.split("C", 1)[0])].append(where[c])
    bins = [np.array(sorted(v)) for v in by.values()]
    binned = np.unique(np.concatenate(bins))
    want = {real.ids[i] for i in binned}
    seqs = {}
    for name, seq in read_fasta(real.ds.path("contigs")):
        if name in want:
            seqs[name] = seq
    names = [real.ids[i] for i in binned]
    tnf = np.log(kmer_frequencies([seqs[n] for n in names], 4, 1.0))
    tnf -= tnf.mean(axis=1, keepdims=True)
    table = read_depth(real.ds.path("depth"))
    plain = [c for c, s in enumerate(table.samples) if not s.endswith("_asm_em")]
    dep = np.log1p(table.rows(names)[:, plain])
    feat_row = {int(r): k for k, r in enumerate(binned)}
    X_all = np.hstack([tnf, dep])

    def copy_nc(rows):
        rows = rows[rows >= 0]
        if len(rows) == 0 or L[rows].sum() < min_bp:
            return None
        k = key[rows]
        ok = k >= 0
        if not ok.any():
            return None
        u, inv = np.unique(k[ok], return_inverse=True)
        bp = np.bincount(inv, L[rows][ok].astype(float))
        j = int(np.argmax(bp))
        s, g = divmod(int(u[j]), 10**6)
        size = copy_bp[(real.samples[s], g)]
        return (s, g) if bp[j] > 0.9 * size and bp[j] > 0.95 * L[rows].sum() else None

    def genomes(copies, real_only):
        return {g for s, g in copies
                if not real_only or copy_bp[(real.samples[s], g)] >= 0.9 * length[g]}  # fmt: skip

    def split(rows, k, seed=0):
        X = X_all[[feat_row[int(r)] for r in rows]]
        X = (X - X.mean(0)) / (X.std(0) + 1e-9)
        X = PCA(n_components=min(10, X.shape[1], len(rows) - 1), random_state=seed).fit_transform(X)
        km = KMeans(n_clusters=k, n_init=5, random_state=seed).fit(X, sample_weight=L[rows])
        return X, km.labels_

    base = {c for b in bins if (c := copy_nc(b))}
    best = {}  # lost copy -> its best bin (most of its bp)
    for i, b in enumerate(bins):
        k = key[b]
        for kk in np.unique(k[k >= 0]):
            s, g = divmod(int(kk), 10**6)
            bp = float(L[b][k == kk].sum())
            if (s, g) not in base and bp > best.get((s, g), (0.0, -1))[0]:
                best[(s, g)] = (bp, i)
    cleanable = {sg: i for sg, (bp, i) in best.items()
                 if bp > 0.9 * copy_bp[(real.samples[sg[0]], sg[1])]
                 and copy_bp[(real.samples[sg[0]], sg[1])] >= min_bp}  # fmt: skip

    rescued = defaultdict(set)
    for sg, i in cleanable.items():
        b = bins[i]
        if len(b) < 4:
            continue
        for k in (2, 3, 4):
            if len(b) <= k:
                continue
            _, lab = split(b, k)
            for mask in range(1, 2**k - 1):
                keep = b[np.isin(lab, [c for c in range(k) if mask >> c & 1])]
                if copy_nc(keep) == sg:
                    rescued[k].add(sg)
                    break
    report = {"dataset": real_name, "bins": len(bins), "nc": len(genomes(base, False)),
              "real_nc": len(genomes(base, True)), "cleanable_copies": len(cleanable),
              "cleanable_new_nc": len(genomes(cleanable, False) - genomes(base, False)),
              "cleanable_new_real_nc": len(genomes(cleanable, True) - genomes(base, True)),
              "split_ceiling": {}}  # fmt: skip
    every = set()
    for k in (2, 3, 4):
        every |= rescued[k]
        report["split_ceiling"][f"k{k}"] = {
            "copies": len(rescued[k]),
            "new_nc": len(genomes(rescued[k], False) - genomes(base, False)),
            "new_real_nc": len(genomes(rescued[k], True) - genomes(base, True)),
        }
    report["split_ceiling"]["any_k"] = {
        "copies": len(every), "new_nc": len(genomes(every, False) - genomes(base, False)),
        "new_real_nc": len(genomes(every, True) - genomes(base, True))}  # fmt: skip

    # the truth-free rule over every bin
    sil = []
    for b in bins:
        if len(b) < 20:
            sil.append((None, None))
            continue
        X, lab = split(b, 2)
        rng = np.random.default_rng(0)
        pick = rng.choice(len(b), size=min(1500, len(b)), replace=False)
        s = silhouette_score(X[pick], lab[pick]) if len(np.unique(lab[pick])) == 2 else -1.0
        big = int(np.argmax([L[b][lab == c].sum() for c in (0, 1)]))
        sil.append((float(s), b[lab == big]))
    report["rule"] = {}
    for t in THRESHOLDS:
        after = set()
        for b, (s, kept) in zip(bins, sil, strict=True):
            c = copy_nc(kept if s is not None and s >= t else b)
            if c:
                after.add(c)
        report["rule"][f"silhouette>={t}"] = {
            "bins_cut": sum(1 for s, _ in sil if s is not None and s >= t),
            "nc": len(genomes(after, False)), "real_nc": len(genomes(after, True)),
            "won": len(genomes(after, False) - genomes(base, False)),
            "lost": len(genomes(base, False) - genomes(after, False)),
            "real_won": len(genomes(after, True) - genomes(base, True)),
            "real_lost": len(genomes(base, True) - genomes(after, True))}  # fmt: skip
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:5])
