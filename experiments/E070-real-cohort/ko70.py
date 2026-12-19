"""E070, research for the next upgrade: do gene-content conflicts mark the foreign contigs of
mixed bins? (truth)

Usage:
  python ko70.py proteins REAL_DATASET GSA_DATASET BINS OUT_FAA
  python ko70.py analyze REAL_DATASET GSA_DATASET BINS DIAMOND_TSV OUT_JSON

On a real-assembly site with truth (Oral's), the default's final bins. `proteins` predicts genes
(pyrodigal, metagenomic mode) on the contigs of two sets of bins: the *mixed* ones (the best bin
of a genome copy the bins do not make NC, holding > 90% of it, so cleaning alone could rescue
it; split70.py's 83) and the *NC* ones (by truth). Their proteins are annotated outside this
script with DIAMOND against CheckM2's database, as CheckM2 and Binette do (`--id 30
--query-cover 80 --subject-cover 80 --evalue 1e-5 --max-target-seqs 1`; the subject is
`reference~KO`).

`analyze` calls a KO *single-copy* if it occurs in at least 30% of the NC bins and exactly once
in at least 90% of those (a truth-defined set, an oracle; a product would take a fixed list).
In each mixed bin, a *conflict* is two contigs carrying the same single-copy KO. Measured, by
truth: the share of the bin's foreign bp on contigs in a conflict; the share of conflicts that
join two genomes (own and foreign) rather than one genome's own contigs; and how many mixed
bins have at least one own-foreign conflict. Conflicts only say two contigs differ, not which
is foreign; a mechanism would seed an in-bin classifier with them (E067: AUC 0.976 with labels).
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

from binner.io import read_bins, read_fasta  # noqa: E402


def setup(real_name, gsa_name, bins_path):
    gsa = G.Copies(gsa_name)
    real = G.Copies(real_name, genomes=dict(gsa.names))
    min_bp = real.ds.protocol["min_bin_bp"]
    copy_bp, _ = real.sizes()
    where = {c: i for i, c in enumerate(real.ids)}
    L, key = real.length, real.key
    by = defaultdict(list)
    for c, b in read_bins(bins_path).items():
        by[(b, c.split("C", 1)[0])].append(where[c])
    bins = [np.array(sorted(v)) for v in by.values()]

    def majority(rows):
        k = key[rows]
        ok = k >= 0
        if not ok.any():
            return None, 0.0
        u, inv = np.unique(k[ok], return_inverse=True)
        bp = np.bincount(inv, L[rows][ok].astype(float))
        j = int(np.argmax(bp))
        return int(u[j]), float(bp[j])

    def size(sg):
        return copy_bp[(real.samples[sg[0]], sg[1])]

    nc_bins, nc_copies = [], set()
    for i, b in enumerate(bins):
        m, bp = majority(b)
        if m is None or L[b].sum() < min_bp:
            continue
        sg = divmod(m, 10**6)
        if bp > 0.9 * size(sg) and bp > 0.95 * L[b].sum():
            nc_bins.append(i)
            nc_copies.add(sg)
    best = {}
    for i, b in enumerate(bins):
        k = key[b]
        for kk in np.unique(k[k >= 0]):
            sg = divmod(int(kk), 10**6)
            bp = float(L[b][k == kk].sum())
            if sg not in nc_copies and bp > best.get(sg, (0.0, -1))[0]:
                best[sg] = (bp, i)
    mixed = {i: sg for sg, (bp, i) in best.items() if bp > 0.9 * size(sg) and size(sg) >= min_bp}
    return real, bins, nc_bins, mixed, key, L


def proteins(real_name, gsa_name, bins_path, out_faa) -> None:
    import pyrodigal

    real, bins, nc_bins, mixed, _, _ = setup(real_name, gsa_name, bins_path)
    rows = set()
    for i in list(nc_bins) + list(mixed):
        rows.update(bins[i].tolist())
    want = {real.ids[r] for r in rows}
    finder = pyrodigal.GeneFinder(meta=True)
    n = 0
    with open(out_faa, "w") as out:
        for name, seq in read_fasta(real.ds.path("contigs")):
            if name not in want:
                continue
            for k, gene in enumerate(finder.find_genes(seq.encode())):
                out.write(f">{name}_{k}\n{gene.translate()}\n")
                n += 1
    print(json.dumps({"nc_bins": len(nc_bins), "mixed_bins": len(mixed), "contigs": len(want),
                      "proteins": n}))  # fmt: skip


def analyze(real_name, gsa_name, bins_path, diamond_tsv, out) -> None:
    real, bins, nc_bins, mixed, key, L = setup(real_name, gsa_name, bins_path)
    where = {c: i for i, c in enumerate(real.ids)}
    kos: dict[int, Counter] = defaultdict(Counter)  # contig row -> KO counts
    opener = gzip.open if diamond_tsv.endswith(".gz") else open
    with opener(diamond_tsv, "rt") as fh:
        for line in fh:
            f = line.split("\t", 2)
            contig = f[0].rsplit("_", 1)[0]
            ko = f[1].rsplit("~", 1)[-1]
            kos[where[contig]][ko] += 1

    def bin_kos(b):
        c = Counter()
        for r in b.tolist():
            c.update(kos.get(r, {}))
        return c

    present, single = Counter(), Counter()
    for i in nc_bins:
        for ko, n in bin_kos(bins[i]).items():
            present[ko] += 1
            single[ko] += n == 1
    sc = {ko for ko, n in present.items() if n >= 0.3 * len(nc_bins) and single[ko] >= 0.9 * n}
    per_bin = []
    for i, (s, g) in mixed.items():
        b = bins[i]
        own = key[b] == s * 10**6 + g
        carriers = defaultdict(list)  # single-copy KO -> contig rows carrying it
        for r in b.tolist():
            for ko in kos.get(r, {}):
                if ko in sc:
                    carriers[ko].append(r)
        own_set = set(b[own].tolist())
        flagged, pairs_cross, pairs_own = set(), 0, 0
        for rs in carriers.values():
            if len(rs) < 2:
                continue
            flagged.update(rs)
            o = sum(r in own_set for r in rs)
            pairs_cross += o * (len(rs) - o)
            pairs_own += o * (o - 1) // 2
        foreign = b[~own]
        fbp = float(L[foreign].sum())
        per_bin.append({
            "copy": [int(s), int(g)], "contigs": len(b), "foreign_bp": int(fbp),
            "foreign_bp_flagged": int(L[[r for r in foreign.tolist() if r in flagged]].sum()),
            "own_bp_flagged": int(L[[r for r in b[own].tolist() if r in flagged]].sum()),
            "conflicts_own_foreign": pairs_cross, "conflicts_own_own": pairs_own,
            "single_copy_kos_in_bin": sum(1 for rs in carriers.values() if rs),
        })  # fmt: skip
    tot_f = sum(x["foreign_bp"] for x in per_bin)
    report = {
        "dataset": real_name, "nc_bins": len(nc_bins), "mixed_bins": len(per_bin),
        "kos_annotated": len({k for c in kos.values() for k in c}), "single_copy_kos": len(sc),
        "foreign_bp": int(tot_f),
        "foreign_bp_flagged_share": round(sum(x["foreign_bp_flagged"] for x in per_bin) / tot_f, 4)
        if tot_f else None,
        "own_bp_flagged": int(sum(x["own_bp_flagged"] for x in per_bin)),
        "conflicts_own_foreign": sum(x["conflicts_own_foreign"] for x in per_bin),
        "conflicts_own_own": sum(x["conflicts_own_own"] for x in per_bin),
        "bins_with_own_foreign_conflict": sum(1 for x in per_bin if x["conflicts_own_foreign"]),
        "bins": per_bin,
    }  # fmt: skip
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps({k: v for k, v in report.items() if k != "bins"}, indent=1))


if __name__ == "__main__":
    {"proteins": proteins, "analyze": analyze}[sys.argv[1]](*sys.argv[2:])
