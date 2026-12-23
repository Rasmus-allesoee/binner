"""E074, stage 0: per-contig gene content in CheckM2's terms, computed once per dataset.

Usage:
  python annot74.py genes CONTIGS_FNA_GZ MIN_LEN THREADS OUT_FAA OUT_META_NPZ
  python annot74.py kos META_NPZ DIAMOND_TSV FEATURE_ORDERING_JSON OUT_NPZ

`genes` calls genes on every contig of at least MIN_LEN bp with pyrodigal in metagenomic mode
(masking runs of N, as CheckM2's `prodigal -m`) and writes their proteins, with a trailing `*`
where the gene has a stop codon as prodigal's `-a` output does, named `<contig index>_<gene>`.
It also writes per-contig protein metadata, the quantities CheckM2 sums over a bin's proteins
(`metadata.py`): the counts of the 20 amino acids, the total protein length (stops included)
and the number of genes.

`kos` reads DIAMOND's tabular output for those proteins against CheckM2's database (run with
CheckM2's settings by the job script; the subject is `UniRef100_...~KO`) and counts, per contig,
the hits to each of the 19,999 KOs CheckM2 uses (`feature_ordering.json`, `KO_Genes`), as
CheckM2's `process_diamond_output` counts them per bin.

Output (`kos`): an npz with the contig ids and lengths, `aa` (contigs x 20, int32), `aa_len` and
`cds` (int64), and the KO counts as a CSR matrix (`ko_indptr`, `ko_indices`, `ko_data`; columns
in `KO_Genes` order). A bin's CheckM2 feature vector is the sum of its contigs' rows.
"""

from __future__ import annotations

import gzip
import json
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyrodigal
import scipy.sparse as sp

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def read_fasta(path: str, min_len: int) -> tuple[list[str], list[str]]:
    ids, seqs, name, chunks = [], [], None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and sum(map(len, chunks)) >= min_len:
                    ids.append(name)
                    seqs.append("".join(chunks))
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None and sum(map(len, chunks)) >= min_len:
        ids.append(name)
        seqs.append("".join(chunks))
    return ids, seqs


def genes(contigs: str, min_len: int, threads: int, out_faa: str, out_meta: str) -> None:
    ids, seqs = read_fasta(contigs, min_len)
    finder = pyrodigal.GeneFinder(meta=True, mask=True)

    def one(seq: str) -> list[str]:
        return [g.translate(include_stop=True) for g in finder.find_genes(seq)]

    with ThreadPoolExecutor(max_workers=threads) as pool:
        proteins = list(pool.map(one, seqs, chunksize=64))
    n = len(ids)
    aa = np.zeros((n, 20), dtype=np.int32)
    aa_len = np.zeros(n, dtype=np.int64)
    cds = np.zeros(n, dtype=np.int64)
    table = {c: k for k, c in enumerate(AMINO_ACIDS)}
    with open(out_faa, "w") as fo:
        for i, prots in enumerate(proteins):
            cds[i] = len(prots)
            for j, p in enumerate(prots):
                aa_len[i] += len(p)
                for c in p:
                    k = table.get(c)
                    if k is not None:
                        aa[i, k] += 1
                fo.write(f">{i}_{j}\n{p}\n")
    lengths = np.array([len(s) for s in seqs], dtype=np.int64)
    np.savez_compressed(
        out_meta, ids=np.array(ids), lengths=lengths, aa=aa, aa_len=aa_len, cds=cds
    )
    print(json.dumps({"contigs": n, "bp": int(lengths.sum()), "genes": int(cds.sum())}))


def kos(meta: str, diamond_tsv: str, feature_ordering: str, out: str) -> None:
    m = np.load(meta)
    n = len(m["ids"])
    ko_list = json.load(open(feature_ordering))["KO_Genes"]
    col = {k: j for j, k in enumerate(ko_list)}
    rows, cols, hits, kept = [], [], 0, 0
    with open(diamond_tsv) as fh:
        for line in fh:
            q, s = line.split("\t", 2)[:2]
            hits += 1
            ko = s.split("~", 1)[1] if "~" in s else None
            j = col.get(ko)
            if j is None:
                continue
            rows.append(int(q.split("_", 1)[0]))
            cols.append(j)
            kept += 1
    mat = sp.coo_matrix(
        (np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(n, len(ko_list))
    ).tocsr()
    mat.sum_duplicates()
    np.savez_compressed(
        out,
        ids=m["ids"],
        lengths=m["lengths"],
        aa=m["aa"],
        aa_len=m["aa_len"],
        cds=m["cds"],
        ko_indptr=mat.indptr,
        ko_indices=mat.indices,
        ko_data=mat.data,
        n_kos=np.array(len(ko_list)),
    )
    print(json.dumps({"hits": hits, "kept_kos": kept, "contigs_with_ko": int((mat.getnnz(1) > 0).sum())}))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "genes":
        genes(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6])
    elif cmd == "kos":
        kos(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
    else:
        raise SystemExit(__doc__)
