"""E072: does `binner.encoder` reproduce E071's `enc71.py` on the same inputs and seed?

Usage: python equiv72.py CONTIGS SPLIT_DEPTH_DIR SAMPLE ENC71_NPZ OUT_JSON
       [--epochs N] [--negatives N] [--threads T]

ENC71_NPZ is `enc71.py CONTIGS SPLIT_DEPTH_DIR ENC71_NPZ --variant rep --samples SAMPLE` with
the same --epochs, --cannot and --threads, run in the same environment. This script builds the
product's split depth table for the sample's contigs from the same per-sample files (values
kept as their text, so nothing is rounded), runs `binner.encoder.embed` and compares.
"""

from __future__ import annotations

import argparse
import gzip
import json
import tempfile
from pathlib import Path

import numpy as np

from binner.encoder import EncoderParams, embed, read_split_depth
from binner.io import read_fasta


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("contigs")
    p.add_argument("split_dir")
    p.add_argument("sample")
    p.add_argument("enc71")
    p.add_argument("out")
    p.add_argument("--epochs", type=int, default=1)
    p.add_argument("--negatives", type=int, default=100_000)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--floor", type=int, default=1000)
    a = p.parse_args()
    prefix = f"{a.sample}C"
    ids, seqs = [], []
    for name, seq in read_fasta(a.contigs):
        if name.startswith(prefix) and len(seq) >= a.floor:
            ids.append(name)
            seqs.append(seq)
    cols = sorted(f.name[: -len(".tsv.gz")] for f in Path(a.split_dir).glob("*.tsv.gz"))
    values: dict[str, list[str]] = {c: ["", ""] * len(cols) for c in ids}
    wanted = set(ids)
    for j, col in enumerate(cols):
        with gzip.open(Path(a.split_dir) / f"{col}.tsv.gz", "rt") as fh:
            for line in fh:
                if not line.startswith(prefix):
                    continue
                half, value = line.rstrip("\n").split("\t")[:2]
                contig, h = half[:-2], int(half[-1])
                if contig in wanted:
                    values[contig][2 * j + h - 1] = value
    with tempfile.TemporaryDirectory() as tmp:
        table = Path(tmp) / "split.tsv"
        with open(table, "w") as out:
            out.write("\t".join(["contig_id", *(f"{c}_h{h}" for c in cols for h in (1, 2))]))
            out.write("\n")
            for c in ids:
                out.write("\t".join([c, *values[c]]) + "\n")
        h1, h2, _ = read_split_depth(table, ids)
    params = EncoderParams(epochs=a.epochs, max_negatives=a.negatives)
    x, stats = embed(seqs, h1, h2, np.zeros(len(ids), dtype=int), (a.sample,), params,
                     threads=a.threads)  # fmt: skip
    with np.load(a.enc71) as npz:
        ref_ids = [str(c) for c in npz["ids"]]
        ref = npz["x"]
    same_ids = ref_ids == ids
    diff = np.abs(x - ref) if same_ids else None
    report = {
        "sample": a.sample, "contigs": len(ids), "epochs": a.epochs, "negatives": a.negatives,
        "threads": a.threads, "same_ids": same_ids,
        "identical": bool(same_ids and np.array_equal(x, ref)),
        "max_abs_diff": float(diff.max()) if same_ids else None,
        "training": stats["trainings"][a.sample],
    }  # fmt: skip
    Path(a.out).write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
