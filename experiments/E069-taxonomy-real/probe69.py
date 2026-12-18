"""E069: does DNABERT-S place real contigs better than v0's features? (truth; E067's protocol)

For the contigs >= 1 kb of the embedded samples (dnabert69.py), each space is scored as E067's
`rep67.knn_score`: for every labelled contig, the share of its 10 nearest labelled neighbours
in its sample that are its genome, overall and by length. The spaces, fixed before any
embedding was seen:
- `raw`, `tnf`, `depth`: v0's features (`binner.pipeline.v0_features`) and their two blocks;
- `dnabert`: the DNABERT-S embedding alone, cosine (its training metric);
- `dnabert_block`: the embedding z-scored and divided by sqrt(768), the way v0 scales its TNF
  block, Euclidean;
- `dnabert+depth`: that block in place of TNF beside v0's depth block (depth weight 4);
- `raw+dnabert`: v0's features with the block added beside TNF.
Gate (E069 step 4): `raw+dnabert` or `dnabert+depth` at least 0.02 above `raw` overall, or
0.03 above it on contigs of 1-2.5 kb, which are embedded whole (a contig contributes at most
two 2-kb windows, so longer ones are only partly seen; written before any embedding).

Usage: python probe69.py CONTIGS DEPTH TRUTH EMBEDDINGS.npz OUT_JSON
"""

from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E067-next-upgrade"))
import rep67  # noqa: E402

from binner.pipeline import Config, v0_features  # noqa: E402


def main(contigs: str, depth_path: str, truth: str, emb_path: str, out: str) -> None:
    z = np.load(emb_path)
    names = [str(x) for x in z["ids"]]
    emb = z["emb"].astype(np.float64)
    samples = {c.split("C", 1)[0] for c in names}
    seqs = rep67.read(contigs, samples)
    missing = set(names) - set(seqs)
    if missing:
        raise SystemExit(f"{len(missing)} embedded contigs are not contigs >= 1 kb of the samples")
    where = {c: i for i, c in enumerate(names)}
    with gzip.open(depth_path, "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        depth = np.zeros((len(names), len(cols)))
        for line in fh:
            c, rest = line.split("\t", 1)
            i = where.get(c)
            if i is not None:
                depth[i] = np.array(rest.split(), dtype=float)
    gmap, genome = {}, np.full(len(names), -1)
    with open(truth) as fh:
        fh.readline()
        for line in fh:
            c, g, _ = line.rstrip("\n").split("\t")
            i = where.get(c)
            if i is not None and g:
                genome[i] = gmap.setdefault(g, len(gmap))
    sample = np.array([c.split("C", 1)[0] for c in names])
    length = np.array([len(seqs[c]) for c in names])
    config = Config()
    raw = v0_features([seqs[c] for c in names], depth, config)
    n_t = raw.shape[1] - depth.shape[1]
    block = (emb - emb.mean(0)) / (emb.std(0) + 1e-9) / np.sqrt(emb.shape[1])
    spaces = {
        "raw": (raw, "euclidean"),
        "tnf": (raw[:, :n_t], "euclidean"),
        "depth": (raw[:, n_t:], "euclidean"),
        "dnabert": (emb, "cosine"),
        "dnabert_block": (block, "euclidean"),
        "dnabert+depth": (np.hstack([block, raw[:, n_t:]]), "euclidean"),
        "raw+dnabert": (np.hstack([raw, block]), "euclidean"),
    }
    report = {"samples": sorted(samples), "contigs": len(names),
              "labelled": int((genome >= 0).sum()), "tnf_dims": int(n_t),
              "depth_columns": len(cols), "window": int(z["window"]),
              "max_windows": int(z["max_windows"]), "scores": {}}  # fmt: skip
    for name, (x, metric) in spaces.items():
        report["scores"][name] = rep67.knn_score(np.asarray(x, dtype=np.float32), genome, sample,
                                                 length, metric)  # fmt: skip
        print(name, json.dumps(report["scores"][name]), flush=True)
    s = report["scores"]
    best = max(s["raw+dnabert"]["all"], s["dnabert+depth"]["all"])
    band = "1000-2500"  # fully embedded (at most 2 windows of 2 kb): the second criterion
    best_band = max(s["raw+dnabert"].get(band, 0), s["dnabert+depth"].get(band, 0))
    report["gate"] = {"raw": s["raw"]["all"], "best_with_dnabert": best,
                      "raw_1-2.5kb": s["raw"].get(band), "best_1-2.5kb": best_band,
                      "passes": bool(best >= s["raw"]["all"] + 0.02
                                     or best_band >= s["raw"].get(band, 1) + 0.03)}  # fmt: skip
    print(json.dumps(report["gate"]))
    Path(out).write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
