"""E071: SemiBin2's learned embedding of every contig it bins, as a features file for v0.

Usage (in the semibin2 pixi environment):
    python emb71.py SEMIBIN2_SAMPLES_DIR SEPARATOR OUT_NPZ

SEMIBIN2_SAMPLES_DIR is multi-sample SemiBin2's `samples/` folder: per sample, `data.csv` (its
136 4-mer and per-sample abundance features, contig ids without the sample prefix) and the
`model.pt` that `train_self` fitted. Each contig is embedded as `SemiBin/cluster.py`
(`run_embed_infomap`) embeds it before clustering: with combined features, the abundance
normalization of `norm_abundance` (each column divided by its sum, then each row by its sum)
and the model in evaluation mode. Writes `ids` (`<sample><SEPARATOR><contig>`) and `x`
(float32, 100 columns) for `binner run --features` (v0's `features: file`).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from SemiBin.semi_supervised_model import model_load
from SemiBin.utils import norm_abundance
from sklearn.preprocessing import normalize


def main() -> None:
    samples_dir, separator, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
    ids, blocks = [], []
    for sample in sorted(p for p in samples_dir.iterdir() if p.is_dir()):
        data = pd.read_csv(sample / "data.csv", index_col=0)
        data.index = data.index.astype(str)
        model = model_load(str(sample / "model.pt"), torch.device("cpu"))
        x = data.values
        normalized = bool(norm_abundance(x))
        if normalized:
            x = x / np.sum(x, axis=0)
            x = normalize(x, axis=1, norm="l1")
        with torch.no_grad():
            model.eval()
            emb = model.embedding(torch.from_numpy(x).float()).cpu().numpy()
        ids += [f"{sample.name}{separator}{c}" for c in data.index]
        blocks.append(emb.astype(np.float32))
        print(f"{sample.name}: {len(data)} contigs, {data.shape[1]} features, "
              f"abundance normalized {normalized}, embedding {emb.shape[1]}", flush=True)  # fmt: skip
    x = np.vstack(blocks)
    if not np.all(np.isfinite(x)):
        raise SystemExit("non-finite embedding values")
    np.savez(out, ids=np.array(ids), x=x)
    print(f"wrote {out}: {x.shape}", flush=True)


if __name__ == "__main__":
    main()
