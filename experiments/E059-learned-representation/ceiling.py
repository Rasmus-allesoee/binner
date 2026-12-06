"""E059 step 3: a supervised ceiling. Can any learned metric beat raw features where we lose?

Truth is used here only (as training labels and to score), on dev sites. Nothing in this
folder feeds `src/binner`.

For one multi-split dev site (`common.load_site`, E058's beside run):
- *Split:* every species (CAMI's taxonomy, E054's table; a genome without one counts as
  its own species) goes to fold 0 or 1 by a hash of its taxid. Twins are same-species
  strains, so a twin pair is always in one fold. Contigs of unknown origin are left out.
- *Train* on one fold's contigs with their genome as the class; *score* on the other
  fold, then swap, so every species is scored once, by a model that never saw it.
- *Models* (PyTorch, CPU), each to a 64-dimensional unit sphere, trained with a
  normalised-softmax loss with an additive cosine margin (CosFace; scale 30, margin 0.1),
  one learned class centre per training genome:
  - `linear-base`: one linear map (a learned Mahalanobis metric);
  - `mlp-base`: two hidden layers (512, 256, ReLU);
  - `mlp-rich`: the same MLP with 3- and 5-mer frequencies added.
  Base inputs: z-scored log 4-mer frequencies (136), z-scored log1p working depth (20),
  z-scored log length. Rich adds z-scored log 3-mer (32) and 5-mer (512) frequencies.
  Adam (lr 1e-3, weight decay 1e-4), batch 1,024, 30 epochs, uniform over contigs,
  seed 0.
- *Score:* E044's kNN diagnostic among the test fold's contigs only (10 nearest within
  the sample), in the learned space and in v0's raw space on the same contigs; means by
  length band and by the copy's class under the beside run, as `diagnose.py` reports.

Usage: pixi run -e ml python experiments/E059-learned-representation/ceiling.py SITE
           [--models ...] [--epochs N]
Output: ceiling-<site>.json next to this script; per-contig shares in
scratch/E059/<site>/ceiling.npz.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

from binner.cluster import standardize
from common import (HERE, KMER_SLICES, SCRATCH, knn, load_site, logfreq, reach_cap, same_share,
                    tables, v0_blocks)  # fmt: skip

MODELS = ("linear-base", "mlp-base", "mlp-rich")
DIM, SCALE, MARGIN = 64, 30.0, 0.1


def fold_of(species: np.ndarray, genome: np.ndarray, copy: np.ndarray) -> np.ndarray:
    """0 or 1 per contig by a hash of its species (or genome); -1 for unknown origin."""
    cache: dict[str, int] = {}
    out = np.full(len(species), -1, dtype=np.int64)
    for i in np.flatnonzero(copy >= 0):
        key = f"s{species[i]}" if species[i] >= 0 else f"g{genome[i]}"
        if key not in cache:
            cache[key] = int(hashlib.sha256(key.encode()).hexdigest(), 16) % 2
        out[i] = cache[key]
    return out


def inputs(site, rich: bool) -> np.ndarray:
    blocks = [
        standardize(logfreq(site.counts[:, KMER_SLICES[4]])),
        standardize(np.log1p(site.depth)),
        standardize(np.log(site.lengths.astype(np.float64))[:, None]),
    ]
    if rich:
        blocks += [standardize(logfreq(site.counts[:, KMER_SLICES[3]])),
                   standardize(logfreq(site.counts[:, KMER_SLICES[5]]))]  # fmt: skip
    return np.hstack(blocks).astype(np.float32)


class Encoder(nn.Module):
    def __init__(self, d_in: int, kind: str):
        super().__init__()
        if kind == "linear":
            self.net = nn.Linear(d_in, DIM)
        else:
            self.net = nn.Sequential(nn.Linear(d_in, 512), nn.ReLU(), nn.Linear(512, 256),
                                     nn.ReLU(), nn.Linear(256, DIM))  # fmt: skip

    def forward(self, x):
        return F.normalize(self.net(x), dim=1)


def train(x: np.ndarray, y: np.ndarray, kind: str, epochs: int, seed: int = 0):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    model = Encoder(x.shape[1], kind)
    centres = nn.Parameter(torch.randn(int(y.max()) + 1, DIM) * 0.01)
    opt = torch.optim.Adam(list(model.parameters()) + [centres], lr=1e-3, weight_decay=1e-4)
    xt, yt = torch.from_numpy(x), torch.from_numpy(y)
    history = []
    for _ in range(epochs):
        model.train()
        total, seen = 0.0, 0
        perm = torch.from_numpy(rng.permutation(len(x)))
        for start in range(0, len(x), 1024):
            idx = perm[start:start + 1024]
            z = model(xt[idx])
            cos = z @ F.normalize(centres, dim=1).T
            target = yt[idx]
            cos = cos - MARGIN * F.one_hot(target, cos.shape[1])
            loss = F.cross_entropy(SCALE * cos, target)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
            total += float(loss.detach()) * len(idx)
            seen += len(idx)
        history.append(round(total / seen, 4))
    model.eval()
    return model, history


@torch.no_grad()
def embed(model, x: np.ndarray) -> np.ndarray:
    return np.vstack([model(torch.from_numpy(x[s:s + 8192])).numpy()
                      for s in range(0, len(x), 8192)])  # fmt: skip


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("--models", nargs="+", default=list(MODELS))
    parser.add_argument("--epochs", type=int, default=30)
    args = parser.parse_args()
    torch.set_num_threads(4)
    site = load_site(args.site)
    cap = reach_cap(site.copy)
    fold = fold_of(site.species, site.genome, site.copy)
    raw = np.hstack(v0_blocks(site.counts, site.depth)).astype(np.float32)
    out: dict = {"site": args.site, "run": site.run_id, "epochs": args.epochs,
                 "fold_contigs": [int((fold == f).sum()) for f in (0, 1)],
                 "fold_genomes": [len(set(site.genome[fold == f])) for f in (0, 1)]}  # fmt: skip
    def strain_share(nbr: np.ndarray, rows: np.ndarray) -> np.ndarray:
        """Share of each row's neighbours from another genome of its own species."""
        c, sp = site.copy[rows], site.species[rows]
        return ((c[nbr] != c[:, None]) & (c[nbr] >= 0) & (sp[nbr] == sp[:, None])
                & (sp[:, None] >= 0)).mean(axis=1)  # fmt: skip

    shares = {"raw": np.full(len(fold), np.nan)}
    strain = np.full(len(fold), np.nan)
    for f in (0, 1):
        rows = np.flatnonzero(fold == 1 - f)
        nbr = knn(raw[rows], site.samples[rows])
        shares["raw"][rows] = same_share(nbr, site.copy[rows])
        strain[rows] = strain_share(nbr, rows)
    out["raw"] = tables(shares["raw"], site, cap) | {"strain": tables(strain, site, cap)}
    print("raw", out["raw"]["all"], {b: v.get("norm") for b, v in out["raw"]["by_band"].items()},
          flush=True)  # fmt: skip
    built = {}
    for name in args.models:
        kind, feats = name.split("-")
        if feats not in built:
            built[feats] = inputs(site, feats == "rich")
        x = built[feats]
        share = np.full(len(fold), np.nan)
        strain = np.full(len(fold), np.nan)
        info = {}
        for f in (0, 1):
            t0 = time.perf_counter()
            train_rows = np.flatnonzero(fold == f)
            _, y = np.unique(site.genome[train_rows], return_inverse=True)
            model, history = train(x[train_rows], y.astype(np.int64), kind, args.epochs)
            test_rows = np.flatnonzero(fold == 1 - f)
            nbr = knn(embed(model, x[test_rows]), site.samples[test_rows])
            share[test_rows] = same_share(nbr, site.copy[test_rows])
            strain[test_rows] = strain_share(nbr, test_rows)
            info[f"train_fold_{f}"] = {"classes": int(y.max()) + 1, "loss": history,
                                       "seconds": round(time.perf_counter() - t0)}  # fmt: skip
        shares[name] = share
        out[name] = tables(share, site, cap) | {"strain": tables(strain, site, cap),
                                                "training": info}  # fmt: skip
        print(name, out[name]["all"], {b: v.get("norm") for b, v in out[name]["by_band"].items()},
              flush=True)  # fmt: skip
    np.savez_compressed(SCRATCH / args.site / "ceiling.npz", fold=fold,
                        **{k.replace("-", "_"): v for k, v in shares.items()})  # fmt: skip
    (HERE / f"ceiling-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
