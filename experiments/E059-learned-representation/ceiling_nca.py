"""E059 step 3b: a stronger supervised ceiling, started at raw features and stopped early.

Truth is used here only (as training labels and to score), on dev sites. Nothing in this
folder feeds `src/binner`.

Why a second ceiling: `ceiling.py`'s models learn one class centre per training genome
from scratch (about 125 per fold on Gastrointestinal) and end below raw features on held-out
species, more so with more capacity. That cannot tell "nothing to learn" from
"overfitting". Here every model starts as v0's raw feature space, optimises the kNN
diagnostic itself, and is stopped on held-out validation species, so it ends at raw
features unless learning helps on species it never saw.

Same species folds and scoring as `ceiling.py`. Within the training fold, a fifth of the
species (by a second hash) is the validation set; its contigs' kNN share is measured with
neighbours from the whole training fold, as test contigs compete with their whole fold. Models (PyTorch, CPU):
- `nca-scale`: e(x) = raw(x) * exp(g(log length)); g is a small MLP (1 -> 32 -> 156,
  tanh) whose last layer starts at zero: per-feature weights that depend on contig length;
- `nca-resid`: nca-scale plus h(base inputs), an MLP (-> 256 -> 256 -> 156, ReLU) whose
  last layer starts at zero;
- `nca-resid-rich`: the same with 3- and 5-mer frequencies in h's inputs.
raw(x) is v0's feature vector (z-scored log TNF / sqrt(136), 4 x z-scored log1p depth /
sqrt(20)). Loss: neighbourhood components analysis (NCA), a soft kNN: within a batch of
2,048 training contigs of one sample, each contig's probability of picking a neighbour of
its own genome, p_ij ~ exp(-|e_i - e_j|^2 / T), T learned (starting at the batch's median
10th-neighbour distance). Adam (lr 1e-3), up to 20 epochs. After each epoch (and before the
first, which is raw features) the kNN share is measured on a fixed quarter of the
validation species' contigs and of the test fold's contigs (neighbours from all of them). Reported: the test shares at the epoch the validation species pick (the
honest ceiling) and at the test-best epoch (optimistic: chosen on the test fold).

Transductive mode (`--transductive BP`), the most optimistic ceiling for short contigs: no
species split; train on every genome's contigs of at least BP (the validation species
are a fifth of them), and score only the shorter contigs, with neighbours from all
contigs. A self-supervised encoder sees every genome too, so this bounds what any
representation of these inputs could do for short contigs.

Usage: pixi run -e ml python experiments/E059-learned-representation/ceiling_nca.py SITE
           [--models ...] [--epochs N] [--transductive BP]
Output: ceiling-nca-<site>.json (or ceiling-nca-transductive<BP>-<site>.json) next to
this script.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time

import numpy as np
import torch
from torch import nn

from ceiling import fold_of, inputs
from common import HERE, knn, load_site, reach_cap, same_share, tables, v0_blocks

MODELS = ("nca-scale", "nca-resid", "nca-resid-rich")
BATCH = 2048


class Model(nn.Module):
    def __init__(self, d_raw: int, d_in: int, resid: bool):
        super().__init__()
        self.g = nn.Sequential(nn.Linear(1, 32), nn.Tanh(), nn.Linear(32, d_raw))
        nn.init.zeros_(self.g[2].weight)
        nn.init.zeros_(self.g[2].bias)
        self.h = None
        if resid:
            self.h = nn.Sequential(nn.Linear(d_in, 256), nn.ReLU(), nn.Linear(256, 256),
                                   nn.ReLU(), nn.Linear(256, d_raw))  # fmt: skip
            nn.init.zeros_(self.h[4].weight)
            nn.init.zeros_(self.h[4].bias)
        self.log_t = nn.Parameter(torch.zeros(()))

    def forward(self, raw, loglen, x):
        e = raw * torch.exp(self.g(loglen))
        if self.h is not None:
            e = e + self.h(x)
        return e


def nca_loss(e: torch.Tensor, y: torch.Tensor, log_t: torch.Tensor) -> torch.Tensor:
    sq = (e * e).sum(dim=1)
    d = (sq[:, None] + sq[None, :] - 2.0 * (e @ e.T)).clamp_min(0.0)  # no sqrt: no NaN at 0
    eye = torch.eye(len(e), dtype=torch.bool)
    logp = (-d / torch.exp(log_t)).masked_fill(eye, float("-inf")).log_softmax(dim=1)
    same = (y[:, None] == y[None, :]) & ~eye
    has = same.any(dim=1)
    if not has.any():
        return e.sum() * 0
    return -torch.logsumexp(logp.masked_fill(~same, float("-inf")), dim=1)[has].mean()


def inner_val(site, rows: np.ndarray) -> np.ndarray:
    """A fifth of the training rows' species (second hash): the validation species."""
    out = np.zeros(len(rows), dtype=bool)
    cache: dict[str, bool] = {}
    for n, i in enumerate(rows):
        key = f"s{site.species[i]}" if site.species[i] >= 0 else f"g{site.genome[i]}"
        if key not in cache:
            cache[key] = int(hashlib.sha256(("val" + key).encode()).hexdigest(), 16) % 5 == 0
        out[n] = cache[key]
    return out


@torch.no_grad()
def embed(model, raw, loglen, x) -> np.ndarray:
    model.eval()
    parts = [model(torch.from_numpy(raw[s:s + 8192]), torch.from_numpy(loglen[s:s + 8192]),
                   torch.from_numpy(x[s:s + 8192])).numpy() for s in range(0, len(raw), 8192)]  # fmt: skip
    return np.vstack(parts)


def sampled_share(model, rows, query, site, raw, loglen, x) -> float:
    """Mean kNN share of the `query` rows, neighbours from all `rows` of their sample."""
    e = embed(model, raw[rows], loglen[rows], x[rows])
    share = same_share(knn(e, site.samples[rows], query=query), site.copy[rows])
    return float(np.nanmean(share[query]))


def train(site, train_rows, test_rows, raw, loglen, x, resid: bool, epochs: int, seed: int = 0,
          test_query: np.ndarray | None = None):
    """Fit on a training fold; return test shares at the validation-chosen and test-best epochs.

    Epoch 0 is the untrained model, which equals raw features. The test-best epoch is an
    optimistic ceiling (chosen on the test fold), reported beside the honest one.
    """
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    val = inner_val(site, train_rows)
    fit_rows = train_rows[~val]
    model = Model(raw.shape[1], x.shape[1], resid)
    # Temperature: the median 10th-neighbour squared distance in one batch of raw features.
    probe = torch.from_numpy(raw[rng.choice(fit_rows, min(BATCH, len(fit_rows)), replace=False)])
    d = torch.cdist(probe, probe).pow(2) + torch.diag(torch.full((len(probe),), float("inf")))
    with torch.no_grad():
        model.log_t.fill_(float(torch.log(d.kthvalue(10, dim=1).values.median())))
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)

    # Per epoch, a fixed quarter of the validation and test contigs are scored (neighbours
    # from all contigs); the two chosen epochs are then scored on every test contig.
    if test_query is None:
        test_query = np.ones(len(test_rows), dtype=bool)
    val_q = val & (rng.random(len(train_rows)) < 0.25)
    test_q = test_query & (rng.random(len(test_rows)) < 0.25)

    def scores():
        return (sampled_share(model, train_rows, val_q, site, raw, loglen, x),
                sampled_share(model, test_rows, test_q, site, raw, loglen, x))

    def state():
        return {k: v.clone() for k, v in model.state_dict().items()}

    v, m = scores()
    best_val, best_test = (v, 0, state()), (m, 0, state())
    history = {"val": [round(v, 4)], "test": [round(m, 4)], "loss": []}
    for epoch in range(1, epochs + 1):
        model.train()
        batches = []
        for smp in np.unique(site.samples[fit_rows]):
            r = rng.permutation(fit_rows[site.samples[fit_rows] == smp])
            batches += [r[i:i + BATCH] for i in range(0, len(r), BATCH) if len(r[i:i + BATCH]) > 1]
        total = 0.0
        for b in (batches[i] for i in rng.permutation(len(batches))):
            e = model(torch.from_numpy(raw[b]), torch.from_numpy(loglen[b]), torch.from_numpy(x[b]))
            loss = nca_loss(e, torch.from_numpy(site.copy[b]), model.log_t)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
            total += float(loss.detach()) * len(b)
        history["loss"].append(round(total / len(fit_rows), 4))
        v, m = scores()
        history["val"].append(round(v, 4))
        history["test"].append(round(m, 4))
        if v > best_val[0]:
            best_val = (v, epoch, state())
        if m > best_test[0]:
            best_test = (m, epoch, state())
    full = []
    for _, _, st in (best_val, best_test):
        model.load_state_dict(st)
        e = embed(model, raw[test_rows], loglen[test_rows], x[test_rows])
        nbr = knn(e, site.samples[test_rows], query=test_query)
        full.append(same_share(nbr, site.copy[test_rows]))
    info = history | {"val_epoch": best_val[1], "test_best_epoch": best_test[1],
                      "fit_contigs": len(fit_rows), "val_contigs": int(val.sum())}  # fmt: skip
    return full[0], full[1], info


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("--models", nargs="+", default=list(MODELS))
    parser.add_argument("--epochs", type=int, default=20)
    parser.add_argument("--transductive", type=int, default=0, metavar="BP",
                        help="train on every genome's contigs >= BP, score the shorter ones")
    args = parser.parse_args()
    torch.set_num_threads(4)
    site = load_site(args.site)
    cap = reach_cap(site.copy)
    fold = fold_of(site.species, site.genome, site.copy)
    raw = np.hstack(v0_blocks(site.counts, site.depth)).astype(np.float32)
    loglen = np.log(site.lengths.astype(np.float32))[:, None]
    loglen = (loglen - loglen.mean()) / loglen.std()
    out: dict = {"site": args.site, "run": site.run_id, "epochs": args.epochs,
                 "transductive": args.transductive}
    # Raw features on the same scoring (all contigs of known genome, or the short ones).
    known = np.flatnonzero(fold >= 0)
    if args.transductive:
        query = site.lengths[known] < args.transductive
        raw_share = np.full(len(fold), np.nan)
        raw_share[known] = same_share(knn(raw[known], site.samples[known], query=query),
                                      site.copy[known])  # fmt: skip
        out["raw"] = tables(raw_share, site, cap)
        print("raw", out["raw"]["all"], flush=True)
    built = {}
    for name in args.models:
        feats = "rich" if name.endswith("rich") else "base"
        if feats not in built:
            built[feats] = inputs(site, feats == "rich")
        x = built[feats]
        shares = {"val": np.full(len(fold), np.nan), "test-best": np.full(len(fold), np.nan)}
        info = {}
        if args.transductive:
            t0 = time.perf_counter()
            known = np.flatnonzero(fold >= 0)
            train_rows = known[site.lengths[known] >= args.transductive]
            query = site.lengths[known] < args.transductive
            sv, st, info["transductive"] = train(site, train_rows, known, raw, loglen, x,
                                                 name != "nca-scale", args.epochs,
                                                 test_query=query)  # fmt: skip
            shares["val"][known], shares["test-best"][known] = sv, st
            info["transductive"]["seconds"] = round(time.perf_counter() - t0)
        for f in () if args.transductive else (0, 1):
            t0 = time.perf_counter()
            train_rows, test_rows = np.flatnonzero(fold == f), np.flatnonzero(fold == 1 - f)
            sv, st, info[f"train_fold_{f}"] = train(site, train_rows, test_rows, raw, loglen, x,
                                                    name != "nca-scale", args.epochs)  # fmt: skip
            shares["val"][test_rows], shares["test-best"][test_rows] = sv, st
            info[f"train_fold_{f}"]["seconds"] = round(time.perf_counter() - t0)
        out[name] = tables(shares["val"], site, cap) | {
            "test_best": tables(shares["test-best"], site, cap), "training": info}
        print(name, out[name]["all"], out[name]["test_best"]["all"],
              {k: (v["val_epoch"], v["test_best_epoch"], v["test"]) for k, v in info.items()},
              flush=True)  # fmt: skip
        tag = f"-transductive{args.transductive}" if args.transductive else ""
        (HERE / f"ceiling-nca{tag}-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
