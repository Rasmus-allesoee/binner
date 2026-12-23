"""E074: does a set network see more than lib74's summary features? (Oral real, truth)

Usage: python diag74c.py
The S-set arm in its strongest form, a supervised upper bound: a small transformer over each
piece's contigs (no positional encoding; each contig attends to every other contig of its bin)
predicts which are flagged (a known genome other than the piece's main one, or unknown). Each
contig's input: its raw encoder embedding (both members), its log depth profile minus the
piece's median, GC and log length, lib74's 15 features, and its single-copy KOs (presence,
projected), so the network can learn pairwise KO conflicts and embedding geometry that the
summary features flatten. Five folds grouped by piece (diag74b's folds); out-of-fold AUC and
the truth NC when pieces drop contigs scored at or above t. Writes diag74c-oral.json.
"""

from __future__ import annotations

import json

import numpy as np
import torch
from sklearn.metrics import roc_auc_score
from torch import nn

import lib74 as L
from cm2 import CheckM2
from reach74 import MIN_BIN_BP, MODELS, score_pieces, truth_eval

torch.manual_seed(0)
torch.set_num_threads(4)
run = L.load("oral")
model = CheckM2(MODELS, threads=4)
pieces = {k: v for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
base = score_pieces(model, run, pieces)
nn_idx = np.load(L.SCRATCH / "oral" / "knn20.npy")
clean = [v for k, v in pieces.items() if base[k][0] > 90 and base[k][1] < 2]
sc = L.single_copy_kos(run, clean)
keys = [k for k in pieces if base[k][0] > 50]

sets = []
for gi, k in enumerate(keys):
    idx = pieces[k]
    g = run.genome[idx]
    known = g >= 0
    if not known.any():
        continue
    main = np.argmax(np.bincount(g[known], weights=run.lengths[idx][known]))
    w = run.lengths[idx] / run.lengths[idx].sum()
    D = run.logdepth[idx]
    med = np.array([L._wmedian(D[:, j], w) for j in range(D.shape[1])])
    f = L.features(run, idx, nn_idx, sc)
    ko = run.ann.ko[idx][:, sc].toarray() > 0
    x = np.hstack([run.emb[idx], D - med, (run.gc[idx] - np.median(run.gc[idx]))[:, None] * 10,
                   np.log10(run.lengths[idx])[:, None] - 3.5, f]).astype(np.float32)  # fmt: skip
    sets.append({"gi": gi, "x": x, "ko": ko.astype(np.float32), "y": (g != main).astype(np.float32),
                 "foreign": known & (g != main), "known": known})  # fmt: skip
mu = np.vstack([s["x"] for s in sets]).mean(axis=0)
sd = np.vstack([s["x"] for s in sets]).std(axis=0) + 1e-6
for s in sets:
    s["x"] = (s["x"] - mu) / sd


class SetNet(nn.Module):
    def __init__(self, d_in: int, d_ko: int, d: int = 64) -> None:
        super().__init__()
        self.inp = nn.Sequential(nn.Linear(d_in, d), nn.ReLU(), nn.Linear(d, d))
        self.ko = nn.Linear(d_ko, d, bias=False)
        layer = nn.TransformerEncoderLayer(d, 4, 128, dropout=0.1, batch_first=True)
        self.enc = nn.TransformerEncoder(layer, 2)
        self.out = nn.Linear(d, 1)

    def forward(self, x, ko):
        h = self.inp(x) + self.ko(ko)
        return self.out(self.enc(h[None]))[0, :, 0]


rng = np.random.default_rng(0)
fold_of_piece = rng.integers(0, 5, len(keys))  # diag74b's folds (same seed, same keys)
oof = {s["gi"]: None for s in sets}
for f in range(5):
    tr = [s for s in sets if fold_of_piece[s["gi"]] != f]
    te = [s for s in sets if fold_of_piece[s["gi"]] == f]
    net = SetNet(sets[0]["x"].shape[1], sets[0]["ko"].shape[1])
    opt = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=1e-4)
    pos = sum(s["y"].sum() for s in tr) / sum(len(s["y"]) for s in tr)
    lossf = nn.BCEWithLogitsLoss(pos_weight=torch.tensor((1 - pos) / pos))
    for _ in range(15):
        net.train()
        for j in rng.permutation(len(tr)):
            s = tr[j]
            loss = lossf(net(torch.from_numpy(s["x"]), torch.from_numpy(s["ko"])), torch.from_numpy(s["y"]))
            opt.zero_grad()
            loss.backward()
            opt.step()
    net.eval()
    with torch.no_grad():
        for s in te:
            oof[s["gi"]] = torch.sigmoid(net(torch.from_numpy(s["x"]), torch.from_numpy(s["ko"]))).numpy()
y = np.concatenate([s["y"] for s in sets]) > 0.5
p = np.concatenate([oof[s["gi"]] for s in sets])
foreign = np.concatenate([s["foreign"] for s in sets])
known = np.concatenate([s["known"] for s in sets])
mask = foreign | ~y
out = {"contigs": int(len(y)), "flagged": int(y.sum()), "auc_flagged": float(roc_auc_score(y, p)),
       "auc_foreign_vs_main": float(roc_auc_score(foreign[mask], p[mask]))}  # fmt: skip
sweep = {}
for t in (0.3, 0.5, 0.7, 0.8, 0.9):
    newp = dict(run.pieces)
    for s in sets:
        k = keys[s["gi"]]
        newp[k] = pieces[k][oof[s["gi"]] < t]
    sweep[str(t)] = truth_eval(run, newp)
out["truth_by_threshold"] = sweep
out["before"] = truth_eval(run, run.pieces)
print(json.dumps(out, indent=1))
L.save_json(out, L.HERE / "diag74c-oral.json")
