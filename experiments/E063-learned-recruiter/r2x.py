"""E063: the learned recruiter (R2) on a fusion arm's components; outputs cached for rules.

As E062's `r2.py`: one network per site, a masked softmax per sample over the sample's
components (selected bins and background components after fusion), trained on v0's own
bins (pseudo-labels, no truth) with two dynamic fragment views per member (500-2,500 bp,
4-mers from the sequence, depth re-simulated every epoch with R1's noise model).
- Inputs: log 4-mer frequencies (pseudocount 1) and log(depth + 0.05), z-scored on the
  eligible contigs, and log length. Network 157 -> 384 -> 384 -> components (LayerNorm,
  GELU, dropout 0.1), AdamW, one-cycle learning rate, label smoothing 0.05, 5 epochs.
- Calibration: four models, each trained without a quarter of the selected bins, score
  those bins' members and fragments (fresh depth). Their rows stand for genomes without a
  bin. R1 scores the same rows with that quarter removed from the competitors.
- `--oe` (R2-OE, designed outliers): every epoch adds synthetic strains, a quarter as
  many rows as the real ones, labelled with an extra "none of these" class that every
  sample may use. They are members (depth x exp(delta)) and fragments (parent depth x
  exp(delta), then count noise), with delta ~ N(0, sigma^2) per sample (the same for the
  sample's plain and EM columns) and sigma 0.3, 0.6 or 1.0 per row.

Saved per row (calibration rows and the unbinned contigs from 500 bp): the network's
choice (argmax over the sample's components, or "none"), its softmax probability (MSP),
top-two logit gap, maximum logit and logsumexp (energy = -logsumexp); R1's depth deviance
and the 4-mer G statistic under the network's choice; R1's best component. `r2rules.py`
turns them into decisions.

`--linear` (an ablation): the network is one linear layer (a multinomial logistic
regression on the same inputs, views and calibration), to ask whether the gain needs the
hidden layers.

Usage: .pixi/envs/ml/bin/python experiments/E063-learned-recruiter/r2x.py SITE FUSION [--oe]
         [--linear]
  FUSION: an `arms63.py` fusion arm (`default`, `fu:<f>:<marker>:<s>`, ...)
Output: scratch/E063/<site>/r2-<fusion>[-oe][-linear].npz
"""

from __future__ import annotations

import sys
import time

import numpy as np
import torch
from scipy import stats
from torch import nn

import arms63 as A
import base63 as B

EPOCHS = 5
HIDDEN = 384
FOLDS = 4
BATCH = 1024
SIGMAS = (0.3, 0.6, 1.0)
LINEAR = "--linear" in sys.argv
torch.set_num_threads(6)


class Net(nn.Module):
    def __init__(self, d_in: int, k: int):
        super().__init__()
        if LINEAR:  # the ablation: a linear softmax on the same inputs and views
            self.body = nn.Linear(d_in, k)
            return
        self.body = nn.Sequential(
            nn.Linear(d_in, HIDDEN), nn.LayerNorm(HIDDEN), nn.GELU(), nn.Dropout(0.1),
            nn.Linear(HIDDEN, HIDDEN), nn.LayerNorm(HIDDEN), nn.GELU(), nn.Dropout(0.1),
            nn.Linear(HIDDEN, k),
        )  # fmt: skip

    def forward(self, x):
        return self.body(x)


class Featurizer:
    def __init__(self, U):
        el = np.arange(U.n_eligible)
        t = self._tnf(U.kmer4[el])
        self.t_mu, self.t_sd = t.mean(0), t.std(0) + 1e-6
        d = np.log(U.depth[el] + 0.05)
        self.d_mu, self.d_sd = d.mean(0), d.std(0) + 1e-6

    @staticmethod
    def _tnf(k):
        c = k.astype(np.float64) + 1.0
        return np.log(c / c.sum(axis=1, keepdims=True))

    def __call__(self, kmer4, depth, length) -> np.ndarray:
        t = (self._tnf(kmer4) - self.t_mu) / self.t_sd
        d = (np.log(np.asarray(depth, dtype=np.float64) + 0.05) - self.d_mu) / self.d_sd
        ln = (np.log(length.astype(np.float64)) - 8.0)[:, None]
        return np.hstack([t, d, ln]).astype(np.float32)


def simulate(parent_depth, length, noise, rng) -> np.ndarray:
    """Fragment depth from its parent's, thinned to its length (R1's noise model)."""
    lf = length.astype(np.float64)
    o = rng.normal(-noise.bias / lf, np.sqrt(noise.v_o))
    mean = parent_depth * (lf[:, None] / 150.0) * np.exp(o)[:, None]
    r = noise.size[None, :]
    lam = rng.gamma(shape=r, scale=np.maximum(mean, 1e-12) / r)
    return (rng.poisson(lam) * 150.0 / lf[:, None]).astype(np.float64)


def make_bank(st, U, rows, per: int = 2, seed: int = 11) -> dict:
    rng = np.random.default_rng(seed)
    parents = np.repeat(rows, per)
    lmax = np.minimum(2500, U.lengths[parents] - 1)
    length = np.exp(rng.uniform(np.log(500), np.log(lmax))).astype(np.int64)
    start = (rng.uniform(0, 1, len(parents)) * (U.lengths[parents] - length + 1)).astype(np.int64)
    kmer4 = B.count_fragments(st, parents, start, length, "r2bank")
    return {"parent": parents, "length": length, "kmer4": kmer4}


def shift(depth, samples_of_col, sigma, rng) -> np.ndarray:
    """depth x exp(delta[sample]) per row, delta ~ N(0, sigma_row^2) per sample."""
    n_s = int(samples_of_col.max()) + 1
    delta = rng.normal(0.0, 1.0, (len(depth), n_s)) * sigma[:, None]
    return depth * np.exp(delta[:, samples_of_col])


def train(x_real, y_real, s_real, frag_x, y_frag, s_frag, mask, seed, outlier_x=None):
    torch.manual_seed(seed)
    k = mask.shape[1]
    net = Net(x_real.shape[1], k)
    opt = torch.optim.AdamW(net.parameters(), lr=2e-3, weight_decay=1e-4)
    n_out = len(y_real) // 4 if outlier_x is not None else 0
    n = len(y_real) + len(y_frag) + n_out
    steps = EPOCHS * ((n + BATCH - 1) // BATCH)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=2e-3, total_steps=steps)
    loss_fn = nn.CrossEntropyLoss(label_smoothing=0.05)
    mask_t = torch.from_numpy(mask)
    rng = np.random.default_rng(seed)
    for epoch in range(EPOCHS):
        xs, ys, ss = [x_real, frag_x(seed * 100 + epoch)], [y_real, y_frag], [s_real, s_frag]
        if outlier_x is not None:
            xo, so = outlier_x(seed * 100 + epoch, n_out)
            xs.append(xo)
            ys.append(np.full(len(so), k - 1, dtype=np.int64))
            ss.append(so)
        x, y, s = np.vstack(xs), np.concatenate(ys), np.concatenate(ss)
        order = rng.permutation(len(y))
        net.train()
        total = 0.0
        for a in range(0, len(order), BATCH):
            b = order[a : a + BATCH]
            logits = net(torch.from_numpy(x[b]))
            logits = logits.masked_fill(~mask_t[torch.from_numpy(s[b])], -1e9)
            loss = loss_fn(logits, torch.from_numpy(y[b]))
            opt.zero_grad()
            loss.backward()
            opt.step()
            sched.step()
            total += float(loss) * len(b)
        print(f"    epoch {epoch}: loss {total / len(order):.3f}", flush=True)
    return net


@torch.no_grad()
def outputs(net, x, s, mask) -> dict:
    net.eval()
    n = len(x)
    out = {k: np.zeros(n) for k in ("msp", "gap", "maxlogit", "lse")}
    out["choice"] = np.zeros(n, dtype=np.int64)
    mask_t = torch.from_numpy(mask)
    for a in range(0, n, 8192):
        z = net(torch.from_numpy(x[a : a + 8192]))
        z = z.masked_fill(~mask_t[torch.from_numpy(s[a : a + 8192])], -1e9)
        top = torch.topk(z, 2, dim=1)
        lse = torch.logsumexp(z, dim=1)
        sl = slice(a, a + len(z))
        out["choice"][sl] = top.indices[:, 0].numpy()
        out["maxlogit"][sl] = top.values[:, 0].numpy()
        out["gap"][sl] = (top.values[:, 0] - top.values[:, 1]).numpy()
        out["lse"][sl] = lse.numpy()
        out["msp"][sl] = torch.exp(top.values[:, 0] - lse).numpy()
    return out


def universe_with(U, kmer4, depth, lengths, samples):
    return B.BR.Universe(np.concatenate([U.lengths, lengths]), np.concatenate([U.samples, samples]),
                         np.vstack([U.kmer4, kmer4.astype(np.float32)]),
                         np.vstack([U.depth, depth]),
                         np.concatenate([U.bin, np.full(len(lengths), -1, dtype=np.int64)]),
                         U.n_eligible)  # fmt: skip


def r1_under(u, rows, choice, comp, noise, tau, limits_c):
    """R1's deviance and the 4-mer G statistic of each row under component `choice`."""
    dev = np.full(len(rows), np.inf)
    g = np.full(len(rows), np.inf)
    ok = (choice >= 0) & (choice < len(comp.sample))
    for a in range(0, len(rows), 20000):
        sl = slice(a, a + 20000)
        m = ok[sl]
        rr, cc = rows[sl][m], choice[sl][m]
        if len(rr):
            _, st_ = B.BR.loglik(u, rr, comp, cc[:, None], noise, tau)
            idx = np.flatnonzero(m) + a
            dev[idx] = st_[:, 0]
            g[idx] = B.comp_g(u, rr, cc, comp)
    return dev, g


def main(site: str, fusion: str, oe: bool) -> None:
    t_start = time.perf_counter()
    st = B.setup(site)
    p = st.params
    U = B.copy_universe(st.U)
    comp0 = B.BR.components(U, st.pool, st.markers, st.n_bins, p)
    fuse_fn = A.fusion_fn(fusion)
    fused = B.BR.fuse(comp0, p) if fuse_fn is None else fuse_fn(st, U, comp0)
    fused_rows = {}
    for qc, j in fused.items():
        for r in comp0.members[qc]:
            fused_rows[int(r)] = int(comp0.bin_index[j])
            U.bin[r] = comp0.bin_index[j]
    comp = B.BR.components(U, st.pool, st.markers, st.n_bins, p)
    noise = B.BR.fit_noise(U, comp, B.BR.column_weights(U.depth.shape[1], p.depth_columns), p.seed)
    chi = float(stats.chi2.ppf(1 - p.alpha_t, df=float(noise.weight.sum())))
    q = B.query(U, comp, noise, p)
    k = len(comp.members) + (1 if oe else 0)
    n_s = int(U.samples.max()) + 1
    mask = np.zeros((n_s, k), dtype=bool)
    mask[comp.sample, np.arange(len(comp.members))] = True
    if oe:
        mask[:, -1] = True
    label = np.full(len(U.lengths), -1, dtype=np.int64)
    for j, m in enumerate(comp.members):
        label[m] = j
    real = np.flatnonzero(label >= 0)
    bank = make_bank(st, U, real)
    feat = Featurizer(U)
    x_real = feat(U.kmer4[real], U.depth[real], U.lengths[real])
    y_real, s_real = label[real], U.samples[real]
    y_frag, s_frag = label[bank["parent"]], U.samples[bank["parent"]]
    half = U.depth.shape[1] // 2
    col_sample = np.concatenate([np.arange(half), np.arange(half)])

    def frag_depth(seed, sel=None, parent_depth=None):
        rng = np.random.default_rng(seed)
        par = bank["parent"] if sel is None else bank["parent"][sel]
        ln = bank["length"] if sel is None else bank["length"][sel]
        pdep = U.depth[par] if parent_depth is None else parent_depth
        return simulate(pdep, ln, noise, rng)

    def frag_x(seed, sel=None):
        sl = slice(None) if sel is None else sel
        return feat(bank["kmer4"][sl], frag_depth(seed, sel), bank["length"][sl])

    def outlier_fn(keep_rows=None, keep_frag=None):
        def make(seed, n_out):
            rng = np.random.default_rng(seed + 7)
            pool_r = np.arange(len(real)) if keep_rows is None else np.flatnonzero(keep_rows)
            pool_f = np.arange(len(bank["parent"])) if keep_frag is None else np.flatnonzero(keep_frag)
            n_r = n_out // 3
            pr = rng.choice(pool_r, n_r)
            pf = rng.choice(pool_f, n_out - n_r)
            sig_r = rng.choice(SIGMAS, n_r)
            sig_f = rng.choice(SIGMAS, n_out - n_r)
            dr = shift(U.depth[real[pr]], col_sample, sig_r, rng)
            par = bank["parent"][pf]
            df = simulate(shift(U.depth[par], col_sample, sig_f, rng), bank["length"][pf],
                          noise, rng)  # fmt: skip
            x = np.vstack([feat(U.kmer4[real[pr]], dr, U.lengths[real[pr]]),
                           feat(bank["kmer4"][pf], df, bank["length"][pf])])  # fmt: skip
            return x, np.concatenate([s_real[pr], s_frag[pf]])

        return make

    print(f"{site}: {len(comp.members)} components ({int(comp.is_bin.sum())} bins), "
          f"{len(real)} member rows, {len(y_frag)} fragments, outliers {oe}", flush=True)  # fmt: skip
    # Typicality limits for the 4-mer gate: members and bank fragments of bins.
    ub = universe_with(U, bank["kmer4"], frag_depth(5), bank["length"], s_frag)
    ub.bin[len(U.lengths):] = U.bin[bank["parent"]]
    limits = B.comp_limits(ub, comp, 0.05, p.seed)
    # Calibration folds.
    bins = np.flatnonzero(comp.is_bin)
    fold = np.random.default_rng(0).integers(0, FOLDS, len(bins))
    cal = {kk: [] for kk in ("band", "bp", "choice", "msp", "gap", "maxlogit", "lse", "dev", "g",
                             "r1best", "r1margin", "sample")}  # fmt: skip
    for f in range(FOLDS):
        held = bins[fold == f]
        keep_c = np.ones(len(comp.members), dtype=bool)
        keep_c[held] = False
        mk = mask.copy()
        mk[:, : len(comp.members)] &= keep_c[None, :]
        r_sel, f_sel = keep_c[y_real], keep_c[y_frag]
        print(f"  fold {f}: {len(held)} bins held out", flush=True)
        net = train(x_real[r_sel], y_real[r_sel], s_real[r_sel],
                    lambda sd, sel=f_sel: frag_x(sd, sel), y_frag[f_sel], s_frag[f_sel], mk,
                    seed=f + 1,
                    outlier_x=outlier_fn(r_sel, f_sel) if oe else None)  # fmt: skip
        hr, hf = ~r_sel, ~f_sel
        dep_h = frag_depth(999, hf)
        xh = np.vstack([x_real[hr], feat(bank["kmer4"][hf], dep_h, bank["length"][hf])])
        sh = np.concatenate([s_real[hr], s_frag[hf]])
        o = outputs(net, xh, sh, mk)
        # The same rows for R1: real rows in U, fragments appended.
        uh = universe_with(U, bank["kmer4"][hf], dep_h, bank["length"][hf], s_frag[hf])
        rows_h = np.concatenate([real[hr], len(U.lengths) + np.arange(int(hf.sum()))])
        choice = np.where(o["choice"] < len(comp.members), o["choice"], -1)
        dev, g = r1_under(uh, rows_h, choice, comp, noise, p.tau, limits)
        r1b = np.full(len(rows_h), -1, dtype=np.int64)
        r1m = np.full(len(rows_h), np.nan)
        for s in np.unique(sh):
            m = sh == s
            sc = B.score_x(uh, s, rows_h[m], comp, noise, p.tau, allowed=keep_c)
            r1b[m], r1m[m] = sc["best"], sc["margin"]
        cal["band"].append(B.BR.band_of(uh.lengths[rows_h]))
        cal["bp"].append(uh.lengths[rows_h].astype(np.float64))
        cal["choice"].append(choice)
        for kk in ("msp", "gap", "maxlogit", "lse"):
            cal[kk].append(o[kk])
        cal["dev"].append(dev)
        cal["g"].append(g)
        cal["r1best"].append(r1b)
        cal["r1margin"].append(r1m)
        cal["sample"].append(sh)
        del net
    cal = {kk: np.concatenate(v) for kk, v in cal.items()}
    print("  final model", flush=True)
    net = train(x_real, y_real, s_real, frag_x, y_frag, s_frag, mask, seed=0,
                outlier_x=outlier_fn() if oe else None)  # fmt: skip
    rows = q["row"]
    o = outputs(net, feat(U.kmer4[rows], U.depth[rows], U.lengths[rows]), U.samples[rows], mask)
    choice = np.where(o["choice"] < len(comp.members), o["choice"], -1)
    dev, g = r1_under(U, rows, choice, comp, noise, p.tau, limits)
    tag = fusion.replace(":", "_") + ("-oe" if oe else "") + ("-linear" if LINEAR else "")
    np.savez(B.SCRATCH / site / f"r2-{tag}.npz",
             **{f"cal_{kk}": v for kk, v in cal.items()},
             q_row=rows, q_choice=choice, q_dev=dev, q_g=g, q_r1best=q["best"],
             q_r1margin=q["margin"], q_r1dev=q["deviance"],
             **{f"q_{kk}": o[kk] for kk in ("msp", "gap", "maxlogit", "lse")},
             comp_is_bin=comp.is_bin, comp_bin_index=comp.bin_index,
             fused_rows=np.array(list(fused_rows.items()), dtype=np.int64).reshape(-1, 2),
             limits=np.array([limits.get(b, np.inf) for b in range(6)]), chi=chi)  # fmt: skip
    print(f"{site}: R2 ({tag}) took {(time.perf_counter() - t_start) / 60:.0f} min", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], "--oe" in sys.argv[3:])
