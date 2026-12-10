"""E062: truth-free recruiters (no truth is read here; `arms.py` scores them).

A recruiter adds unbinned contigs of a sample (eligible ones that selection left out, and
500-999 bp contigs) to that sample's selected bins. It never moves or removes a binned
contig. All recruiters work on a `common.Universe`, but read only its sequences' counts,
depth, lengths, samples, bins, the run's pool and the run's marker table.

- `distance` (R0): E059's `recruit_check.py`, extended to 500 bp. v0's feature space
  (z-scored log TNF / sqrt(136), 4 x z-scored log1p depth / sqrt(columns); the z-scores
  use the eligible contigs' mean and spread, as v0 computes them); each bin's centre and
  per-dimension spread (bp-weighted, spreads floored at the sample's median spread); an
  unbinned contig joins its nearest bin if the root mean squared z-score is at most t and
  at most 0.8 x that of the second nearest.
- `Likelihood` (R1): each component is a genome model:
  - components: the sample's selected bins, plus background components, the pool's
    non-selected candidates taken greedily by DAS Tool's score (then size) when at most
    10% of their bp is already in a bin or an earlier background component, trimmed to
    their free contigs, if at least 50 kb remain;
  - depth: a contig's reads in each column (depth x length / 150) are negative binomial
    around s x the component's abundance x length / 150 (+ 0.05 stray reads), where the
    contig's log scale log s ~ N(-bias / length, v_o) is profiled by Fisher scoring and
    Laplace-corrected. Plain and asm-em columns have their own NB size; columns can be
    weighted or dropped;
  - composition: tau x the multinomial log-likelihood of the contig's 4-mer counts under
    the component's 4-mer frequencies (pseudocount 1);
  - `fit_noise` estimates the NB sizes, v_o and the length bias from the bins' own
    members, robustly (median absolute deviations), with no truth.
- `decide`: a contig joins its best component if that is a selected bin, its margin over
  the runner-up is at least m(length band), its depth is typical of the bin (deviance
  below the chi-square 1 - alpha_t quantile) and, for eligible contigs, it
  carries no marker family the bin already has.
- `lobo`: leave-one-bin-out calibration. Each bin's members are scored with the bin
  removed from the competitors; what another bin would accept is a false accept (a
  genome without a bin). m(band) is the smallest margin whose bp-weighted false-accept
  rate is at most alpha.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import sparse, stats

LOG_EPS_READS = 0.5  # pseudo-depth: half a read
READ_LENGTH = 150.0


def logfreq_counts(kmer4: np.ndarray) -> np.ndarray:
    c = kmer4.astype(np.float64) + 1.0
    return np.log(c / c.sum(axis=1, keepdims=True))


# --- R0: E059's distance recruiter --------------------------------------------------------


def v0_space(u) -> np.ndarray:
    """v0's features for every contig, z-scored with the eligible contigs' statistics."""
    tnf = logfreq_counts(u.kmer4).astype(np.float32)
    dep = np.log1p(u.depth.astype(np.float64))
    el = u.eligible

    def z(x):
        mu, sd = x[el].mean(axis=0), x[el].std(axis=0)
        sd[sd == 0] = 1.0
        return (x - mu) / sd

    return np.hstack([z(tnf) / np.sqrt(tnf.shape[1]),
                      4.0 * z(dep) / np.sqrt(dep.shape[1])]).astype(np.float32)  # fmt: skip


def distance(u, thresholds=(1.0, 1.5, 2.0), margin: float = 0.8, min_length: int = 500):
    """E059's recruiter: {threshold: {row: bin}} for unbinned rows >= min_length."""
    x = v0_space(u)
    w = u.lengths.astype(np.float64)
    out = {t: {} for t in thresholds}
    for s in np.unique(u.sample):
        bins = np.flatnonzero(u.bin_sample == s)
        if not len(bins):
            continue
        centres, spreads = [], []
        for b in bins:
            r = np.flatnonzero(u.bin == b)
            mu = np.average(x[r], axis=0, weights=w[r])
            spreads.append(np.sqrt(np.average((x[r] - mu) ** 2, axis=0, weights=w[r])))
            centres.append(mu)
        centres, spreads = np.array(centres), np.array(spreads)
        # E059 floored spreads at the sample's median spread; a column constant over the
        # sample's bins has median 0, so a tiny floor keeps the division finite.
        spreads = np.maximum(np.maximum(spreads, np.median(spreads, axis=0)), 1e-3)
        q = np.flatnonzero((u.sample == s) & (u.bin < 0) & (u.lengths >= min_length))
        for a in range(0, len(q), 2000):
            rows = q[a:a + 2000]
            d = np.sqrt((((x[rows, None, :] - centres[None]) / spreads[None]) ** 2).mean(axis=2))
            order = np.argsort(d, axis=1)
            near = d[np.arange(len(rows)), order[:, 0]]
            second = d[np.arange(len(rows)), order[:, 1]] if len(bins) > 1 else np.inf
            for t in thresholds:
                ok = (near <= t) & (near <= margin * second)
                for i, j in zip(rows[ok], order[ok, 0], strict=True):
                    out[t][int(i)] = int(bins[j])
    return out


# --- R1: the likelihood recruiter ---------------------------------------------------------


@dataclass
class Components:
    sample: np.ndarray  # per component
    is_bin: np.ndarray  # bool
    bin_index: np.ndarray  # the run's bin index for bins, -1 for background
    members: list  # row arrays
    logp: np.ndarray  # (K, 136) log 4-mer frequencies
    abund: np.ndarray  # (K, D) bp-weighted mean depth
    families: list = field(default_factory=list)  # per bin: set of marker families


def _das_score(fc: np.ndarray, n_fam: int) -> float:
    present = fc > 0
    unique = int(present.sum())
    if unique == 0:
        return -np.inf
    dup = int((fc > 1).sum())
    extra = int((fc[present] - 1).sum())
    return unique / n_fam - 0.6 * dup / unique - 0.5 * extra / n_fam


def components(u, markers: sparse.csr_matrix, background: bool = True,
               min_bp: int = 50_000, max_owned: float = 0.1) -> Components:  # fmt: skip
    """Selected bins and (optionally) background components, per sample."""
    n_el = int(u.eligible.sum())
    owned = np.zeros(u.n, dtype=bool)
    owned[u.bin >= 0] = True
    sample, is_bin, bin_index, members = [], [], [], []
    for b in range(len(u.bin_names)):
        sample.append(int(u.bin_sample[b]))
        is_bin.append(True)
        bin_index.append(b)
        members.append(np.flatnonzero(u.bin == b))
    if background:
        n_fam = markers.shape[1]
        scored = []
        for name, m in u.run.pool():
            if u.lengths[m].sum() < min_bp:
                continue
            fc = np.asarray(markers[m].sum(axis=0)).ravel()
            scored.append((-_das_score(fc, n_fam), -int(u.lengths[m].sum()), name, m))
        scored.sort(key=lambda t: t[:3])
        for _, _, _, m in scored:
            bp = u.lengths[m]
            own = owned[m]
            if bp[own].sum() > max_owned * bp.sum() or bp[~own].sum() < min_bp:
                continue
            free = m[~own]
            owned[free] = True
            sample.append(int(u.sample[free[0]]))
            is_bin.append(False)
            bin_index.append(-1)
            members.append(free)
    k = len(members)
    logp = np.zeros((k, 136))
    abund = np.zeros((k, u.depth.shape[1]))
    for j, m in enumerate(members):
        c = u.kmer4[m].astype(np.float64).sum(axis=0) + 1.0
        logp[j] = np.log(c / c.sum())
        w = u.lengths[m].astype(np.float64)
        abund[j] = (u.depth[m].astype(np.float64) * w[:, None]).sum(axis=0) / w.sum()
    fams = []
    for j, m in enumerate(members):
        if is_bin[j]:
            el = m[m < n_el]
            fams.append(set(np.flatnonzero(np.asarray(markers[el].sum(axis=0)).ravel())))
        else:
            fams.append(set())
    return Components(np.array(sample), np.array(is_bin), np.array(bin_index), members,
                      logp, abund, fams)  # fmt: skip


@dataclass
class Noise:
    """Negative-binomial read counts with a contig scale (see the module docstring)."""

    size: np.ndarray  # NB size r per column (var = mu + mu^2 / r)
    v_o: float  # variance of the contig's log scale
    bias: float  # mean log scale = -bias / length (shorter contigs read lower)
    weight: np.ndarray  # per column: 0 drops a column
    delta: float = 0.05  # stray reads per column (mis-mapping floor of the mean)


def _robust_var(x: np.ndarray) -> float:
    med = np.median(x)
    return float((1.4826 * np.median(np.abs(x - med))) ** 2)


def reads(u, rows: np.ndarray) -> np.ndarray:
    """Depth (bases per bp) x length / read length: reads per column."""
    return u.depth[rows].astype(np.float64) * (u.lengths[rows, None] / READ_LENGTH)


def fit_noise(u, comp: Components, col_weight: np.ndarray, inflate: float = 1.0) -> Noise:
    """From the bins' own members (no truth): each member's log scale against its bin
    (Poisson MLE over the weighted columns), its spread and its trend with length, and
    per column kind the NB size from long members' log residuals (var ~ 1/mu + 1/r).
    `inflate` multiplies both variances (1/r and v_o)."""
    d = u.depth.shape[1]
    half = d // 2
    rows, ks = [], []
    for j in np.flatnonzero(comp.is_bin):
        rows.append(comp.members[j])
        ks.append(np.full(len(comp.members[j]), j))
    rows, ks = np.concatenate(rows), np.concatenate(ks)
    rng = np.random.default_rng(0)
    if len(rows) > 200_000:
        pick = rng.choice(len(rows), 200_000, replace=False)
        rows, ks = rows[pick], ks[pick]
    length = u.lengths[rows].astype(np.float64)
    n = reads(u, rows)
    m = comp.abund[ks] * (length[:, None] / READ_LENGTH)
    w = col_weight > 0
    tot_n, tot_m = n[:, w].sum(axis=1), m[:, w].sum(axis=1)
    ok = (tot_n >= 20) & (tot_m > 0)
    t = np.log(tot_n[ok] / tot_m[ok])
    lo = ok.copy()
    lo[ok] = length[ok] >= 5000
    v_o = max(_robust_var(np.log(tot_n[lo] / tot_m[lo])) - float(np.median(1.0 / tot_n[lo])), 1e-4)
    # trend: median log scale by length band ~ -bias / length
    xs, ys = [], []
    for a, b in ((1000, 1500), (1500, 2500), (2500, 5000), (5000, 20000)):
        sel = (length[ok] >= a) & (length[ok] < b)
        if sel.sum() > 100:
            xs.append(float(np.median(1.0 / length[ok][sel])))
            ys.append(float(np.median(t[sel])))
    xs, ys = np.array(xs), np.array(ys)
    bias = float(max(-(xs @ ys) / (xs @ xs), 0.0)) if len(xs) else 0.0
    size = np.zeros(d)
    scale = np.exp(np.log(np.maximum(tot_n, 1e-9) / np.maximum(tot_m, 1e-9)))
    for cols in (slice(0, half), slice(half, d)):
        mu = (m[:, cols] * scale[:, None]).ravel()
        nn = n[:, cols].ravel()
        sel = (mu >= 50) & (nn > 0) & np.repeat(ok, cols.stop - cols.start)
        if sel.sum() < 500:
            size[cols] = 50.0
            continue
        e = np.log(nn[sel] / mu[sel])
        excess = _robust_var(e) - float(np.median(1.0 / mu[sel]))
        size[cols] = 1.0 / max(excess * inflate, 1e-3)
    return Noise(size, v_o * inflate, bias, col_weight.astype(np.float64))


def _nb_terms(n, mu, r):
    """mu-dependent part of the NB log pmf, and the unit deviance."""
    ll = r * np.log(r / (r + mu)) + n * np.log(mu / (r + mu))
    with np.errstate(divide="ignore", invalid="ignore"):
        dev = 2.0 * (np.where(n > 0, n * np.log(n / mu), 0.0)
                     - (n + r) * np.log((n + r) / (mu + r)))  # fmt: skip
    return ll, dev


def loglik(u, rows: np.ndarray, comp: Components, cand: np.ndarray, noise: Noise, tau: float,
           iterations: int = 4):  # fmt: skip
    """Log-likelihoods (len(rows), k): depth (NB with the contig's log scale t profiled by
    Fisher scoring under its N(-bias / length, v_o) prior, Laplace-corrected) + tau x
    composition; and the depth deviance at t. `cand` is (len(rows), k) component indices
    per row, or a 1-D array shared by all rows."""
    if cand.ndim == 1:
        cand = np.broadcast_to(cand, (len(rows), len(cand)))
    length = u.lengths[rows].astype(np.float64)
    n = reads(u, rows)[:, None, :]  # (q, 1, D)
    m = comp.abund[cand] * (length[:, None, None] / READ_LENGTH)  # (q, k, D)
    r, w, delta = noise.size, noise.weight, noise.delta
    prior = -noise.bias / length[:, None]  # (q, 1)
    tot_n = (w * n).sum(axis=2)
    tot_m = (w * m).sum(axis=2)
    t = np.clip(np.log((tot_n + 0.5) / (tot_m + 0.5)), -8.0, 8.0)
    for _ in range(iterations):
        mu_s = np.exp(t)[:, :, None] * m
        mu = mu_s + delta
        score = (w * (n / mu - (n + r) / (mu + r)) * mu_s).sum(axis=2) - (t - prior) / noise.v_o
        info = (w * mu_s * mu_s * r / (mu * (mu + r))).sum(axis=2) + 1.0 / noise.v_o
        t = np.clip(t + score / info, -8.0, 8.0)
    mu_s = np.exp(t)[:, :, None] * m
    mu = mu_s + delta
    ll, dev = _nb_terms(n, mu, r)
    info = (w * mu_s * mu_s * r / (mu * (mu + r))).sum(axis=2) + 1.0 / noise.v_o
    ll_dep = (w * ll).sum(axis=2) - 0.5 * (t - prior) ** 2 / noise.v_o - 0.5 * np.log(info)
    stat = (w * dev).sum(axis=2) + (t - prior) ** 2 / noise.v_o
    ll_tnf = tau * np.einsum("qj,qkj->qk", u.kmer4[rows].astype(np.float64), comp.logp[cand])
    return ll_dep + ll_tnf, stat


def _shortlist(u, rows, comp: Components, cand: np.ndarray, noise: Noise, tau: float,
               own: np.ndarray | None, exclude_own: bool, k_depth: int = 8,
               k_comp: int = 4) -> np.ndarray:  # fmt: skip
    """Per row, local indices (into `cand`) of the components worth exact scoring: the
    k_depth nearest in weighted log(depth + 0.1), the k_comp best by composition, and the
    row's own bin (unless excluded); k_depth + k_comp columns (filled with others)."""
    k_all = len(cand)
    k = min(k_all, k_depth + k_comp)
    if k == k_all and not exclude_own:
        return np.broadcast_to(np.arange(k_all), (len(rows), k_all))
    w = noise.weight
    x = np.log(u.depth[rows].astype(np.float64) + 0.1)
    y = np.log(comp.abund[cand] + 0.1)
    dist = (w * x * x).sum(axis=1)[:, None] + (w * y * y).sum(axis=1)[None, :] - 2 * (x * w) @ y.T
    cmp = u.kmer4[rows].astype(np.float64) @ comp.logp[cand].T
    own_local = None
    if own is not None:
        lookup = {int(b): j for j, b in enumerate(comp.bin_index[cand]) if b >= 0}
        own_local = np.array([lookup.get(int(b), -1) for b in own])
        has = own_local >= 0
        if exclude_own:
            dist[np.flatnonzero(has), own_local[has]] = np.inf
            cmp[np.flatnonzero(has), own_local[has]] = -np.inf
    pick = np.zeros(dist.shape, dtype=bool)
    kd, kc = min(k_depth, k_all), min(k_comp, k_all)
    np.put_along_axis(pick, np.argpartition(dist, kd - 1, axis=1)[:, :kd], True, axis=1)
    np.put_along_axis(pick, np.argpartition(-cmp, kc - 1, axis=1)[:, :kc], True, axis=1)
    if own_local is not None and not exclude_own:
        has = own_local >= 0
        pick[np.flatnonzero(has), own_local[has]] = True
    if own_local is not None and exclude_own:
        has = own_local >= 0
        pick[np.flatnonzero(has), own_local[has]] = False
    # selected first, then the nearest by depth to fill
    key = np.where(pick, -1e300, dist)
    if exclude_own and own_local is not None:
        has = own_local >= 0
        key[np.flatnonzero(has), own_local[has]] = np.inf
    k_out = min(k, k_all - (1 if exclude_own else 0)) or 1
    return np.argpartition(key, k_out - 1, axis=1)[:, :k_out]


def score_sample(u, s: int, rows: np.ndarray, comp: Components, noise: Noise, tau: float,
                 chunk: int = 4000, exclude_own: bool = False):  # fmt: skip
    """For rows of sample s: best component, its margin over the runner-up and the depth
    deviance for the best. With `exclude_own`, each row's own bin is removed (leave one
    bin out). Exact scores only for each row's shortlist (`_shortlist`)."""
    cand = np.flatnonzero(comp.sample == s)
    out = {"best": np.full(len(rows), -1, dtype=np.int64), "margin": np.full(len(rows), np.nan),
           "maha": np.full(len(rows), np.nan)}  # fmt: skip
    if len(cand) == 0 or (exclude_own and len(cand) == 1):
        return out
    own = u.bin[rows]
    for a in range(0, len(rows), chunk):
        rr = rows[a:a + chunk]
        local = _shortlist(u, rr, comp, cand, noise, tau, own[a:a + chunk], exclude_own)
        c2 = cand[local]
        ll, dev = loglik(u, rr, comp, c2, noise, tau)
        if exclude_own:
            o = own[a:a + chunk, None]
            ll[(comp.bin_index[c2] == o) & (o >= 0)] = -np.inf
        if ll.shape[1] == 1:
            best = np.zeros(len(rr), dtype=np.int64)
            margin = np.full(len(rr), np.inf)
        else:
            top2 = np.argpartition(-ll, 1, axis=1)[:, :2]
            v2 = np.take_along_axis(ll, top2, axis=1)
            first = np.argmax(v2, axis=1)
            best = top2[np.arange(len(rr)), first]
            margin = v2.max(axis=1) - v2.min(axis=1)
        out["best"][a:a + chunk] = c2[np.arange(len(rr)), best]
        out["margin"][a:a + chunk] = margin
        out["maha"][a:a + chunk] = dev[np.arange(len(rr)), best]
    return out


def band_of(lengths: np.ndarray, edges=(750, 1000, 1500, 2500, 5000)) -> np.ndarray:
    return np.searchsorted(np.array(edges), lengths, side="right")


def lobo(u, comp: Components, noise: Noise, tau: float, alphas, alpha_t: float,
         rows: np.ndarray | None = None, max_rows: int = 60_000, seed: int = 0) -> dict:  # fmt: skip
    """Leave-one-bin-out: per length band, the margin m(alpha) whose bp-weighted
    false-accept rate is at most alpha, and the recall at that margin.

    Rows are bins' members, or `rows` (for example members plus simulated fragments in an
    augmented universe), sampled to `max_rows` per length band. Bands without rows borrow
    the nearest measured band's margins.
    """
    rng = np.random.default_rng(seed)
    mem = np.flatnonzero(u.bin >= 0) if rows is None else rows
    band_all = band_of(u.lengths[mem])
    keep = []
    for b in np.unique(band_all):
        idx = mem[band_all == b]
        keep.append(np.sort(rng.choice(idx, max_rows, replace=False)) if len(idx) > max_rows else idx)
    mem = np.sort(np.concatenate(keep))
    d = u.depth.shape[1]
    chi = stats.chi2.ppf(1 - alpha_t, df=float(noise.weight.sum()) or d)
    recs = {"fa_margin": [], "fa_ok": [], "fa_bp": [], "fa_band": [],
            "tr_margin": [], "tr_ok": [], "tr_bp": [], "tr_band": []}  # fmt: skip
    for s in np.unique(u.sample[mem]):
        rs = mem[u.sample[mem] == s]
        loo = score_sample(u, s, rs, comp, noise, tau, exclude_own=True)
        own = score_sample(u, s, rs, comp, noise, tau)
        band = band_of(u.lengths[rs])
        ok_fa = comp.is_bin[np.maximum(loo["best"], 0)] & (loo["best"] >= 0) & (loo["maha"] <= chi)
        right = comp.bin_index[np.maximum(own["best"], 0)] == u.bin[rs]
        ok_tr = right & (own["maha"] <= chi)
        recs["fa_margin"].append(loo["margin"])
        recs["fa_ok"].append(ok_fa)
        recs["fa_bp"].append(u.lengths[rs])
        recs["fa_band"].append(band)
        recs["tr_margin"].append(own["margin"])
        recs["tr_ok"].append(ok_tr)
        recs["tr_bp"].append(u.lengths[rs])
        recs["tr_band"].append(band)
    r = {k: np.concatenate(v) for k, v in recs.items()}
    out = {}
    for alpha in alphas:
        margins = {}
        for b in range(6):
            fm = r["fa_band"] == b
            if fm.sum() < 200:
                continue
            margins[b] = _margin_for(r["fa_margin"][fm], r["fa_ok"][fm], r["fa_bp"][fm], alpha)
        # Bands without rows take the nearest measured band's margin.
        if margins:
            measured = sorted(margins)
            for b in range(6):
                if b not in margins:
                    margins[b] = margins[min(measured, key=lambda m: (abs(m - b), -m))]
        recall = {}
        for b, m in margins.items():
            tm = r["tr_band"] == b
            if tm.any():
                acc = r["tr_ok"][tm] & (r["tr_margin"][tm] >= m)
                recall[b] = float(r["tr_bp"][tm][acc].sum() / r["tr_bp"][tm].sum())
        out[alpha] = {"margin": margins, "recall": recall}
    return out


def _margin_for(margin, ok, bp, alpha: float) -> float:
    """Smallest m with sum(bp[ok & margin >= m]) / sum(bp) <= alpha."""
    total = bp.sum()
    cand = np.sort(margin[ok])[::-1]
    w = bp[ok][np.argsort(margin[ok])[::-1]]
    cum = np.cumsum(w) / total
    # accepted bp at threshold cand[i] (accept margin >= cand[i]) is cum[i]
    over = np.flatnonzero(cum > alpha)
    if not len(over):
        return 0.0
    return float(np.nextafter(cand[over[0]], np.inf))


def score_rows(u, comp: Components, noise: Noise, tau: float, rows: np.ndarray) -> dict:
    """Best component, margin and Mahalanobis statistic for every row (any samples)."""
    out = {"best": np.full(len(rows), -1, dtype=np.int64), "margin": np.full(len(rows), np.nan),
           "maha": np.full(len(rows), np.nan)}  # fmt: skip
    for s in np.unique(u.sample[rows]):
        idx = np.flatnonzero(u.sample[rows] == s)
        sc = score_sample(u, s, rows[idx], comp, noise, tau)
        for k in out:
            out[k][idx] = sc[k]
    return out


def apply(u, comp: Components, rows: np.ndarray, sc: dict, margins: dict, chi: float,
          markers: sparse.csr_matrix | None) -> dict:  # fmt: skip
    """{row: bin index}: best is a selected bin, margin >= m(band), typical depth, and
    (eligible contigs) no marker family the bin already has."""
    band = band_of(u.lengths[rows])
    m = np.array([margins.get(int(b), np.inf) for b in band])
    best = np.maximum(sc["best"], 0)
    ok = (sc["best"] >= 0) & comp.is_bin[best] & (sc["margin"] >= m) & (sc["maha"] <= chi)
    n_el = int(u.eligible.sum())
    out = {}
    for i, j in zip(rows[ok], best[ok], strict=True):
        if markers is not None and i < n_el:
            fam = set(markers.indices[markers.indptr[i]:markers.indptr[i + 1]].tolist())
            if fam & comp.families[j]:
                continue
        out[int(i)] = int(comp.bin_index[j])
    return out


def chi_limit(noise: Noise, alpha_t: float) -> float:
    return float(stats.chi2.ppf(1 - alpha_t, df=float(noise.weight.sum())))


# --- F: fusion of background components into bins ------------------------------------------


def _family_matrix(u, comp: Components, markers: sparse.csr_matrix) -> np.ndarray:
    n_el = int(u.eligible.sum())
    return np.array([np.asarray(markers[m[m < n_el]].sum(axis=0)).ravel() for m in comp.members])


def _jsd_rows(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    mix = 0.5 * (p + q)
    return 0.5 * ((p * np.log(p / mix)).sum(axis=-1) + (q * np.log(q / mix)).sum(axis=-1))


def fusion_stats(u, comp: Components, markers: sparse.csr_matrix, eps: float = 0.05) -> dict:
    """Every (background component q, selected bin b) pair of a sample:
    - depth, per column kind (plain, asm-em): lr_j = log((a_q + eps) / (a_b + eps)); the
      scale t is their mean weighted by sqrt((a_q + eps)(a_b + eps)), the shape the
      weighted RMS of lr_j - t;
    - composition: Jensen-Shannon divergence of the 4-mer frequencies;
    - markers: families in both (dup), families q adds to b, q's families, and DAS Tool's
      score of b and of b + q (from family counts).
    """
    fam = _family_matrix(u, comp, markers)
    n_fam = fam.shape[1]
    freq = np.exp(comp.logp)
    d = comp.abund.shape[1]
    half = d // 2
    out = {k: [] for k in ("q", "b", "bp_q", "bp_b", "t", "shape", "t_asm", "shape_asm", "jsd",
                           "dup", "adds", "nfam_q", "das_b", "das_bq")}  # fmt: skip
    bp = np.array([u.lengths[m].sum() for m in comp.members], dtype=np.float64)
    das = np.array([_das_score(f, n_fam) for f in fam])
    for s in np.unique(comp.sample):
        bins = np.flatnonzero(comp.is_bin & (comp.sample == s))
        qs = np.flatnonzero(~comp.is_bin & (comp.sample == s))
        if not len(bins) or not len(qs):
            continue
        for q in qs:
            for kind, cols in (("", slice(0, half)), ("_asm", slice(half, d))):
                aq, ab = comp.abund[q, cols] + eps, comp.abund[bins, cols] + eps
                lr = np.log(aq[None, :] / ab)
                w = np.sqrt(aq[None, :] * ab)
                t = (w * lr).sum(axis=1) / w.sum(axis=1)
                shape = np.sqrt((w * (lr - t[:, None]) ** 2).sum(axis=1) / w.sum(axis=1))
                out["t" + kind].append(t)
                out["shape" + kind].append(shape)
            out["q"].append(np.full(len(bins), q))
            out["b"].append(bins)
            out["bp_q"].append(np.full(len(bins), bp[q]))
            out["bp_b"].append(bp[bins])
            out["jsd"].append(_jsd_rows(freq[bins], freq[q][None, :]))
            out["dup"].append(((fam[bins] > 0) & (fam[q] > 0)).sum(axis=1))
            out["adds"].append(((fam[bins] == 0) & (fam[q] > 0)).sum(axis=1))
            out["nfam_q"].append(np.full(len(bins), int((fam[q] > 0).sum())))
            out["das_b"].append(das[bins])
            out["das_bq"].append(np.array([_das_score(fam[b] + fam[q], n_fam) for b in bins]))
    return {k: np.concatenate(v) for k, v in out.items()}


def fuse(u, comp: Components, st: dict, shape_max: float, t_max: float, jsd_max: float,
         dup_mode: str = "d1", unique: float = 0.0) -> dict:  # fmt: skip
    """{row: bin index}: each background component joins its closest bin (plain-depth
    shape + |scale|) among the bins that pass shape <= shape_max, |t| <= t_max,
    JSD <= jsd_max and the marker test (`dup_mode`: d0 no shared family; d1 at most one;
    das: DAS Tool's score of bin + component at least the bin's). With `unique` > 0 the
    closest bin must also be that many times closer than every other bin of the sample
    (passing or not)."""
    dist = st["shape"] + np.abs(st["t"])
    ok = (st["shape"] <= shape_max) & (np.abs(st["t"]) <= t_max) & (st["jsd"] <= jsd_max)
    if dup_mode == "d0":
        ok &= st["dup"] == 0
    elif dup_mode == "d1":
        ok &= st["dup"] <= 1
    elif dup_mode == "das":
        ok &= st["das_bq"] >= st["das_b"]
    elif dup_mode == "d1das":
        ok &= (st["dup"] <= 1) & (st["das_bq"] >= st["das_b"])
    else:
        raise ValueError(dup_mode)
    out = {}
    order = np.argsort(st["q"], kind="stable")
    qs, starts = np.unique(st["q"][order], return_index=True)
    bounds = list(starts[1:]) + [len(order)]
    for q, a, b in zip(qs, starts, bounds, strict=True):
        idx = order[a:b]
        good = idx[ok[idx]]
        if not len(good):
            continue
        i = good[np.argmin(dist[good])]
        if unique > 0 and len(idx) > 1:
            others = dist[idx[idx != i]]
            if others.min() < unique * dist[i]:
                continue
        bin_index = int(comp.bin_index[st["b"][i]])
        for row in comp.members[q]:
            out[int(row)] = bin_index
    return out


def with_recruits(u, extra: dict):
    """A copy of the universe whose bins include `extra` ({row: bin index})."""
    import dataclasses

    b = u.bin.copy()
    for i, j in extra.items():
        b[i] = j
    return dataclasses.replace(u, bin=b)
