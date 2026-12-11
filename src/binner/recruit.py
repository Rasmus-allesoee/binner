"""Recruitment after selection: fusion of split genomes and likelihood recruitment (E062).

Purpose. v0's selected bins miss parts of their genomes. E062 measured three kinds on the
dev sites: pieces of a genome that the Leiden grid clustered apart from its bin (another
pool candidate), unbinned eligible contigs, and contigs below v0's length floor. This step
adds them to the selected bins of their sample, truth-free. It never moves or removes a
binned contig.

Method.
1. *Components*, per sample: every selected bin, plus background components. These are
   the pool's non-selected candidates (at least `background_min_bp`), taken greedily by
   DAS Tool's score (then size) when at most `background_max_owned` of their bp is
   already in a bin or an earlier background component, trimmed to their free contigs.
   They stand for the genomes v0 saw but did not select (strains, mixtures, fragments),
   so a contig can be explained by "none of the bins".
2. *Fusion* (`fusion` not "off"): each background component joins the bin closest in
   plain depth (shape: the abundance-weighted RMS of the per-sample log ratio around its
   mean; scale: that mean), among the bins whose shape is at most `fusion_max_shape`,
   whose 4-mer Jensen-Shannon divergence is at most `fusion_max_jsd`, and whose marker
   families pass `fusion` ("d0": none shared; "d1": at most one; "das": DAS Tool's score
   of bin plus component at least the bin's; "d1das": both).
   "union" (E063, strain-aware): fusion by recruitment first. Each background
   component's members are scored by the genome models of step 3 (fitted before fusion)
   with the component itself removed. The bin that is the best component for at least
   `fusion_min_share` of its bp takes it, if they share at most `fusion_max_shared`
   marker families. Then the "d0" pairs above, for the components left, if their
   per-assembly EM depth shape is at most `fusion_max_shape_asm` too (strains differ
   there while their plain depth agrees). Fusion by recruitment is relative: it needs
   the sample's other genomes as competing components. A genome that only the component
   itself represents goes to the bin that explains most of its bp, if one does.
3. *A genome model per component*, after fusion:
   - depth: a contig's reads per column (depth x length / 150) are negative binomial
     around s x the component's bp-weighted mean depth x length / 150 (+ 0.05 stray
     reads). The contig's log scale log s ~ N(-bias / length, v_o) is profiled by Fisher
     scoring and Laplace-corrected. The NB size per column kind (the first half of the
     columns are plain, the second half per-assembly EM, the `sam` layout), v_o and the
     length bias are fitted on the bins' own members, robustly;
   - composition: `tau` x the multinomial log-likelihood of the contig's 4-mer counts
     under the component's 4-mer frequencies.
   Each contig is scored exactly against a shortlist of its sample's components (the 8
   nearest in log depth and the 4 best by composition).
4. *Calibration, leave one bin out.* Bins' members, and two sub-fragments per member
   (500-2,500 bp, 4-mers from the sequence, depth simulated from the parent at the
   fragment's length), are scored with their own bin removed. What another bin would
   accept is a false accept, as for a genome without a bin. Per length band, the margin
   m is the smallest whose bp-weighted false-accept rate is at most `alpha`.
5. *Decision.* An unbinned contig of at least `min_length` joins its best component if
   that is a selected bin, its margin over the runner-up is at least m(band), its depth
   deviance is below the chi-square 1 - `alpha_t` quantile and, if it carries markers, it
   shares no marker family with the bin.
   With `alpha_composition` > 0 (E063), it must also be typical of the bin's 4-mers: its
   G statistic against the bin's frequencies within the 1 - `alpha_composition` quantile
   of the bins' own members and fragments at its length band. The calibration of step 4
   applies the same gate, so the margins are set with it.

Inputs (`recruit`): per contig of the recruitment universe (the eligible contigs first,
in the pipeline's order, then the shorter ones): sequence, length, sample code, depth row;
the selected bins (eligible contig indices), the candidate pool (eligible indices) and
the marker table (eligible contigs x families). Outputs: a `Recruits` with each added
contig's bin (an index into the given bins), how it was added (fused or recruited), and
statistics for run.json.
"""

from __future__ import annotations

import time
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy import sparse, stats

from binner.features import kmer_count_matrix

READ_LENGTH = 150.0
BAND_EDGES = (750, 1000, 1500, 2500, 5000)  # length bands for the margins
FUSION_RULES = ("off", "d0", "d1", "das", "d1das", "union")
DEPTH_COLUMNS = ("both", "plain", "asm")
RECRUITERS = ("likelihood", "learned")


@dataclass(frozen=True)
class RecruitParams:
    min_length: int = 500
    alpha: float = 0.02
    alpha_t: float = 0.01
    tau: float = 0.25
    depth_columns: str = "both"
    fusion: str = "d0"
    fusion_max_shape: float = 0.5
    fusion_max_jsd: float = 0.002
    background_min_bp: int = 50_000
    background_max_owned: float = 0.1
    fusion_min_share: float = 0.7  # "union": share of q's bp whose best other component is B
    fusion_max_shared: int = 2  # "union": marker families q may share with B
    fusion_max_shape_asm: float = 0.3  # "union": EM-depth shape limit for "d0" pairs
    alpha_composition: float = 0.0  # 4-mer typicality gate (E063); 0 is off
    recruiter: str = "likelihood"  # or "learned" (binner.learned, E063)
    learned_alpha: float = 0.02  # the learned recruiter's false-accept rate per length band
    seed: int = 0

    def __post_init__(self) -> None:
        if self.min_length < 4 or not 0 < self.alpha < 1 or not 0 < self.alpha_t < 1:
            raise ValueError("min_length >= 4, alpha and alpha_t in (0, 1)")
        if self.tau < 0 or self.fusion_max_shape < 0 or self.fusion_max_jsd < 0:
            raise ValueError("tau and the fusion limits must be non-negative")
        if self.fusion not in FUSION_RULES:
            raise ValueError(f"fusion must be one of {FUSION_RULES}, not {self.fusion!r}")
        if self.depth_columns not in DEPTH_COLUMNS:
            raise ValueError(f"depth_columns must be one of {DEPTH_COLUMNS}")
        if not 0 < self.fusion_min_share <= 1 or self.fusion_max_shared < 0:
            raise ValueError("fusion_min_share in (0, 1] and fusion_max_shared >= 0")
        if self.fusion_max_shape_asm < 0 or not 0 <= self.alpha_composition < 1:
            raise ValueError("fusion_max_shape_asm >= 0 and alpha_composition in [0, 1)")
        if self.recruiter not in RECRUITERS or not 0 < self.learned_alpha < 1:
            raise ValueError(f"recruiter must be one of {RECRUITERS}; learned_alpha in (0, 1)")
        if self.recruiter == "learned" and self.alpha_composition > 0:
            raise ValueError("the 4-mer gate (alpha_composition) is the likelihood recruiter's")


@dataclass
class Universe:
    """The contigs recruitment sees; rows < n_eligible are the pipeline's contigs."""

    lengths: np.ndarray
    samples: np.ndarray
    kmer4: np.ndarray  # (n, 136) float32 counts
    depth: np.ndarray  # (n, d) float64
    bin: np.ndarray  # bin index per row, -1 unbinned
    n_eligible: int


@dataclass
class Components:
    sample: np.ndarray
    is_bin: np.ndarray
    bin_index: np.ndarray  # the given bin's index, -1 for background
    members: list
    logp: np.ndarray  # (K, 136) log 4-mer frequencies
    abund: np.ndarray  # (K, d) bp-weighted mean depth
    families: np.ndarray  # (K, families) marker copy counts


@dataclass
class Noise:
    size: np.ndarray  # NB size per column
    v_o: float
    bias: float
    weight: np.ndarray  # per column, 0 drops it
    delta: float = 0.05


@dataclass
class Recruits:
    bin_of: dict  # row -> bin index
    kind: dict  # row -> "fused" | "recruited"
    stats: dict


# --- components ------------------------------------------------------------------------------


def _das_score(fc: np.ndarray) -> float:
    present = fc > 0
    unique = int(present.sum())
    if unique == 0:
        return -np.inf
    n = len(fc)
    return unique / n - 0.6 * int((fc > 1).sum()) / unique - 0.5 * int((fc[present] - 1).sum()) / n


def _summaries(u: Universe, members: list, markers: sparse.csr_matrix):
    k = len(members)
    logp = np.zeros((k, u.kmer4.shape[1]))
    abund = np.zeros((k, u.depth.shape[1]))
    families = np.zeros((k, markers.shape[1]), dtype=np.int64)
    for j, m in enumerate(members):
        c = u.kmer4[m].sum(axis=0, dtype=np.float64) + 1.0
        logp[j] = np.log(c / c.sum())
        w = u.lengths[m].astype(np.float64)
        abund[j] = (u.depth[m] * w[:, None]).sum(axis=0) / w.sum()
        el = m[m < u.n_eligible]
        if len(el):
            families[j] = np.asarray(markers[el].sum(axis=0)).ravel()
    return logp, abund, families


def components(u: Universe, pool: Sequence[tuple[str, np.ndarray]], markers: sparse.csr_matrix,
               n_bins: int, p: RecruitParams) -> Components:  # fmt: skip
    """The selected bins (in order) and the background components, per sample."""
    owned = u.bin >= 0
    sample, is_bin, bin_index, members = [], [], [], []
    for b in range(n_bins):
        m = np.flatnonzero(u.bin == b)
        sample.append(int(u.samples[m[0]]))
        is_bin.append(True)
        bin_index.append(b)
        members.append(m)
    scored = []
    for name, m in pool:
        m = np.asarray(m, dtype=np.int64)
        if u.lengths[m].sum() < p.background_min_bp:
            continue
        fc = np.asarray(markers[m].sum(axis=0)).ravel()
        scored.append((-_das_score(fc), -int(u.lengths[m].sum()), name, m))
    scored.sort(key=lambda t: t[:3])
    for _, _, _, m in scored:
        bp = u.lengths[m]
        own = owned[m]
        if (
            bp[own].sum() > p.background_max_owned * bp.sum()
            or bp[~own].sum() < p.background_min_bp
        ):
            continue
        free = m[~own]
        owned[free] = True
        sample.append(int(u.samples[free[0]]))
        is_bin.append(False)
        bin_index.append(-1)
        members.append(free)
    logp, abund, families = _summaries(u, members, markers)
    return Components(
        np.array(sample, dtype=np.int64),
        np.array(is_bin, dtype=bool),
        np.array(bin_index, dtype=np.int64),
        members,
        logp,
        abund,
        families,
    )


# --- fusion ----------------------------------------------------------------------------------


def _jsd(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    mix = 0.5 * (p + q)
    return 0.5 * ((p * np.log(p / mix)).sum(axis=-1) + (q * np.log(q / mix)).sum(axis=-1))


def _shape(comp: Components, q: int, bins: np.ndarray, cols: slice, eps: float = 0.05):
    """(shape, scale) of component q against each of `bins` over depth columns `cols`: the
    abundance-weighted RMS of the per-sample log ratio around its mean, and that mean."""
    aq, ab = comp.abund[q, cols] + eps, comp.abund[bins, cols] + eps
    lr = np.log(aq[None, :] / ab)
    w = np.sqrt(aq[None, :] * ab)
    t = (w * lr).sum(axis=1) / w.sum(axis=1)
    return np.sqrt((w * (lr - t[:, None]) ** 2).sum(axis=1) / w.sum(axis=1)), t


def fuse(comp: Components, p: RecruitParams) -> dict:
    """{background component: bin component} for the components that join a bin, by the
    depth-shape, 4-mer and marker tests ("union" mode uses `fuse_union`)."""
    if p.fusion == "off":
        return {}
    rule = "d0" if p.fusion == "union" else p.fusion
    half = comp.abund.shape[1] // 2
    freq = np.exp(comp.logp)
    out = {}
    for s in np.unique(comp.sample):
        bins = np.flatnonzero(comp.is_bin & (comp.sample == s))
        if not len(bins):
            continue
        for q in np.flatnonzero(~comp.is_bin & (comp.sample == s)):
            shape, t = _shape(comp, q, bins, slice(0, half))
            ok = (shape <= p.fusion_max_shape) & (
                _jsd(freq[bins], freq[q][None, :]) <= p.fusion_max_jsd
            )
            dup = ((comp.families[bins] > 0) & (comp.families[q] > 0)).sum(axis=1)
            if rule == "d0":
                ok &= dup == 0
            elif rule in ("d1", "d1das"):
                ok &= dup <= 1
            if rule in ("das", "d1das"):
                merged = [_das_score(comp.families[b] + comp.families[q]) for b in bins]
                ok &= np.array(merged) >= np.array([_das_score(comp.families[b]) for b in bins])
            if ok.any():
                good = np.flatnonzero(ok)
                out[int(q)] = int(bins[good[np.argmin((shape + np.abs(t))[good])]])
    return out


def fuse_union(u: Universe, comp: Components, noise: Noise, p: RecruitParams) -> dict:
    """Strain-aware fusion (E063): fusion by recruitment, plus `fuse`'s "d0" pairs whose
    per-assembly EM depth agrees.

    1. Each background component q's members are scored against the sample's other
       components (q removed). j*, the bin that is the best component for the largest
       share of q's bp, takes q if that share is at least `fusion_min_share` and q shares
       at most `fusion_max_shared` marker families with it. All depth columns count, so a
       strain whose EM depth differs is explained by another component.
    2. For the components step 1 leaves alone, `fuse`'s "d0" pairs whose EM-column shape is
       at most `fusion_max_shape_asm`.
    """
    out = {}
    for s in np.unique(comp.sample):
        bgs = np.flatnonzero(~comp.is_bin & (comp.sample == s))
        if not len(bgs):
            continue
        rows = np.concatenate([comp.members[k] for k in bgs])
        excl = np.concatenate([np.full(len(comp.members[k]), k) for k in bgs])
        sc = score_sample(u, s, rows, comp, noise, p.tau, exclude=excl)
        bp = u.lengths[rows].astype(np.float64)
        isbin = (sc["best"] >= 0) & comp.is_bin[np.maximum(sc["best"], 0)]
        for k in bgs:
            sel = excl == k
            good = sel & isbin
            if not good.any():
                continue
            js, inv = np.unique(sc["best"][good], return_inverse=True)
            share = np.bincount(inv, weights=bp[good]) / bp[sel].sum()
            j = int(js[np.argmax(share)])
            shared = int(((comp.families[j] > 0) & (comp.families[k] > 0)).sum())
            if share.max() >= p.fusion_min_share and shared <= p.fusion_max_shared:
                out[int(k)] = j
    half = comp.abund.shape[1] // 2
    for q, j in fuse(comp, p).items():
        if q not in out:
            shape, _ = _shape(comp, q, np.array([j]), slice(half, None))
            if shape[0] <= p.fusion_max_shape_asm:
                out[q] = j
    return out


# --- the genome models --------------------------------------------------------------------


def column_weights(d: int, kind: str) -> np.ndarray:
    w = np.ones(d)
    if kind == "plain":
        w[d // 2 :] = 0.0
    elif kind == "asm":
        w[: d // 2] = 0.0
    return w


def _robust_var(x: np.ndarray) -> float:
    return float((1.4826 * np.median(np.abs(x - np.median(x)))) ** 2)


def reads(u: Universe, rows: np.ndarray) -> np.ndarray:
    return u.depth[rows] * (u.lengths[rows, None] / READ_LENGTH)


def fit_noise(u: Universe, comp: Components, weight: np.ndarray, seed: int = 0) -> Noise:
    """NB sizes (per column kind), v_o and the length bias, from the bins' own members."""
    d = u.depth.shape[1]
    rows = np.concatenate([comp.members[j] for j in np.flatnonzero(comp.is_bin)])
    ks = np.concatenate([np.full(len(comp.members[j]), j) for j in np.flatnonzero(comp.is_bin)])
    if len(rows) > 200_000:
        pick = np.random.default_rng(seed).choice(len(rows), 200_000, replace=False)
        rows, ks = rows[pick], ks[pick]
    length = u.lengths[rows].astype(np.float64)
    n = reads(u, rows)
    m = comp.abund[ks] * (length[:, None] / READ_LENGTH)
    w = weight > 0
    tot_n, tot_m = n[:, w].sum(axis=1), m[:, w].sum(axis=1)
    ok = (tot_n >= 20) & (tot_m > 0)
    t = np.log(tot_n[ok] / tot_m[ok])
    long_ = ok & (length >= 5000)
    v_o = 1e-4
    if long_.sum() >= 20:
        v_o = max(
            _robust_var(np.log(tot_n[long_] / tot_m[long_])) - float(np.median(1.0 / tot_n[long_])),
            1e-4,
        )
    xs, ys = [], []
    for a, b in ((1000, 1500), (1500, 2500), (2500, 5000), (5000, 20000)):
        sel = (length[ok] >= a) & (length[ok] < b)
        if sel.sum() > 100:
            xs.append(float(np.median(1.0 / length[ok][sel])))
            ys.append(float(np.median(t[sel])))
    xs, ys = np.array(xs), np.array(ys)
    bias = float(max(-(xs @ ys) / (xs @ xs), 0.0)) if len(xs) else 0.0
    size = np.full(d, 50.0)
    scale = np.maximum(tot_n, 1e-9) / np.maximum(tot_m, 1e-9)
    half = d // 2
    for cols in (slice(0, half), slice(half, d)):
        mu = (m[:, cols] * scale[:, None]).ravel()
        nn = n[:, cols].ravel()
        sel = (mu >= 50) & (nn > 0) & np.repeat(ok, cols.stop - cols.start)
        if sel.sum() >= 500:
            excess = _robust_var(np.log(nn[sel] / mu[sel])) - float(np.median(1.0 / mu[sel]))
            size[cols] = 1.0 / max(excess, 1e-3)
    return Noise(size, v_o, bias, weight.astype(np.float64))


def _nb_terms(n, mu, r):
    ll = r * np.log(r / (r + mu)) + n * np.log(mu / (r + mu))
    with np.errstate(divide="ignore", invalid="ignore"):
        dev = 2.0 * (np.where(n > 0, n * np.log(np.where(n > 0, n, 1.0) / mu), 0.0)
                     - (n + r) * np.log((n + r) / (mu + r)))  # fmt: skip
    return ll, dev


def loglik(u: Universe, rows: np.ndarray, comp: Components, cand: np.ndarray, noise: Noise,
           tau: float, iterations: int = 4):  # fmt: skip
    """(log-likelihood, depth deviance), each (len(rows), k), for per-row candidates `cand`."""
    length = u.lengths[rows].astype(np.float64)
    n = reads(u, rows)[:, None, :]
    m = comp.abund[cand] * (length[:, None, None] / READ_LENGTH)
    r, w, delta = noise.size, noise.weight, noise.delta
    prior = -noise.bias / length[:, None]
    t = np.clip(np.log(((w * n).sum(axis=2) + 0.5) / ((w * m).sum(axis=2) + 0.5)), -8.0, 8.0)
    with np.errstate(over="ignore", invalid="ignore"):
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
    ll_tnf = tau * np.einsum("qj,qkj->qk", u.kmer4[rows], comp.logp[cand])
    return ll_dep + ll_tnf, stat


def _shortlist(u: Universe, rows, comp: Components, cand, noise: Noise, excl_local,
               k_depth: int = 8, k_comp: int = 4) -> np.ndarray:  # fmt: skip
    """Local indices into `cand` worth exact scoring, (len(rows), k), per row: the k_depth
    nearest in log depth and the k_comp best by composition, then the nearest by depth.
    excl_local[i] (a local index, -1 for none) is never listed for row i."""
    k_all = len(cand)
    w = noise.weight
    x = np.log(u.depth[rows] + 0.1)
    y = np.log(comp.abund[cand] + 0.1)
    dist = (w * x * x).sum(axis=1)[:, None] + (w * y * y).sum(axis=1)[None, :] - 2 * (x * w) @ y.T
    cmp = u.kmer4[rows] @ comp.logp[cand].T
    has = np.flatnonzero(excl_local >= 0)
    dist[has, excl_local[has]] = np.inf
    cmp[has, excl_local[has]] = -np.inf
    pick = np.zeros(dist.shape, dtype=bool)
    kd, kc = min(k_depth, k_all), min(k_comp, k_all)
    np.put_along_axis(pick, np.argpartition(dist, kd - 1, axis=1)[:, :kd], True, axis=1)
    np.put_along_axis(pick, np.argpartition(-cmp, kc - 1, axis=1)[:, :kc], True, axis=1)
    pick[has, excl_local[has]] = False
    key = np.where(pick, -np.inf, dist)
    key[has, excl_local[has]] = np.inf
    k = min(k_depth + k_comp, k_all - (1 if len(has) else 0))
    if k < 1:
        return np.zeros((len(rows), 0), dtype=np.int64)
    return np.argpartition(key, k - 1, axis=1)[:, :k]


def score_sample(u: Universe, s: int, rows: np.ndarray, comp: Components, noise: Noise, tau: float,
                 exclude: np.ndarray | None = None, chunk: int = 4000,
                 allowed: np.ndarray | None = None) -> dict:  # fmt: skip
    """Best component, margin over the runner-up and depth deviance for rows of sample s.
    exclude[i] (a component index, -1 for none) is removed from row i's competitors, and
    only components with `allowed` (a boolean per component, if given) compete."""
    cand = np.flatnonzero((comp.sample == s) & (True if allowed is None else allowed))
    out = {"best": np.full(len(rows), -1, dtype=np.int64), "margin": np.full(len(rows), np.nan),
           "deviance": np.full(len(rows), np.nan)}  # fmt: skip
    if len(cand) == 0:
        return out
    if exclude is None:
        exclude = np.full(len(rows), -1, dtype=np.int64)
    local_of = np.full(len(comp.sample), -1, dtype=np.int64)
    local_of[cand] = np.arange(len(cand))
    for a in range(0, len(rows), chunk):
        rr = rows[a : a + chunk]
        ex = exclude[a : a + chunk]
        ex_local = np.where(ex >= 0, local_of[np.maximum(ex, 0)], -1)
        local = _shortlist(u, rr, comp, cand, noise, ex_local)
        if local.shape[1] == 0:
            continue
        c2 = cand[local]
        ll, dev = loglik(u, rr, comp, c2, noise, tau)
        ll[(c2 == ex[:, None]) & (ex[:, None] >= 0)] = -np.inf
        idx = np.arange(len(rr))
        if ll.shape[1] == 1:
            best = np.zeros(len(rr), dtype=np.int64)
            margin = np.full(len(rr), np.inf)
        else:
            top2 = np.argpartition(-ll, 1, axis=1)[:, :2]
            v2 = np.take_along_axis(ll, top2, axis=1)
            best = top2[idx, np.argmax(v2, axis=1)]
            margin = v2.max(axis=1) - v2.min(axis=1)
        out["best"][a : a + chunk] = c2[idx, best]
        out["margin"][a : a + chunk] = margin
        out["deviance"][a : a + chunk] = dev[idx, best]
    return out


def band_of(lengths: np.ndarray) -> np.ndarray:
    return np.searchsorted(np.array(BAND_EDGES), lengths, side="right")


# --- calibration -----------------------------------------------------------------------------


def fragments(u: Universe, seqs: Sequence[str], comp: Components, noise: Noise, min_length: int,
              per_contig: int = 2, seed: int = 0) -> Universe:  # fmt: skip
    """`u` with sub-fragments of the bins' members appended (bin = the parent's)."""
    rng = np.random.default_rng(seed)
    parents = np.repeat(np.flatnonzero(u.bin >= 0), per_contig)
    parents = parents[u.lengths[parents] > min_length]
    if not len(parents):
        return u
    lmax = np.minimum(2500, u.lengths[parents] - 1)
    length = np.exp(rng.uniform(np.log(min_length), np.log(lmax))).astype(np.int64)
    start = (rng.uniform(0, 1, len(parents)) * (u.lengths[parents] - length + 1)).astype(np.int64)
    pieces = [seqs[p][s : s + n] for p, s, n in zip(parents, start, length, strict=True)]
    kmer4 = kmer_count_matrix(pieces, 4).astype(np.float32)
    lf = length.astype(np.float64)
    o = rng.normal(-noise.bias / lf, np.sqrt(noise.v_o))
    mean = u.depth[parents] * (lf[:, None] / READ_LENGTH) * np.exp(o)[:, None]
    lam = rng.gamma(shape=noise.size[None, :], scale=np.maximum(mean, 1e-12) / noise.size[None, :])
    depth = rng.poisson(lam) * (READ_LENGTH / lf[:, None])
    return Universe(
        np.concatenate([u.lengths, length]),
        np.concatenate([u.samples, u.samples[parents]]),
        np.vstack([u.kmer4, kmer4]),
        np.vstack([u.depth, depth]),
        np.concatenate([u.bin, u.bin[parents]]),
        u.n_eligible,
    )


def _margin_for(margin, ok, bp, alpha: float) -> float:
    """Smallest m with sum(bp[ok & margin >= m]) / sum(bp) <= alpha."""
    order = np.argsort(margin[ok])[::-1]
    cand, w = margin[ok][order], bp[ok][order]
    over = np.flatnonzero(np.cumsum(w) / bp.sum() > alpha)
    return 0.0 if not len(over) else float(np.nextafter(cand[over[0]], np.inf))


def composition_g(u: Universe, rows: np.ndarray, comps: np.ndarray, comp: Components,
                  chunk: int = 50_000) -> np.ndarray:  # fmt: skip
    """The 4-mer G statistic of each row against its component's frequencies:
    2 sum_k n_k log(n_k / (N p_k)). A large value means the contig's 4-mers are atypical."""
    out = np.zeros(len(rows))
    for a in range(0, len(rows), chunk):
        n = u.kmer4[rows[a : a + chunk]].astype(np.float64)
        tot = n.sum(axis=1, keepdims=True)
        lp = comp.logp[np.maximum(comps[a : a + chunk], 0)]
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(n > 0, n * (np.log(np.where(n > 0, n, 1.0)) - np.log(tot) - lp), 0.0)
        out[a : a + chunk] = 2.0 * t.sum(axis=1)
    return out


def composition_limits(u: Universe, comp: Components, p: RecruitParams,
                       max_rows: int = 60_000) -> dict:  # fmt: skip
    """Per length band, the 1 - `alpha_composition` quantile of the bins' own members' and
    fragments' G against their own bin: how atypical a member may look."""
    rng = np.random.default_rng(p.seed + 7)
    mem = np.flatnonzero(u.bin >= 0)
    band = band_of(u.lengths[mem])
    out = {}
    for b in np.unique(band):
        idx = mem[band == b]
        if len(idx) > max_rows:
            idx = rng.choice(idx, max_rows, replace=False)
        g = composition_g(u, idx, u.bin[idx], comp)  # bins are components 0..n_bins - 1
        out[int(b)] = float(np.quantile(g, 1 - p.alpha_composition))
    return out


def _typical(u: Universe, rows, comps, comp: Components, limits: dict | None) -> np.ndarray:
    if limits is None:
        return np.ones(len(rows), dtype=bool)
    lim = np.array([limits.get(int(b), np.inf) for b in band_of(u.lengths[rows])])
    return composition_g(u, rows, comps, comp) <= lim


def calibrate(u: Universe, comp: Components, noise: Noise, p: RecruitParams,
              max_rows: int = 60_000, limits: dict | None = None) -> dict:  # fmt: skip
    """Leave-one-bin-out margins per length band (rows: members and fragments). With 4-mer
    `limits`, a row another bin explains counts as a false accept only if it is typical of
    that bin's 4-mers too (the decision's gate)."""
    rng = np.random.default_rng(p.seed)
    mem = np.flatnonzero(u.bin >= 0)
    band_all = band_of(u.lengths[mem])
    keep = []
    for b in np.unique(band_all):
        idx = mem[band_all == b]
        keep.append(
            np.sort(rng.choice(idx, max_rows, replace=False)) if len(idx) > max_rows else idx
        )
    mem = np.sort(np.concatenate(keep)) if keep else mem
    chi = stats.chi2.ppf(1 - p.alpha_t, df=float(noise.weight.sum()))
    margins_all, ok_all, bp_all, band = [], [], [], []
    for s in np.unique(u.samples[mem]):
        rs = mem[u.samples[mem] == s]
        sc = score_sample(u, s, rs, comp, noise, p.tau, exclude=u.bin[rs])  # bins come first
        best = np.maximum(sc["best"], 0)
        margins_all.append(sc["margin"])
        ok_all.append((sc["best"] >= 0) & comp.is_bin[best] & (sc["deviance"] <= chi)
                      & _typical(u, rs, sc["best"], comp, limits))  # fmt: skip
        bp_all.append(u.lengths[rs].astype(np.float64))
        band.append(band_of(u.lengths[rs]))
    if not margins_all:
        return {}
    margins_all, ok_all = np.concatenate(margins_all), np.concatenate(ok_all)
    bp_all, band = np.concatenate(bp_all), np.concatenate(band)
    margins = {}
    for b in range(len(BAND_EDGES) + 1):
        m = band == b
        if m.sum() >= 200:
            margins[b] = _margin_for(margins_all[m], ok_all[m], bp_all[m], p.alpha)
    if margins:
        measured = sorted(margins)
        for b in range(len(BAND_EDGES) + 1):
            if b not in margins:
                margins[b] = margins[min(measured, key=lambda x: (abs(x - b), -x))]
    return margins


# --- the step ------------------------------------------------------------------------------


def recruit(
    seqs: Sequence[str],
    lengths: np.ndarray,
    samples: np.ndarray,
    depth: np.ndarray,
    n_eligible: int,
    bins: Sequence[np.ndarray],
    pool: Sequence[tuple[str, np.ndarray]],
    markers: sparse.csr_matrix,
    params: RecruitParams | None = None,
) -> Recruits:
    """Fuse and recruit (module docstring). Rows >= n_eligible are below v0's floor."""
    p = params or RecruitParams()
    t0 = time.perf_counter()
    n = len(lengths)
    bin_of = np.full(n, -1, dtype=np.int64)
    for b, m in enumerate(bins):
        bin_of[np.asarray(m, dtype=np.int64)] = b
    kmer4 = kmer_count_matrix(seqs, 4).astype(np.float32)
    u = Universe(np.asarray(lengths, dtype=np.int64), np.asarray(samples, dtype=np.int64), kmer4,
                 np.asarray(depth, dtype=np.float64), bin_of, n_eligible)  # fmt: skip
    stats_ = {"universe_contigs": n, "below_floor": n - n_eligible}
    out_bin, kind = {}, {}
    if not len(bins):
        return Recruits(out_bin, kind, stats_ | {"bins": 0})
    comp = components(u, pool, markers, len(bins), p)
    stats_["background_components"] = int((~comp.is_bin).sum())
    weights = column_weights(u.depth.shape[1], p.depth_columns)
    if p.fusion == "union":
        fused = fuse_union(u, comp, fit_noise(u, comp, weights, p.seed), p)
    else:
        fused = fuse(comp, p)
    for q, j in fused.items():
        for row in comp.members[q]:
            out_bin[int(row)] = int(comp.bin_index[j])
            kind[int(row)] = "fused"
            u.bin[row] = comp.bin_index[j]
    stats_["fused_components"] = len(fused)
    if fused:
        comp = components(u, pool, markers, len(bins), p)
    noise = fit_noise(u, comp, weights, p.seed)
    stats_["noise"] = {"nb_size_plain": round(float(noise.size[0]), 1),
                       "nb_size_asm": round(float(noise.size[-1]), 1),
                       "v_o": round(noise.v_o, 5), "bias": round(noise.bias, 1)}  # fmt: skip
    chi = stats.chi2.ppf(1 - p.alpha_t, df=float(noise.weight.sum()))
    rows = np.flatnonzero((u.bin < 0) & (u.lengths >= p.min_length))
    if p.recruiter == "learned":
        from binner.learned import decide

        added, extra = decide(u, seqs, comp, noise, p, markers, float(chi), rows)
        for i, b in added.items():
            out_bin[i] = b
            kind[i] = "recruited"
        stats_ |= extra
        return _finish(u, out_bin, kind, stats_, n_eligible, t0)
    ua = fragments(u, seqs, comp, noise, p.min_length, seed=p.seed)
    limits = composition_limits(ua, comp, p) if p.alpha_composition > 0 else None
    margins = calibrate(ua, comp, noise, p, limits=limits)
    stats_["margins"] = {str(b): round(m, 3) for b, m in sorted(margins.items())}
    if limits is not None:
        stats_["composition_limits"] = {str(b): round(x, 1) for b, x in sorted(limits.items())}
    for s in np.unique(u.samples[rows]):
        rs = rows[u.samples[rows] == s]
        sc = score_sample(u, s, rs, comp, noise, p.tau)
        band = band_of(u.lengths[rs])
        need = np.array([margins.get(int(b), np.inf) for b in band])
        best = np.maximum(sc["best"], 0)
        ok = (
            (sc["best"] >= 0) & comp.is_bin[best] & (sc["margin"] >= need) & (sc["deviance"] <= chi)
        )
        ok &= _typical(u, rs, sc["best"], comp, limits)
        for i, j in zip(rs[ok], best[ok], strict=True):
            if i < u.n_eligible:
                fam = markers.indices[markers.indptr[i] : markers.indptr[i + 1]]
                if (comp.families[j][fam] > 0).any():
                    continue
            out_bin[int(i)] = int(comp.bin_index[j])
            kind[int(i)] = "recruited"
    return _finish(u, out_bin, kind, stats_, n_eligible, t0)


def _finish(u: Universe, out_bin: dict, kind: dict, stats_: dict, n_eligible: int,
            t0: float) -> Recruits:  # fmt: skip
    by_kind = {k: [r for r, v in kind.items() if v == k] for k in ("fused", "recruited")}
    for k, rws in by_kind.items():
        stats_[f"{k}_contigs"] = len(rws)
        stats_[f"{k}_bp"] = int(u.lengths[rws].sum()) if rws else 0
    stats_["recruited_below_floor"] = sum(1 for r in by_kind["recruited"] if r >= n_eligible)
    stats_["seconds"] = round(time.perf_counter() - t0, 1)
    return Recruits(out_bin, kind, stats_)
