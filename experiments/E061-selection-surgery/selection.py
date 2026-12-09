"""E061: selection variants (the note's S1-S3), truth-free.

`ranked_dastool` is `binner.select.dastool` (DAS Tool's trim-and-rescore cherry pick)
with one change: the order in which bins are picked comes from a `rank` function of a
bin's marker quality, DAS Tool score, N50 and size (smaller keys first). With `rank=None`
it is DAS Tool itself, as configured (checked equal to `binner.select.dastool` on the
logged pools before any variant is scored). The stopping rule and the emission threshold
stay DAS Tool's: they read the DAS Tool score, whatever the order.

- `nc_first` (S1): bins whose marker estimates meet the NC thresholds (completeness >=
  90%, contamination <= 5%) first, each group in DAS Tool's order.
- `nc_first_by_size` (S3): the same, but the estimated-NC bins larger first.
- `global_nc` (S2): per sample, an integer program (HiGHS) picks the disjoint set of
  estimated-NC candidates with the most members (ties by DAS Tool score); DAS Tool then
  picks from the rest, trimmed of the chosen contigs. Its first run put the tie-break in
  the objective as 1e-3 x score, below HiGHS's default relative gap (1e-4), so the
  tie-break was not enforced (`lexicographic=False` keeps that run reproducible).
  `lexicographic=True` (S2b) solves in three stages: the most candidates, then the
  largest total DAS Tool score, then the third key (DAS Tool's: the largest total size).
- `Misfit` (S4, S5): a candidate's misfit in v0's kNN graph (k = 100, every edge,
  weight exp(-d / the sample's median d), as the Leiden grid at bandwidth 1). A member
  misfits when less than half its edge weight stays in the candidate, an outsider when
  more than half its edge weight goes into it; misfit = bp of both, over the
  candidate's bp. A version that misses its genome's own contigs has misfit outsiders;
  a version carrying another genome's contigs has misfit members.
- S4: DAS Tool, but exact score ties go to the lower misfit (then size, then N50).
- S5: S2b with the lowest total misfit as the third key.
"""

from __future__ import annotations

import heapq
from collections.abc import Callable, Sequence

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from binner.select import DasToolParams, Quality, Selected, dastool, dastool_score, n50, quality

NC_COMPLETENESS, NC_CONTAMINATION = 90.0, 5.0

Rank = Callable[[Quality, float, int, int], tuple]


def estimated_nc(q: Quality) -> bool:
    return q.completeness >= NC_COMPLETENESS and q.contamination <= NC_CONTAMINATION


def dastool_rank(p: DasToolParams) -> Rank:
    size_first = p.tie_break == "size"

    def rank(q, score, bin_n50, size):
        return (-score, -size, -bin_n50) if size_first else (-score, -bin_n50, -size)

    return rank


def nc_first(p: DasToolParams) -> Rank:
    base = dastool_rank(p)

    def rank(q, score, bin_n50, size):
        return (0 if estimated_nc(q) else 1, *base(q, score, bin_n50, size))

    return rank


def nc_first_by_size(p: DasToolParams) -> Rank:
    base = dastool_rank(p)

    def rank(q, score, bin_n50, size):
        if estimated_nc(q):
            return (0, -size, -score, -bin_n50)
        return (1, *base(q, score, bin_n50, size))

    return rank


def ranked_dastool(
    candidates: Sequence[tuple[str, np.ndarray]],
    counts: sparse.csr_matrix,
    lengths: np.ndarray,
    params: DasToolParams | None = None,
    rank: Callable[[DasToolParams], Rank] | None = None,
    tie: Callable[[np.ndarray], float] | None = None,
) -> tuple[list[Selected], dict]:
    """DAS Tool's cherry pick with a pluggable pick order (see the module docstring).

    With `tie`, the live candidates that share the top's first rank key (DAS Tool's
    order: an exact score tie) go to the lowest `tie(members)` first.
    """
    p = params or DasToolParams()
    key = (rank or dastool_rank)(p)
    n_families = counts.shape[1]
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0
    seen: dict[bytes, str] = {}
    live: dict[str, set[int]] = {}
    for name, members in candidates:
        members = np.unique(np.asarray(members, dtype=np.int64))
        if members.size == 0 or not has_marker[members].any():
            continue
        k = members.tobytes()
        if k in seen:
            continue
        seen[k] = name
        live[name] = set(members.tolist())
    owners: dict[int, set[str]] = {}
    for name, members in live.items():
        for c in members:
            owners.setdefault(c, set()).add(name)
    names = list(live)
    rows = np.repeat(np.arange(len(names)), [len(live[n]) for n in names])
    cols = np.fromiter((c for n in names for c in live[n]), dtype=np.int64, count=len(rows))
    membership = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(names), counts.shape[0])
    )
    bin_counts = np.asarray((membership @ counts).todense(), dtype=np.int64)
    family_counts = {n: bin_counts[i] for i, n in enumerate(names)}
    del membership, bin_counts
    evals: dict[str, tuple[Quality, float, int, int]] = {}
    version: dict[str, int] = dict.fromkeys(names, 0)
    trimmed: set[str] = set()
    heap: list = []

    def rescore(name: str) -> None:
        version[name] += 1
        evals.pop(name, None)
        members = live.get(name)
        if not members:
            return
        q = quality(family_counts[name], n_families)
        if q.unique == 0:
            return
        ls = lengths[np.fromiter(members, dtype=np.int64, count=len(members))]
        e = (q, dastool_score(q, p), n50(ls), int(ls.sum()))
        evals[name] = e
        heapq.heappush(heap, (*key(*e), name, version[name]))

    for name in names:
        rescore(name)
    selected: list[Selected] = []
    post = 0
    tie_cost: dict[tuple[str, int], float] = {}

    def valid(entry) -> bool:
        return entry[-1] == version[entry[-2]] and entry[-2] in evals

    def cost(entry) -> float:
        k = (entry[-2], entry[-1])
        if k not in tie_cost:
            members = live[entry[-2]]
            tie_cost[k] = tie(np.fromiter(members, dtype=np.int64, count=len(members)))
        return tie_cost[k]

    while heap:
        item = heapq.heappop(heap)
        if not valid(item):
            continue
        if tie is not None:
            group = [item]
            while heap and heap[0][0] == item[0]:
                other = heapq.heappop(heap)
                if valid(other):
                    group.append(other)
            if len(group) > 1:
                best = min(group, key=lambda e: (cost(e), e))
                for e in group:
                    if e is not best:
                        heapq.heappush(heap, e)
                item = best
        name = item[-2]
        q, score, bin_n50, size = evals[name]
        if not (score > min(0.0, p.score_threshold) and post <= p.max_iter_post_threshold):
            if rank is None:
                break
            continue  # a custom order may put a low-scoring bin before higher ones
        members = live.pop(name)
        evals.pop(name)
        version[name] += 1
        if score >= p.score_threshold:
            contigs = np.array(sorted(members), dtype=np.int64)
            selected.append(Selected(name, contigs, q, score, bin_n50, size, name in trimmed))
        else:
            post += 1
        affected: set[str] = set()
        for c in members:
            affected |= owners.pop(c, set())
        affected.discard(name)
        for other in affected:
            removed = live[other] & members
            live[other] -= removed
            idx = np.fromiter(removed, dtype=np.int64, count=len(removed))
            family_counts[other] = (
                family_counts[other] - np.asarray(counts[idx].sum(axis=0)).ravel()
            )
            trimmed.add(other)
            if not live[other]:
                del live[other]
            rescore(other)
    return selected, {"selected": len(selected), "picks_below_threshold": post}


def _solve(c: np.ndarray, constraints: list) -> np.ndarray:
    result = milp(c=c, constraints=constraints, integrality=np.ones(len(c)),
                  bounds=Bounds(0, 1), options={"mip_rel_gap": 0.0})  # fmt: skip
    if not result.success:
        raise RuntimeError(result.message)
    return result.x > 0.5


def global_nc(
    candidates: Sequence[tuple[str, np.ndarray]],
    counts: sparse.csr_matrix,
    lengths: np.ndarray,
    params: DasToolParams | None = None,
    lexicographic: bool = False,
    third: Callable[[np.ndarray], float] | None = None,
) -> tuple[list[Selected], dict]:
    """S2 (S2b, S5): the most disjoint estimated-NC candidates (integer program), then
    DAS Tool on the trimmed rest. With `lexicographic`, exact stages (module docstring);
    `third(members)` is minimised in the last stage (default: minus the size)."""
    p = params or DasToolParams()
    n_families = counts.shape[1]
    seen, chosen_from = set(), []
    for name, members in candidates:
        members = np.unique(np.asarray(members, dtype=np.int64))
        k = members.tobytes()
        if members.size == 0 or k in seen:
            continue
        seen.add(k)
        q = quality(np.asarray(counts[members].sum(axis=0)).ravel(), n_families)
        if q.unique and estimated_nc(q):
            chosen_from.append((name, members, q, dastool_score(q, p)))
    picked: list[Selected] = []
    used = np.zeros(counts.shape[0], dtype=bool)
    if chosen_from:
        n = len(chosen_from)
        rows = np.concatenate([m for _, m, _, _ in chosen_from])
        cols = np.repeat(np.arange(n), [len(m) for _, m, _, _ in chosen_from])
        by_contig = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)),
                                      shape=(counts.shape[0], n))  # fmt: skip
        shared = np.asarray(by_contig.sum(axis=1)).ravel() > 1
        scores = np.array([s for _, _, _, s in chosen_from])
        constraints = []
        if shared.any():
            constraints.append(LinearConstraint(by_contig[shared], -np.inf, 1))
        if not lexicographic:
            objective = -(1.0 + 1e-3 * scores)  # most bins first, then DAS Tool score
            result = milp(c=objective, constraints=constraints, integrality=np.ones(n),
                          bounds=Bounds(0, 1))  # fmt: skip
            if not result.success:
                raise RuntimeError(result.message)
            x = result.x > 0.5
        else:
            ones = np.ones(n)
            most = int(_solve(-ones, constraints).sum())
            constraints.append(LinearConstraint(ones, most, np.inf))
            best = float(scores[_solve(-scores, constraints)].sum())
            constraints.append(LinearConstraint(scores, best - 1e-6, np.inf))
            if third is None:
                key = -np.array([lengths[m].sum() for _, m, _, _ in chosen_from]) / 1e6
            else:
                key = np.array([third(m) for _, m, _, _ in chosen_from])
            x = _solve(key, constraints)
        for i in np.flatnonzero(x):
            name, members, q, score = chosen_from[i]
            ls = lengths[members]
            picked.append(Selected(name, members, q, score, n50(ls), int(ls.sum()), False))
            used[members] = True
    rest = []
    for name, members in candidates:
        members = np.asarray(members, dtype=np.int64)
        keep = members[~used[members]]
        if keep.size:
            rest.append((name, keep))
    more, stats = dastool(rest, counts, lengths, p)
    return picked + more, {"global": len(picked), **stats}


class Misfit:
    """S4, S5: a candidate's misfit in v0's kNN graph (module docstring).

    `adjacency` holds the per-sample kNN graph's squared distances (symmetric), `scale`
    each contig's sample median of them.
    """

    def __init__(self, adjacency: sparse.csr_matrix, scale: np.ndarray, lengths: np.ndarray):
        a = adjacency.tocoo()
        w = np.exp(-a.data / scale[a.row])
        self.weights = sparse.csr_matrix((w, (a.row, a.col)), shape=a.shape)
        self.total = np.asarray(self.weights.sum(axis=1)).ravel()
        self.lengths = lengths.astype(np.float64)

    def __call__(self, members: np.ndarray) -> float:
        members = np.unique(np.asarray(members, dtype=np.int64))
        rows = self.weights[members].tocoo()
        if rows.nnz == 0:
            return 0.0
        cols, inverse = np.unique(rows.col, return_inverse=True)
        into = np.bincount(inverse, weights=rows.data)
        pos = np.searchsorted(members, cols)
        inside = (pos < len(members)) & (members[np.minimum(pos, len(members) - 1)] == cols)
        member_into = np.zeros(len(members))
        member_into[pos[inside]] = into[inside]
        bad_members = member_into < 0.5 * self.total[members]
        out = cols[~inside]
        bad_out = into[~inside] > 0.5 * self.total[out]
        bp = self.lengths[members].sum()
        return float((self.lengths[members][bad_members].sum()
                      + self.lengths[out][bad_out].sum()) / bp)  # fmt: skip
