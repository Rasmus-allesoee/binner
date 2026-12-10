"""Truth-free selection of bins from a candidate pool by single-copy marker counts.

Purpose: given many overlapping candidate bins (from several clusterings and
intact long contigs), choose a set of non-overlapping bins, each estimated to be
a fairly complete and pure genome. E045 showed this harvests nearly every NC bin
a pool offers (252 of a 253-genome union).

Inputs:
- candidates: (name, contig indices) pairs, in a fixed order (earlier wins ties
  of identical contig sets);
- marker copy counts per contig (a contigs x families sparse matrix from
  `binner.markers`);
- contig lengths.

Method: DAS Tool 1.1's `cherry_pick` (DAS_Tool.R), as re-implemented and checked
in E045, with its defaults:
- quality, CheckM-style: completeness = families present / panel size;
  contamination = extra copies / panel size;
- score = unique / n - 0.6 * duplicated / unique - 0.5 * extra / n;
- repeatedly take the best bin (score, then contig N50, then size, then name),
  emit it if its score is at least 0.5, remove its contigs from every other bin
  and rescore those; stop when the best score is <= 0 or after 11 picks below
  the threshold. Bins without markers are never scored.

Two options depart from DAS Tool:
- `tie_break="size"` ranks exact score ties by size before N50. Marker scores
  cannot see marker-free contigs, so under DAS Tool's rule a part of a genome that
  drops its short marker-free contigs ties the whole genome and wins on N50 (E049
  lost 6 genomes this way).
- `tie_break="misfit"` (E061's S4, joined in E062) ranks exact score ties by their
  misfit in v0's kNN graph (`Misfit`), then size, then N50. Misfit is the bp of
  members that keep less than half their edge weight inside the bin plus outsiders
  that send more than half of theirs into it, over the bin's bp. A version missing
  its genome's own contigs has misfit outsiders; a version carrying another genome's
  contigs has misfit members. It needs the graph, passed as `tie`.

Output: the selected bins in pick order, each with its marker quality, and pool
statistics. Identical candidate contig sets are merged first (the first name is
kept), which changes nothing in the result but saves work.
"""

from __future__ import annotations

import heapq
from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from scipy import sparse

TIE_BREAKS = ("n50", "size", "misfit")


@dataclass(frozen=True)
class DasToolParams:
    score_threshold: float = 0.5
    duplicate_penalty: float = 0.6
    megabin_penalty: float = 0.5
    max_iter_post_threshold: int = 10
    tie_break: str = "n50"  # exact score ties: "n50" (DAS Tool), "size" or "misfit" first

    def __post_init__(self) -> None:
        if not 0 <= self.score_threshold <= 1 or self.max_iter_post_threshold < 0:
            raise ValueError("score_threshold must be in [0, 1], max_iter_post_threshold >= 0")
        if self.duplicate_penalty < 0 or self.megabin_penalty < 0:
            raise ValueError("DAS Tool penalties must be non-negative")
        if self.tie_break not in TIE_BREAKS:
            raise ValueError(f"tie_break must be one of {TIE_BREAKS}, not {self.tie_break!r}")


@dataclass(frozen=True)
class Quality:
    unique: int
    duplicated: int
    extra: int
    n_families: int

    @property
    def completeness(self) -> float:
        return 100.0 * self.unique / self.n_families

    @property
    def contamination(self) -> float:
        return 100.0 * self.extra / self.n_families


def quality(family_counts: np.ndarray, n_families: int) -> Quality:
    """Marker quality of one bin from its per-family copy counts."""
    present = family_counts > 0
    return Quality(
        unique=int(present.sum()),
        duplicated=int((family_counts > 1).sum()),
        extra=int((family_counts[present] - 1).sum()),
        n_families=n_families,
    )


def dastool_score(q: Quality, p: DasToolParams) -> float:
    return (
        q.unique / q.n_families
        - p.duplicate_penalty * q.duplicated / q.unique
        - p.megabin_penalty * q.extra / q.n_families
    )


def n50(lengths: np.ndarray) -> int:
    values = np.sort(lengths)[::-1]
    cumulative = np.cumsum(values)
    return int(values[np.searchsorted(cumulative, cumulative[-1] / 2, side="right")])


@dataclass(frozen=True)
class Selected:
    name: str
    contigs: np.ndarray  # sorted contig indices
    quality: Quality
    score: float
    n50: int
    size: int
    trimmed: bool


class Misfit:
    """A candidate's misfit in a kNN graph (the module docstring; E061's S4).

    `u`, `v`, `d`: the graph's edges and distances (each pair once); `scale`: each
    contig's sample median distance (edge weight exp(-d / scale), as the Leiden grid at
    bandwidth 1); `lengths`: contig lengths.
    """

    def __init__(self, u, v, d, scale: np.ndarray, lengths: np.ndarray):
        n = len(lengths)
        rows, cols = np.concatenate([u, v]), np.concatenate([v, u])
        dist = np.concatenate([d, d]).astype(np.float64)
        w = np.exp(-dist / np.maximum(scale[rows], 1e-12))
        self.weights = sparse.csr_matrix((w, (rows, cols)), shape=(n, n))
        self.total = np.asarray(self.weights.sum(axis=1)).ravel()
        self.lengths = np.asarray(lengths, dtype=np.float64)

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


def dastool(
    candidates: Sequence[tuple[str, np.ndarray]],
    counts: sparse.csr_matrix,
    lengths: np.ndarray,
    params: DasToolParams | None = None,
    tie: Callable[[np.ndarray], float] | None = None,
) -> tuple[list[Selected], dict]:
    """Select non-overlapping bins from `candidates` (DAS Tool cherry_pick).

    With `tie_break="misfit"`, `tie` (a `Misfit`) ranks exact score ties.
    """
    p = params or DasToolParams()
    if p.tie_break == "misfit" and tie is None:
        raise ValueError('tie_break "misfit" needs the graph\'s Misfit as `tie`')
    n_families = counts.shape[1]
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0

    # Merge identical candidates and drop those without any marker.
    seen: dict[bytes, str] = {}
    live: dict[str, set[int]] = {}
    for name, members in candidates:
        members = np.unique(np.asarray(members, dtype=np.int64))
        if members.size == 0 or not has_marker[members].any():
            continue
        key = members.tobytes()
        if key in seen:
            continue
        seen[key] = name
        live[name] = set(members.tolist())
    stats = {"candidates": len(candidates), "candidates_distinct": len(live)}

    owners: dict[int, set[str]] = {}
    for name, members in live.items():
        for c in members:
            owners.setdefault(c, set()).add(name)

    # Per-bin family counts, kept up to date as bins are trimmed.
    names = list(live)
    rows = np.repeat(np.arange(len(names)), [len(live[n]) for n in names])
    cols = np.fromiter((c for n in names for c in live[n]), dtype=np.int64, count=len(rows))
    membership = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(names), counts.shape[0])
    )
    bin_counts = np.asarray((membership @ counts).todense(), dtype=np.int64)
    family_counts = {n: bin_counts[i] for i, n in enumerate(names)}
    del membership, bin_counts

    size_second = p.tie_break == "n50"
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
        first, second = (e[2], e[3]) if size_second else (e[3], e[2])
        heapq.heappush(heap, (-e[1], -first, -second, name, version[name]))

    for name in names:
        rescore(name)
    stats["candidates_scored"] = len(evals)

    selected: list[Selected] = []
    post = 0
    tie_cost: dict[tuple[str, int], float] = {}

    def valid(entry) -> bool:
        return entry[-1] == version[entry[-2]] and entry[-2] in evals

    def cost(entry) -> float:
        key = (entry[-2], entry[-1])
        if key not in tie_cost:
            members = live[entry[-2]]
            tie_cost[key] = tie(np.fromiter(members, dtype=np.int64, count=len(members)))
        return tie_cost[key]

    misfit_ties = p.tie_break == "misfit"
    while heap:
        item = heapq.heappop(heap)
        if not valid(item):
            continue
        if misfit_ties:  # every live entry with the same score competes on misfit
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
            break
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
    stats["picks_below_threshold"] = post
    stats["selected"] = len(selected)
    stats["selected_trimmed"] = sum(s.trimmed for s in selected)
    return selected, stats
