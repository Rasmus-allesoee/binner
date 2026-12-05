"""E055: per-contig taxa from Metabuli's classifications, and the label models.

Nothing here reads truth: these are the labels a reference-assisted v0 could use.

Input: Metabuli's `<job>_classifications.tsv`, written with `--lineage 1`
(columns: is_classified, name, taxID, query_length, score, e_value, rank, lineage,
taxID:match_count; plain or gzipped). A lineage is `;`-separated `<rank code>_<name>`
entries from the root down, for example `d_d__Bacteria;...;g_g__Cutibacterium;
s_s__Cutibacterium acnes;ss_RS_GCF_...`.

- `read_classifications(path)`: contig -> `Call(score, rank, taxa)`. `taxa` maps
  domain, family, genus and species to the lineage's names; a call below species
  keeps its species. Only Bacteria and Archaea give taxa: calls to viruses, the
  human genome or only the root give none, because a prophage or host call says
  nothing about which genome a contig belongs to.
- `floored(call)`: the taxa a call keeps under Metabuli's precision preset for long
  reads (`--min-score 0.07 --min-sp-score 0.3`), applied after the run: no taxa
  below score 0.07, no species below 0.3. Metabuli itself was run with its defaults,
  so one run gives both versions.
- `label_models(lengths, ids, calls)`: the note's label models as int64 labels per
  contig (-1: unlabelled): `M`, `M2k`, `MG2k`, the three ranks of `MH2k`
  (`MH2k/family`, `MH2k/genus`, `MH2k/species`), all floored, and `M2k-raw`
  (Metabuli's defaults, no floors). `MP` needs the kNN graph and is built in
  `headroom.py`.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

RANK_CODES = {"d": "domain", "f": "family", "g": "genus", "s": "species"}
RANKS = ("family", "genus", "species")
PROKARYOTES = ("Bacteria", "Archaea")
FLOOR_2K = 2000
MIN_SCORE = 0.07  # Metabuli's precision preset for HiFi long reads (`--precise 2`)
MIN_SPECIES_SCORE = 0.3


@dataclass(frozen=True)
class Call:
    classified: bool
    score: float
    rank: str
    taxa: dict[str, str] = field(default_factory=dict)


def parse_lineage(lineage: str) -> dict[str, str]:
    """Rank -> name for the ranks in RANK_CODES (GTDB names keep their `x__` prefix)."""
    taxa = {}
    for element in lineage.split(";"):
        code, _, name = element.partition("_")
        rank = RANK_CODES.get(code)
        if rank and name:
            taxa[rank] = name
    return taxa


def is_prokaryote(taxa: dict[str, str]) -> bool:
    return taxa.get("domain", "").removeprefix("d__") in PROKARYOTES


def read_classifications(path: str | Path) -> dict[str, Call]:
    opener = gzip.open if str(path).endswith(".gz") else open
    calls = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                if "lineage" not in line:
                    raise ValueError(f"{path}: no lineage column (run Metabuli with --lineage 1)")
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != "1":
                calls[f[1]] = Call(False, 0.0, "no rank")
                continue
            taxa = parse_lineage(f[7])
            calls[f[1]] = Call(True, float(f[4]), f[6], taxa if is_prokaryote(taxa) else {})
    return calls


def floored(call: Call) -> dict[str, str]:
    """The call's taxa under the precision floors (no taxa < 0.07, no species < 0.3)."""
    if call.score < MIN_SCORE:
        return {}
    if call.score < MIN_SPECIES_SCORE:
        return {r: n for r, n in call.taxa.items() if r != "species"}
    return call.taxa


def rank_labels(
    ids, calls: dict[str, Call], rank: str, floors: bool = True
) -> tuple[np.ndarray, list[str]]:
    """An int64 label per contig for one rank (-1: no taxon), and the names by label."""
    names: dict[str, int] = {}
    out = np.full(len(ids), -1, dtype=np.int64)
    for i, contig in enumerate(ids):
        call = calls.get(contig)
        if call is None:
            continue
        name = (floored(call) if floors else call.taxa).get(rank)
        if name:
            out[i] = names.setdefault(name, len(names))
    return out, list(names)


def label_models(lengths: np.ndarray, ids, calls: dict[str, Call]) -> dict[str, np.ndarray]:
    lengths = np.asarray(lengths)
    short = lengths < FLOOR_2K
    by_rank = {rank: rank_labels(ids, calls, rank)[0] for rank in RANKS}
    out = {"M": by_rank["species"].copy()}
    out["M2k"] = np.where(short, -1, by_rank["species"])
    out["MG2k"] = np.where(short, -1, by_rank["genus"])
    for rank in RANKS:
        out[f"MH2k/{rank}"] = np.where(short, -1, by_rank[rank])
    out["M2k-raw"] = np.where(short, -1, rank_labels(ids, calls, "species", floors=False)[0])
    return out


def propagate(graphs, lab: np.ndarray, min_labelled: int = 3) -> np.ndarray:
    """`MP`: labels for unlabelled contigs from their kNN neighbours, one round.

    `graphs` holds each sample's (contig indices, local u, local v, distances), as
    E054's `headroom.sample_graphs` builds them. An unlabelled contig takes the most
    frequent label among its labelled neighbours if it has at least `min_labelled`
    of them and that label holds more than half. Labels never cascade: only the
    input labels vote.
    """
    out = lab.copy()
    for idx, lu, lv, _ in graphs:
        u, v = idx[lu], idx[lv]
        node = np.concatenate([u, v])
        other = np.concatenate([v, u])
        keep = (lab[node] < 0) & (lab[other] >= 0)
        node, votes = node[keep], lab[other[keep]]
        if not len(node):
            continue
        pairs, counts = np.unique(np.stack([node, votes]), axis=1, return_counts=True)
        order = np.lexsort((-counts, pairs[0]))  # by node, most votes first
        pairs, counts = pairs[:, order], counts[order]
        first = np.flatnonzero(np.r_[True, pairs[0, 1:] != pairs[0, :-1]])
        totals = np.add.reduceat(counts, first)
        win = (totals >= min_labelled) & (2 * counts[first] > totals)
        out[pairs[0, first[win]]] = pairs[1, first[win]]
    return out
