"""Reference-assisted taxonomy for v0 (E055, D033): contig taxa as cannot-links.

The taxonomy mode is optional and off by default, so v0's headline stays
reference-free. A config that names ranks in `taxonomy_ranks` makes v0 read a taxa
file and drop every kNN edge between two contigs whose taxa differ at one of those
ranks, before the Leiden grid. Results that use it are reference-assisted and are
reported apart from v0's headline.

Input, the taxa file: the contract between a taxonomic classifier and v0. A TSV
with the header `contig  family  genus  species` and one row per classified
contig; an empty field means no taxon at that rank. Names are compared as text
within a rank. Contigs missing from the file have no taxa.

- `metabuli_taxa(path, ...)` turns Metabuli's classification (written with
  `--lineage 1`) into taxa rows. Only Bacteria and Archaea give taxa (a viral,
  host or root-only call says nothing about which genome a contig belongs to).
  Its precision floors are Metabuli's own preset for long reads (`--precise 2`):
  no taxa below score 0.07, no species below 0.3.
- `write_taxa` / `read_taxa`: the file; `read_taxa` gives one int64 label array per
  rank (-1: no taxon), aligned with the contig ids.
- `propagate`: an unlabelled contig takes the label most of its labelled kNN
  neighbours carry (at least 3 of them, more than half), one round.
- `conflicting`: which edges join two contigs whose taxa differ at some rank.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np

RANKS = ("family", "genus", "species")
_RANK_CODES = {"d": "domain", "f": "family", "g": "genus", "s": "species"}
_PROKARYOTES = ("Bacteria", "Archaea")
METABULI_MIN_SCORE = 0.07
METABULI_MIN_SPECIES_SCORE = 0.3
PROPAGATE_MIN_LABELLED = 3


def _open(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def metabuli_taxa(
    path: str | Path,
    min_score: float = METABULI_MIN_SCORE,
    min_species_score: float = METABULI_MIN_SPECIES_SCORE,
) -> dict[str, dict[str, str]]:
    """Contig -> {rank: name} from Metabuli's `<job>_classifications.tsv` (`--lineage 1`)."""
    out: dict[str, dict[str, str]] = {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                if "lineage" not in line.split("\t"):
                    raise ValueError(f"{path}: no lineage column (run Metabuli with --lineage 1)")
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != "1" or float(f[4]) < min_score:
                continue
            taxa = {}
            for element in f[7].split(";"):
                code, _, name = element.partition("_")
                rank = _RANK_CODES.get(code)
                if rank and name:
                    taxa[rank] = name
            if taxa.pop("domain", "").removeprefix("d__") not in _PROKARYOTES:
                continue
            if float(f[4]) < min_species_score:
                taxa.pop("species", None)
            if taxa:
                out[f[1]] = taxa
    return out


def write_taxa(path: str | Path, taxa: dict[str, dict[str, str]]) -> None:
    with open(path, "w") as fh:
        fh.write("contig\t" + "\t".join(RANKS) + "\n")
        for contig, names in taxa.items():
            fh.write(contig + "\t" + "\t".join(names.get(r, "") for r in RANKS) + "\n")


def read_taxa(path: str | Path, ids: Sequence[str], ranks: Iterable[str]) -> dict[str, np.ndarray]:
    """Rank -> int64 label per contig of `ids` (-1: no taxon), from a taxa file."""
    ranks = tuple(ranks)
    index = {c: i for i, c in enumerate(ids)}
    labels = {r: np.full(len(ids), -1, dtype=np.int64) for r in ranks}
    names: dict[str, dict[str, int]] = {r: {} for r in ranks}
    with _open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[:1] != ["contig"] or any(r not in header for r in ranks):
            raise ValueError(
                f"{path}: a taxa file starts with 'contig' and names the ranks {ranks}"
            )
        column = {r: header.index(r) for r in ranks}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            i = index.get(f[0])
            if i is None:
                continue
            for r in ranks:
                name = f[column[r]] if column[r] < len(f) else ""
                if name:
                    labels[r][i] = names[r].setdefault(name, len(names[r]))
    return labels


def propagate(
    u: np.ndarray, v: np.ndarray, labels: np.ndarray, min_labelled: int = PROPAGATE_MIN_LABELLED
) -> np.ndarray:
    """Labels for unlabelled nodes from their labelled neighbours (one round, no cascade).

    A node gets the label most of its labelled neighbours carry if it has at least
    `min_labelled` of them and that label holds more than half.
    """
    out = labels.copy()
    node, other = np.concatenate([u, v]), np.concatenate([v, u])
    keep = (labels[node] < 0) & (labels[other] >= 0)
    node, votes = node[keep], labels[other[keep]]
    if not len(node):
        return out
    pairs, counts = np.unique(np.stack([node, votes]), axis=1, return_counts=True)
    order = np.lexsort((-counts, pairs[0]))  # by node, most votes first
    pairs, counts = pairs[:, order], counts[order]
    first = np.flatnonzero(np.r_[True, pairs[0, 1:] != pairs[0, :-1]])
    totals = np.add.reduceat(counts, first)
    win = (totals >= min_labelled) & (2 * counts[first] > totals)
    out[pairs[0, first[win]]] = pairs[1, first[win]]
    return out


def conflicting(u: np.ndarray, v: np.ndarray, labels: Iterable[np.ndarray]) -> np.ndarray:
    """True for every edge whose two contigs both have a taxon at some rank, and differ."""
    cut = np.zeros(len(u), dtype=bool)
    for lab in labels:
        a, b = lab[u], lab[v]
        cut |= (a >= 0) & (b >= 0) & (a != b)
    return cut
