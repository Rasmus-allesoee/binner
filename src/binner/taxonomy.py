"""Reference-assisted taxonomy for v0 (E055, D034): species candidates for selection.

The taxonomy mode is optional and off by default, so v0's headline stays
reference-free. With `taxonomy_candidates` on, v0 reads a taxa file and adds one
candidate bin per species and sample to the pool DAS Tool selects from: all of
the sample's eligible contigs with that species, if a marker gene lies on one of
them. Selection keeps such a candidate only where its marker score beats the
graph's candidates, so a wrong label costs little. Results that use the mode are
reference-assisted and are reported apart from v0's headline.

Input, the taxa file: the contract between a taxonomic classifier and v0. A TSV
(plain or gzipped) with the header `contig  family  genus  species` and one row
per classified contig; an empty field means no taxon at that rank. Names are
compared as text within a rank. Contigs missing from the file have no taxa.

- `metabuli_taxa(path, ...)` turns Metabuli's classification (written with
  `--lineage 1`) into taxa rows. Only Bacteria and Archaea give taxa (a viral,
  host or root-only call says nothing about which genome a contig belongs to).
  Its precision floors are Metabuli's own preset for long reads (`--precise 2`):
  no taxa below score 0.07, no species below 0.3.
- `write_taxa` / `read_taxa`: the file. `read_taxa` gives an int64 label per
  contig of `ids` at one rank (-1: no taxon), numbered in the order of `ids`, so
  the labels do not depend on the file's row order.
- `taxon_candidates(labels, samples, has_marker, rank)`: the extra candidates, one per
  (sample, label) whose contigs carry a marker gene, named `T<sample>.<label>` for species
  and `TG<sample>.<label>` for genus (`taxonomy_ranks`, E069).
- `piece_labels(labels, piece, length, n)`: a label per piece of the pooled pass (E069), the
  one holding most of the piece's labelled bp (ties: the lower label number; -1: none).
- `split_bins(...)` (E069, `taxonomy_split`): each finished bin, per sample, is divided by
  label at one rank. The label with most of the bin's labelled bp keeps the bin and every
  unlabelled contig; each other label becomes a bin `<bin>~<tag><label>` if its contigs hold
  at least the minimum bin size, and otherwise leaves the bin. Labels never move a contig
  into another bin. Markers miss this mixing on real assemblies (E067); labels see it.
"""

from __future__ import annotations

import gzip
from collections.abc import Sequence
from pathlib import Path

import numpy as np

RANKS = ("family", "genus", "species")
CANDIDATE_RANKS = ("species", "genus")  # ranks that may give candidates (`taxonomy_ranks`)
_PREFIX = {"species": "T", "genus": "TG"}
_RANK_CODES = {"d": "domain", "f": "family", "g": "genus", "s": "species"}
_PROKARYOTES = ("Bacteria", "Archaea")
METABULI_MIN_SCORE = 0.07
METABULI_MIN_SPECIES_SCORE = 0.3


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
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as fh:
        fh.write("contig\t" + "\t".join(RANKS) + "\n")
        for contig, names in taxa.items():
            fh.write(contig + "\t" + "\t".join(names.get(r, "") for r in RANKS) + "\n")


def read_taxa(path: str | Path, ids: Sequence[str], rank: str) -> np.ndarray:
    """An int64 label per contig of `ids` at `rank` (-1: no taxon), from a taxa file."""
    if rank not in RANKS:
        raise ValueError(f"unknown rank {rank!r}; ranks: {RANKS}")
    wanted = set(ids)
    name_of: dict[str, str] = {}
    with _open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[:1] != ["contig"] or rank not in header:
            raise ValueError(f"{path}: a taxa file starts with 'contig' and has a {rank} column")
        column = header.index(rank)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in wanted and column < len(f) and f[column]:
                name_of[f[0]] = f[column]
    labels = np.full(len(ids), -1, dtype=np.int64)
    number: dict[str, int] = {}
    for i, contig in enumerate(ids):
        name = name_of.get(contig)
        if name is not None:
            labels[i] = number.setdefault(name, len(number))
    return labels


def taxon_candidates(
    labels: np.ndarray, samples: np.ndarray, has_marker: np.ndarray, rank: str = "species"
) -> list[tuple[str, np.ndarray]]:
    """One candidate per (sample, label): the sample's contigs with that label.

    Kept only if a marker gene lies on one of its contigs (DAS Tool cannot score a
    candidate without one). Ordered by sample, then label.
    """
    prefix = _PREFIX[rank]
    known = np.flatnonzero(labels >= 0)
    if not len(known):
        return []
    key = samples[known].astype(np.int64) * (int(labels.max()) + 1) + labels[known]
    order = np.argsort(key, kind="stable")
    bounds = np.flatnonzero(np.diff(key[order])) + 1
    out = []
    for part in np.split(order, bounds):
        members = known[part]
        if has_marker[members].any():
            out.append((f"{prefix}{samples[members[0]]}.{labels[members[0]]}", members))
    return out


def piece_labels(labels: np.ndarray, piece: np.ndarray, length: np.ndarray, n: int) -> np.ndarray:
    """Each of `n` pieces' label: the one holding most of its contigs' labelled bp (-1: none).

    `labels`, `piece` and `length` align per contig; ties go to the lower label number.
    """
    out = np.full(n, -1, dtype=np.int64)
    known = np.flatnonzero(labels >= 0)
    if not len(known):
        return out
    width = int(labels.max()) + 1
    key = piece[known].astype(np.int64) * width + labels[known]
    keys, inv = np.unique(key, return_inverse=True)
    bp = np.bincount(inv, weights=length[known].astype(np.float64))
    of_piece, label = np.divmod(keys, width)
    order = np.lexsort((label, -bp, of_piece))
    first = np.ones(len(order), dtype=bool)
    first[1:] = of_piece[order][1:] != of_piece[order][:-1]
    out[of_piece[order][first]] = label[order][first]
    return out


def split_bins(
    names: Sequence[str],
    bins: Sequence[str],
    labels: np.ndarray,
    lengths: np.ndarray,
    samples: Sequence[str] | None,
    min_bin_bp: int,
    tag: str = "",
) -> tuple[dict[str, str], dict]:
    """{contig: bin} after dividing each bin (per sample, if `samples`) by label; and counts.

    `names`, `bins`, `labels` (-1: none) and `lengths` align per binned contig.
    """
    group: dict[tuple[str, str], list[int]] = {}
    for i, b in enumerate(bins):
        group.setdefault((b, samples[i] if samples is not None else ""), []).append(i)
    out: dict[str, str] = {}
    stats = {"groups": len(group), "mixed": 0, "new_bins": 0, "bp_new_bins": 0, "bp_removed": 0}
    for (b, _), members in group.items():
        m = np.array(members)
        lab = labels[m]
        taxa = np.unique(lab[lab >= 0])
        main = -1
        if len(taxa) > 1:
            stats["mixed"] += 1
            bp = np.array([lengths[m][lab == x].sum() for x in taxa])
            main = int(taxa[int(np.argmax(bp))])  # ties: the lower label number
            for x, total in zip(taxa.tolist(), bp.tolist(), strict=True):
                if x == main:
                    continue
                if total >= min_bin_bp:
                    for i in m[lab == x]:
                        out[names[i]] = f"{b}~{tag}{x}"
                    stats["new_bins"] += 1
                    stats["bp_new_bins"] += int(total)
                else:
                    stats["bp_removed"] += int(total)
        for i in m:
            if len(taxa) <= 1 or labels[i] < 0 or labels[i] == main:
                out[names[i]] = b
    return out, stats
