"""Reading and writing the binner's inputs and outputs.

Inputs are an assembly (FASTA, optionally gzipped) and a depth table (TSV: one
row per contig, one column per sample). The output is a binning: a TSV mapping
each binned contig to a bin label. Unbinned contigs are simply absent.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np


def _open_text(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path)


def read_fasta(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield (record id, uppercase sequence) pairs from a FASTA file.

    The id is the header up to the first whitespace. Raises ValueError on
    sequence data before the first header or on a duplicate id.
    """
    seen: set[str] = set()
    name: str | None = None
    chunks: list[str] = []
    with _open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name = line[1:].split()[0] if len(line) > 1 else ""
                if not name:
                    raise ValueError(f"{path}: empty FASTA header")
                if name in seen:
                    raise ValueError(f"{path}: duplicate FASTA id {name!r}")
                seen.add(name)
                chunks = []
            else:
                if name is None:
                    raise ValueError(f"{path}: sequence before the first header")
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks).upper()


@dataclass(frozen=True)
class DepthTable:
    """Per-contig mean read depth, one column per sample."""

    contigs: list[str]
    samples: list[str]
    values: np.ndarray  # shape (n_contigs, n_samples), float64

    def rows(self, ids: Iterable[str]) -> np.ndarray:
        """Return the depth rows for `ids`, in that order. Raises KeyError if any is missing."""
        index = {c: i for i, c in enumerate(self.contigs)}
        missing = [c for c in ids if c not in index]
        if missing:
            raise KeyError(
                f"{len(missing)} contigs missing from the depth table, e.g. {missing[0]!r}"
            )
        return self.values[[index[c] for c in ids]]


def read_depth(path: str | Path) -> DepthTable:
    """Read a depth TSV whose header is `contig_id<TAB>sample...`.

    Values must be finite and non-negative.
    """
    contigs: list[str] = []
    rows: list[list[float]] = []
    with _open_text(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if len(header) < 2:
            raise ValueError(f"{path}: depth table needs a contig column and at least one sample")
        samples = header[1:]
        for lineno, line in enumerate(handle, start=2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(
                    f"{path}:{lineno}: expected {len(header)} fields, got {len(fields)}"
                )
            contigs.append(fields[0])
            rows.append([float(x) for x in fields[1:]])
    values = np.asarray(rows, dtype=np.float64).reshape(len(contigs), len(samples))
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError(f"{path}: depth values must be finite and non-negative")
    if len(set(contigs)) != len(contigs):
        raise ValueError(f"{path}: duplicate contig ids")
    return DepthTable(contigs, samples, values)


def write_bins(path: str | Path, binning: Mapping[str, str]) -> None:
    """Write a binning as a two-column TSV with header `contig_id<TAB>bin_id`, sorted by bin."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as out:
        out.write("contig_id\tbin_id\n")
        for contig, label in sorted(binning.items(), key=lambda kv: (kv[1], kv[0])):
            out.write(f"{contig}\t{label}\n")


def read_bins(path: str | Path) -> dict[str, str]:
    """Read a binning TSV (`contig_id<TAB>bin_id`, header optional).

    Also accepts the CAMI binning format, whose header lines start with '@'.
    Raises ValueError if a contig appears in two bins.
    """
    binning: dict[str, str] = {}
    with _open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("@") or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "contig_id":
                continue
            if len(fields) < 2:
                raise ValueError(f"{path}: expected contig and bin columns in {line!r}")
            contig, label = fields[0], fields[1]
            if contig in binning and binning[contig] != label:
                raise ValueError(f"{path}: contig {contig!r} is in two bins")
            binning[contig] = label
    return binning
