"""Ground truth: which genome each contig comes from.

Only the benchmark harness may read truth. The product package `binner` must never
import this module (a test enforces it).

Two file formats are accepted:

- a TSV with a header containing `contig_id`, `genome_id` and (optionally) `length`;
- the CAMI binning format: metadata lines start with '@', the column header is
  `@@SEQUENCEID<TAB>BINID[<TAB>TAXID][<TAB>_LENGTH]`.

A contig whose genome id is empty, "NA" or "__unknown__" has no known source
genome (for example a chimeric or unmappable contig in a read-assembled
dataset). It counts as contamination wherever it is binned and belongs to no
genome. Contigs that are absent from the truth file cannot be evaluated.

`Truth.restrict` narrows the scored universe to contigs of a minimum length, for
protocols that score only contigs of at least, say, 2,000 bp.

`Truth.by_sample` turns a multi-split truth (contig ids like "S6C123", genome ids
shared across samples) into per-sample genomes ("S6|OTU_97.x"), each sized within
its own sample, which is how multi-split binnings are scored.

`Truth.with_rebuilt` adds contigs a run made itself (E077's reassembled bins, labelled by
`binbench.relabel`): they are scored like the others, but genome sizes stay those of the
dataset's own contigs, and a bin's completeness is capped at 1.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

UNKNOWN_GENOME = ""
_UNKNOWN_ALIASES = {"", "NA", "__unknown__"}
_CONTIG_COLS = ("contig_id", "SEQUENCEID", "@@SEQUENCEID")
_GENOME_COLS = ("genome_id", "BINID")
_LENGTH_COLS = ("length", "_LENGTH")


def sample_of(contig: str, separator: str) -> str:
    """The sample prefix of a multi-split contig id ("S6C123" with separator "C" -> "S6")."""
    if separator not in contig:
        raise ValueError(f"contig {contig!r} has no sample separator {separator!r}")
    return contig.split(separator, 1)[0]


@dataclass(frozen=True)
class Truth:
    """contig -> genome, contig lengths, and per-genome size denominators."""

    contig_genome: dict[str, str]
    contig_length: dict[str, int]
    genome_size: dict[str, int]
    genome_size_source: str  # "assembly" (sum of truth contigs) or a file path
    rebuilt: frozenset[str] = frozenset()  # contigs a run made: not part of genome sizes

    @property
    def genomes(self) -> list[str]:
        return sorted(self.genome_size)

    @property
    def total_bp(self) -> int:
        return sum(self.contig_length.values())

    def restrict(self, min_length: int) -> Truth:
        """Keep only contigs of at least `min_length` bp (the scored contig universe).

        Assembly-conditional genome sizes are recomputed from the kept contigs, and
        genomes left without contigs drop out. Sizes read from a reference file are
        kept unchanged for the genomes that still have contigs.
        """
        if min_length <= 0:
            return self
        kept = {c: n for c, n in self.contig_length.items() if n >= min_length}
        genome = {c: self.contig_genome[c] for c in kept}
        present = {g for g in genome.values() if g != UNKNOWN_GENOME}
        if self.genome_size_source == "assembly":
            sizes: dict[str, int] = defaultdict(int)
            for contig, g in genome.items():
                if g != UNKNOWN_GENOME and contig not in self.rebuilt:
                    sizes[g] += kept[contig]
            sizes = dict(sizes)
            # a rebuilt contig of a genome no kept dataset contig holds has no size: unknown
            genome = {c: (g if g in sizes else UNKNOWN_GENOME) for c, g in genome.items()}
        else:
            sizes = {g: s for g, s in self.genome_size.items() if g in present}
        rebuilt = self.rebuilt & frozenset(kept)
        return Truth(genome, kept, sizes, self.genome_size_source, rebuilt)

    def by_sample(self, separator: str) -> tuple[Truth, dict[str, tuple[str, str]]]:
        """Per-sample genomes for multi-split scoring.

        Every contig's genome becomes "<sample>|<genome>", where the sample is the
        contig id's prefix before `separator`. Assembly-conditional sizes are
        recomputed within each sample; a size read from a reference file applies to
        every sample's copy of that genome. Contigs of unknown origin stay unknown.

        Returns the per-sample truth and a map from each per-sample genome key to
        its (sample, genome) pair.
        """
        genome: dict[str, str] = {}
        origin: dict[str, tuple[str, str]] = {}
        for contig, g in self.contig_genome.items():
            sample = sample_of(contig, separator)
            if g == UNKNOWN_GENOME:
                genome[contig] = UNKNOWN_GENOME
                continue
            key = f"{sample}|{g}"
            genome[contig] = key
            origin[key] = (sample, g)
        if self.genome_size_source == "assembly":
            sizes: dict[str, int] = defaultdict(int)
            for contig, key in genome.items():
                if key != UNKNOWN_GENOME and contig not in self.rebuilt:
                    sizes[key] += self.contig_length[contig]
            sizes = dict(sizes)
            # a rebuilt contig of a genome the sample's own contigs never held has no size
            for contig, key in list(genome.items()):
                if key != UNKNOWN_GENOME and key not in sizes:
                    genome[contig] = UNKNOWN_GENOME
        else:
            sizes = {key: self.genome_size[g] for key, (_, g) in origin.items()}
        truth = Truth(genome, dict(self.contig_length), sizes, self.genome_size_source,
                      self.rebuilt)  # fmt: skip
        return truth, {k: v for k, v in origin.items() if k in sizes}

    def with_rebuilt(self, genome: Mapping[str, str], length: Mapping[str, int]) -> Truth:
        """This truth plus contigs a run made (labelled elsewhere); sizes do not change."""
        clash = set(genome) & set(self.contig_genome)
        if clash:
            raise ValueError(f"rebuilt contig ids clash with the dataset's: {sorted(clash)[0]}")
        merged = {**self.contig_genome, **{c: g or UNKNOWN_GENOME for c, g in genome.items()}}
        lengths = {**self.contig_length, **{c: int(length[c]) for c in genome}}
        return Truth(merged, lengths, dict(self.genome_size), self.genome_size_source,
                     self.rebuilt | frozenset(genome))  # fmt: skip


def _pick(
    header: list[str], names: tuple[str, ...], path: Path, required: bool = True
) -> int | None:
    for name in names:
        if name in header:
            return header.index(name)
    if required:
        raise ValueError(f"{path}: none of the columns {names} found in header {header}")
    return None


def load_truth(
    path: str | Path,
    lengths: Mapping[str, int] | None = None,
    genome_sizes: str | Path | None = None,
) -> Truth:
    """Load a truth table.

    `lengths` supplies contig lengths when the file has no length column (for
    example, lengths read from the assembly FASTA). `genome_sizes` is an optional
    TSV (`genome_id<TAB>size`) of reference genome sizes; by default a genome's
    size is the summed length of its truth contigs (AMBER's assembly-conditional
    denominator).
    """
    path = Path(path)
    header: list[str] | None = None
    contig_genome: dict[str, str] = {}
    contig_length: dict[str, int] = {}
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("@") and not line.startswith("@@"):
                continue
            fields = line.split("\t")
            if header is None:
                header = fields
                ci = _pick(header, _CONTIG_COLS, path)
                gi = _pick(header, _GENOME_COLS, path)
                li = _pick(header, _LENGTH_COLS, path, required=False)
                continue
            contig, genome = fields[ci], fields[gi].strip()
            if contig in contig_genome:
                raise ValueError(f"{path}: contig {contig!r} listed twice")
            contig_genome[contig] = UNKNOWN_GENOME if genome in _UNKNOWN_ALIASES else genome
            if li is not None:
                contig_length[contig] = int(fields[li])
            elif lengths is not None and contig in lengths:
                contig_length[contig] = int(lengths[contig])
            else:
                raise ValueError(
                    f"{path}: no length for contig {contig!r} (no length column or lengths map)"
                )
    if header is None:
        raise ValueError(f"{path}: empty truth file")

    if genome_sizes is None:
        sizes: dict[str, int] = defaultdict(int)
        for contig, genome in contig_genome.items():
            if genome != UNKNOWN_GENOME:
                sizes[genome] += contig_length[contig]
        source = "assembly"
    else:
        sizes = {}
        with open(genome_sizes) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 2 or fields[0] == "genome_id":
                    continue
                sizes[fields[0]] = int(fields[1])
        missing = {g for g in contig_genome.values() if g != UNKNOWN_GENOME} - set(sizes)
        if missing:
            raise ValueError(
                f"{genome_sizes}: no size for {len(missing)} genomes, e.g. {sorted(missing)[0]!r}"
            )
        source = str(genome_sizes)
    return Truth(contig_genome, contig_length, dict(sizes), source)
