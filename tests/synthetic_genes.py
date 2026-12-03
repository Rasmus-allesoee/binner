"""Synthetic marker genes for tests: proteins, back-translated genes and HMM panels.

Random proteins become small HMM profiles (pyhmmer's Builder), and contigs carry
their back-translated open reading frames, so the marker stage and the v0
pipeline can be checked exactly without the real 16 MB panel.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pyhmmer
from pyhmmer.easel import Alphabet, TextSequence

from binner.markers import Panel

AMINO = "ACDEFGHIKLMNPQRSTVWY"
CODONS = {
    "A": ["GCT", "GCC", "GCA", "GCG"],
    "C": ["TGT", "TGC"],
    "D": ["GAT", "GAC"],
    "E": ["GAA", "GAG"],
    "F": ["TTT", "TTC"],
    "G": ["GGT", "GGC", "GGA", "GGG"],
    "H": ["CAT", "CAC"],
    "I": ["ATT", "ATC", "ATA"],
    "K": ["AAA", "AAG"],
    "L": ["CTT", "CTC", "CTA", "CTG", "TTA", "TTG"],
    "M": ["ATG"],
    "N": ["AAT", "AAC"],
    "P": ["CCT", "CCC", "CCA", "CCG"],
    "Q": ["CAA", "CAG"],
    "R": ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"],
    "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"],
    "T": ["ACT", "ACC", "ACA", "ACG"],
    "V": ["GTT", "GTC", "GTA", "GTG"],
    "W": ["TGG"],
    "Y": ["TAT", "TAC"],
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def protein(rng: np.random.Generator, length: int) -> str:
    return "M" + "".join(rng.choice(list(AMINO), size=length - 1))


def gene(rng: np.random.Generator, prot: str) -> str:
    """A complete open reading frame (ATG ... stop) encoding `prot`."""
    return "".join(rng.choice(CODONS[a]) for a in prot) + "TAA"


def flank(rng: np.random.Generator, length: int) -> str:
    """Non-coding filler: AT-rich, with stop codons in every frame."""
    unit = "".join(rng.choice(list("AATTGC"), size=length))
    return "".join(unit[i : i + 30] + "TAATAGTGA" for i in range(0, length, 30))[:length]


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def write_panel(
    path: Path, proteins: dict[str, str], aliases=None, n_families=None, name: str = "test"
) -> Panel:
    """Build one HMM per protein and write them to `path`; return a matching Panel."""
    aa = Alphabet.amino()
    builder, background = pyhmmer.plan7.Builder(aa), pyhmmer.plan7.Background(aa)
    with open(path, "wb") as fh:
        for profile, prot in proteins.items():
            hmm, _, _ = builder.build(
                TextSequence(name=profile, sequence=prot).digitize(aa), background
            )
            hmm.name = profile
            hmm.cutoffs.trusted = (25.0, 25.0)
            hmm.write(fh)
    aliases = dict(aliases or {})
    families = {aliases.get(n, n) for n in proteins}
    return Panel(
        name=name,
        filename=path.name,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        n_families=n_families or len(families),
        aliases=aliases,
    )


# name: (GC fraction, mean depth in samples 1..3)
MARKER_GENOMES = {
    "gA": (0.32, (12.0, 1.0, 4.0)),
    "gB": (0.50, (1.0, 15.0, 2.0)),
    "gC": (0.68, (5.0, 4.0, 20.0)),
}


def _background(rng: np.random.Generator, length: int, gc: float) -> str:
    probs = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]  # A C G T
    return "".join(rng.choice(list("ACGT"), size=length, p=probs))


def write_marker_community(
    root: Path, n_families: int = 8, contigs_per_genome: int = 24, seed: int = 5
) -> dict:
    """Three genomes, each carrying one copy of every family of a test panel.

    Contig i < n_families of each genome carries family i's gene (alternating
    strands) inside genome-like sequence; the rest carry none. Writes
    contigs.fna, depth.tsv, truth.tsv and panel.hmm under `root`.
    """
    rng = np.random.default_rng(seed)
    proteins = {f"FAM{i}": protein(rng, int(rng.integers(140, 220))) for i in range(n_families)}
    panel = write_panel(root / "panel.hmm", proteins, name="test-panel")
    paths = {k: root / f for k, f in (("contigs", "contigs.fna"), ("depth", "depth.tsv"),
                                       ("truth", "truth.tsv"))}  # fmt: skip
    with open(paths["contigs"], "w") as fa, open(paths["depth"], "w") as dp, \
            open(paths["truth"], "w") as tr:  # fmt: skip
        dp.write("contig_id\ts1\ts2\ts3\n")
        tr.write("contig_id\tgenome_id\tlength\n")
        n = 0
        for genome, (gc, means) in MARKER_GENOMES.items():
            for i in range(contigs_per_genome):
                seq = _background(rng, int(rng.integers(2500, 6000)), gc)
                if i < n_families:
                    orf = gene(rng, proteins[f"FAM{i}"])
                    orf = orf if i % 2 == 0 else revcomp(orf)
                    middle = len(seq) // 2
                    seq = seq[:middle] + flank(rng, 120) + orf + flank(rng, 120) + seq[middle:]
                n += 1
                cid = f"S1C{n}"
                fa.write(f">{cid}\n{seq}\n")
                cov = [max(0.0, m * rng.normal(1.0, 0.08)) for m in means]
                dp.write(cid + "\t" + "\t".join(f"{c:.3f}" for c in cov) + "\n")
                tr.write(f"{cid}\t{genome}\t{len(seq)}\n")
    return {**paths, "root": root, "panel": panel, "panel_path": root / "panel.hmm"}


# Multi-split: genome -> (GC fraction, depth per read sample S1, S2, the samples it
# was assembled in). Reads of a genome assembled in two samples split between its two
# copies in the concatenation, so each copy shows half the depth.
MULTISPLIT_GENOMES = {
    "gA": (0.32, (12.0, 3.0), ("S1", "S2")),
    "gB": (0.50, (2.0, 15.0), ("S1", "S2")),
    "gC": (0.68, (6.0, 8.0), ("S1",)),
}


def write_multisplit_community(
    root: Path, n_families: int = 8, contigs_per_genome: int = 24, seed: int = 11
) -> dict:
    """A two-sample concatenation: S1 assembled gA, gB and gC; S2 assembled gA and gB.

    Each genome's contigs are written once per sample that assembled it, with the
    same sequence and ids `S<sample>C<n>`, as in a CAMI multi-split dataset. Every
    genome carries one copy of each family of a test panel. Writes contigs.fna,
    depth.tsv (columns S1 and S2), truth.tsv and panel.hmm under `root`.
    """
    rng = np.random.default_rng(seed)
    proteins = {f"FAM{i}": protein(rng, int(rng.integers(140, 220))) for i in range(n_families)}
    panel = write_panel(root / "panel.hmm", proteins, name="test-panel")
    genomes = {}
    for genome, (gc, _, _) in MULTISPLIT_GENOMES.items():
        seqs = []
        for i in range(contigs_per_genome):
            seq = _background(rng, int(rng.integers(2500, 6000)), gc)
            if i < n_families:
                orf = gene(rng, proteins[f"FAM{i}"])
                orf = orf if i % 2 == 0 else revcomp(orf)
                middle = len(seq) // 2
                seq = seq[:middle] + flank(rng, 120) + orf + flank(rng, 120) + seq[middle:]
            seqs.append(seq)
        genomes[genome] = seqs
    paths = {k: root / f for k, f in (("contigs", "contigs.fna"), ("depth", "depth.tsv"),
                                       ("truth", "truth.tsv"))}  # fmt: skip
    with open(paths["contigs"], "w") as fa, open(paths["depth"], "w") as dp, \
            open(paths["truth"], "w") as tr:  # fmt: skip
        dp.write("contig_id\tS1\tS2\n")
        tr.write("contig_id\tgenome_id\tlength\n")
        for sample in ("S1", "S2"):
            n = 0
            for genome, (_, means, samples) in MULTISPLIT_GENOMES.items():
                if sample not in samples:
                    continue
                for seq in genomes[genome]:
                    n += 1
                    cid = f"{sample}C{n}"
                    fa.write(f">{cid}\n{seq}\n")
                    share = 1.0 / len(samples)
                    cov = [max(0.0, m * share * rng.normal(1.0, 0.08)) for m in means]
                    dp.write(cid + "\t" + "\t".join(f"{c:.3f}" for c in cov) + "\n")
                    tr.write(f"{cid}\t{genome}\t{len(seq)}\n")
    return {**paths, "root": root, "panel": panel, "panel_path": root / "panel.hmm"}
