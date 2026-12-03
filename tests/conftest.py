"""Shared fixtures: a tiny synthetic community with known truth.

Three genomes with different GC content and different depth profiles across
three samples, cut into contigs. Easy by design: it checks plumbing, not
binning quality.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

GENOMES = {
    # name: (GC fraction, mean depth in samples 1..3)
    "gA": (0.32, (12.0, 1.0, 4.0)),
    "gB": (0.50, (1.0, 15.0, 2.0)),
    "gC": (0.68, (5.0, 4.0, 20.0)),
}


def _random_genome(rng: np.random.Generator, length: int, gc: float) -> str:
    probs = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]  # A C G T
    return "".join(rng.choice(list("ACGT"), size=length, p=probs))


@pytest.fixture(scope="session")
def community(tmp_path_factory) -> dict[str, Path]:
    """Write contigs.fna, depth.tsv and truth.tsv; return their paths."""
    rng = np.random.default_rng(7)
    root = tmp_path_factory.mktemp("community")
    fasta, depth, truth = root / "contigs.fna", root / "depth.tsv", root / "truth.tsv"
    with open(fasta, "w") as fa, open(depth, "w") as dp, open(truth, "w") as tr:
        dp.write("contig_id\ts1\ts2\ts3\n")
        tr.write("contig_id\tgenome_id\tlength\n")
        n = 0
        for genome, (gc, means) in GENOMES.items():
            for _ in range(40):
                length = int(rng.integers(2000, 6000))
                seq = _random_genome(rng, length, gc)
                n += 1
                cid = f"S1C{n}"
                fa.write(f">{cid} from {genome}\n{seq}\n")
                cov = [max(0.0, m * rng.normal(1.0, 0.08)) for m in means]
                dp.write(cid + "\t" + "\t".join(f"{c:.3f}" for c in cov) + "\n")
                tr.write(f"{cid}\t{genome}\t{length}\n")
    return {"contigs": fasta, "depth": depth, "truth": truth, "root": root}


@pytest.fixture(scope="session")
def marker_community(tmp_path_factory) -> dict:
    """Three genomes that carry one copy of every family of an 8-family test panel."""
    from synthetic_genes import write_marker_community

    return write_marker_community(tmp_path_factory.mktemp("marker-community"))


@pytest.fixture
def test_panel(marker_community, monkeypatch):
    """Register the marker community's test panel next to the real ones."""
    from types import MappingProxyType

    from binner import markers

    panel = marker_community["panel"]
    monkeypatch.setattr(markers, "PANELS", MappingProxyType({**markers.PANELS, panel.name: panel}))
    return panel


@pytest.fixture(scope="session")
def multisplit_community(tmp_path_factory) -> dict:
    """Two samples' assemblies concatenated; two genomes were assembled in both."""
    from synthetic_genes import write_multisplit_community

    return write_multisplit_community(tmp_path_factory.mktemp("multisplit-community"))


@pytest.fixture
def multisplit_panel(multisplit_community, monkeypatch):
    """Register the multi-split community's test panel next to the real ones."""
    from types import MappingProxyType

    from binner import markers

    panel = multisplit_community["panel"]
    monkeypatch.setattr(markers, "PANELS", MappingProxyType({**markers.PANELS, panel.name: panel}))
    return panel
