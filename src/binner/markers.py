"""Single-copy marker genes on contigs: gene calls, HMM search, filters and a cache.

Purpose: find the copies of a panel of single-copy marker gene families on every
contig, so that later stages can estimate a bin's completeness and contamination
without truth, as CheckM, DAS Tool and SemiBin2 do.

Inputs:
- contig ids and sequences (already length-filtered by the pipeline);
- a marker panel: an HMM file that is a declared reference database, checked
  against its SHA-256. The default panel is SemiBin2's `marker.hmm`: 111 Pfam
  and TIGRFAM profiles in 107 bacterial single-copy families (four TIGRFAM
  profile pairs are alternatives for one family, as SemiBin2 merges them).

Method (E045's evidence rules):
1. Genes: pyrodigal in metagenome mode, every contig, proteins without the stop.
2. Search: pyhmmer `hmmsearch` with each profile's trusted cutoffs (`--cut_tc`).
3. A gene keeps a family if one included domain covers at least
   `min_hmm_coverage` of the profile (default 50%).
4. One copy per gene and family: a protein with two domains of one family (for
   example ribosomal protein L6) is one gene.
5. A gene that keeps two or more families is ambiguous and dropped.

Output: a `MarkerTable`, one row per (contig, family) copy. With a cache
directory, the table is stored as `markers-<key>.tsv`, where the key covers the
contig ids and sequences, the panel checksum, the filter and the tool versions,
so a changed input never reuses a stale table.
"""

from __future__ import annotations

import hashlib
import os
import time
from collections import defaultdict
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType

import numpy as np
import pyhmmer
import pyrodigal
from scipy import sparse

CACHE_SCHEMA = 1


@dataclass(frozen=True)
class Panel:
    """A marker panel: which HMM file (by checksum) and how its profiles map to families."""

    name: str
    filename: str
    sha256: str
    n_families: int
    aliases: Mapping[str, str] = field(default_factory=dict)  # profile name -> family name


SEMIBIN2_107 = Panel(
    name="semibin2-107",
    filename="semibin2-marker.hmm",
    # SemiBin2 2.6.1's SemiBin/marker.hmm (SemiBin commit e92a621), the file E045 used.
    sha256="a721073c4a18f29d09390938ff781e6a6327ebcfe6f6a38dcc91708bd74dcda9",
    n_families=107,
    # SemiBin/markers.py __normalize_marker_trans
    aliases=MappingProxyType(
        {
            "TIGR00388": "TIGR00389",
            "TIGR00471": "TIGR00472",
            "TIGR00408": "TIGR00409",
            "TIGR02386": "TIGR02387",
        }
    ),
)
PANELS: Mapping[str, Panel] = MappingProxyType({SEMIBIN2_107.name: SEMIBIN2_107})


def reference_path(panel: Panel, refs_dir: str | Path | None = None) -> Path:
    """Where the panel's HMM file is expected: `refs_dir`, else `$BINNER_REFS`."""
    root = refs_dir if refs_dir is not None else os.environ.get("BINNER_REFS")
    if not root:
        raise FileNotFoundError(
            f"marker panel {panel.name!r} needs a reference directory: pass --refs or set "
            f"BINNER_REFS to the folder holding {panel.filename}"
        )
    return Path(root) / panel.filename


def install_reference(panel: Panel, source: str | Path, refs_dir: str | Path) -> Path:
    """Copy a panel's HMM file into `refs_dir` after checking its SHA-256; returns the copy.

    The copy is written next to its final name and renamed, so a half-written
    file never carries the panel's name.
    """
    source = Path(source)
    actual = _sha256(source)
    if actual != panel.sha256:
        raise ValueError(f"{source}: SHA-256 {actual} does not match panel {panel.name!r}")
    dest = Path(refs_dir) / panel.filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    partial = dest.with_name(dest.name + ".partial")
    partial.write_bytes(source.read_bytes())
    partial.replace(dest)
    return dest


@dataclass(frozen=True)
class LoadedPanel:
    hmms: list
    families: tuple[str, ...]
    family_of: dict[str, int]  # profile name -> family index
    family_hmm_length: np.ndarray  # longest profile per family (model positions)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_panel(panel: Panel, path: str | Path) -> LoadedPanel:
    """Read and check the panel's HMM file (checksum, trusted cutoffs, family count)."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"{path} is missing: copy marker panel {panel.name!r} there "
            "(`binbench refs` copies SemiBin2's marker.hmm from its pixi environment)"
        )
    actual = _sha256(path)
    if actual != panel.sha256:
        raise ValueError(f"{path}: SHA-256 {actual} does not match panel {panel.name!r}")
    with pyhmmer.plan7.HMMFile(path) as handle:
        hmms = list(handle)
    families: list[str] = []
    family_of: dict[str, int] = {}
    lengths: dict[int, int] = {}
    for hmm in hmms:
        if hmm.cutoffs.trusted is None:
            raise ValueError(f"{path}: profile {hmm.name} has no trusted cutoffs (TC)")
        family = panel.aliases.get(hmm.name, hmm.name)
        if family not in families:
            families.append(family)
        index = families.index(family)
        family_of[hmm.name] = index
        lengths[index] = max(lengths.get(index, 0), hmm.M)
    if len(families) != panel.n_families:
        raise ValueError(
            f"{path}: {len(families)} families after merging aliases, "
            f"panel {panel.name!r} expects {panel.n_families}"
        )
    return LoadedPanel(
        hmms, tuple(families), family_of, np.array([lengths[i] for i in range(len(families))])
    )


@dataclass(frozen=True)
class MarkerTable:
    """Marker gene copies: one row per (contig index, family index) gene copy."""

    families: tuple[str, ...]
    family_hmm_length: np.ndarray
    contig: np.ndarray  # int64, index into the contig list given to find_markers
    family: np.ndarray  # int64, index into `families`

    def counts(self, n_contigs: int) -> sparse.csr_matrix:
        """Copies per contig and family, an (n_contigs, n_families) int32 CSR matrix."""
        data = np.ones(len(self.contig), dtype=np.int32)
        shape = (n_contigs, len(self.families))
        return sparse.csr_matrix((data, (self.contig, self.family)), shape=shape)

    def seed_contigs(self, within: np.ndarray | None = None) -> np.ndarray:
        """Contigs carrying the family with the median contig count (SemiBin2's seeds).

        Each such contig presumably comes from a different genome, which is why
        SemiBin2 and COMEBin use them as seeds. Ties go to the shortest profile.
        `within` restricts the count to those contig indices (one sample of a
        multi-split concatenation, where every genome copy brings its own seed).
        """
        keep = np.ones(len(self.contig), dtype=bool)
        if within is not None:
            keep = np.isin(self.contig, within)
        if not keep.any():
            return np.zeros(0, dtype=np.int64)
        pairs = np.unique(np.stack([self.family[keep], self.contig[keep]], axis=1), axis=0)
        per_family = np.bincount(pairs[:, 0], minlength=len(self.families))
        present = np.flatnonzero(per_family)
        ordered = np.sort(per_family[present])
        median = ordered[len(ordered) // 2]
        tied = present[per_family[present] == median]
        chosen = tied[np.argmin(self.family_hmm_length[tied])]
        return np.unique(pairs[pairs[:, 0] == chosen, 1])


def _cache_key(
    ids: Sequence[str], seqs: Sequence[str], panel: Panel, min_hmm_coverage: float
) -> str:
    digest = hashlib.sha256()
    header = (
        f"schema={CACHE_SCHEMA};panel={panel.sha256};aliases={sorted(panel.aliases.items())};"
        f"coverage={min_hmm_coverage!r};pyrodigal={pyrodigal.__version__};"
        f"pyhmmer={pyhmmer.__version__};n={len(ids)}"
    )
    digest.update(header.encode())
    for name, seq in zip(ids, seqs, strict=True):
        digest.update(b">" + name.encode() + b"\n" + seq.encode() + b"\n")
    return digest.hexdigest()


def _call_genes(seqs: Sequence[str], threads: int) -> list[list[str]]:
    """Proteins (without stop) of every gene pyrodigal finds, per contig."""
    finder = pyrodigal.GeneFinder(meta=True)

    def one(seq: str) -> list[str]:
        return [g.translate(include_stop=False) for g in finder.find_genes(seq)]

    if threads <= 1:
        return [one(s) for s in seqs]
    with ThreadPoolExecutor(max_workers=threads) as pool:
        return list(pool.map(one, seqs, chunksize=64))


def _search(
    proteins: list[list[str]], loaded: LoadedPanel, min_hmm_coverage: float, threads: int
) -> tuple[np.ndarray, np.ndarray, dict]:
    alphabet = pyhmmer.easel.Alphabet.amino()
    sequences = [
        pyhmmer.easel.TextSequence(name=f"{c}_{g}", sequence=p).digitize(alphabet)
        for c, prots in enumerate(proteins)
        for g, p in enumerate(prots)
        if p
    ]
    stats = {"genes": len(sequences), "hits_low_coverage_dropped": 0}
    families_of_gene: dict[str, set[int]] = defaultdict(set)
    if sequences:
        block = pyhmmer.easel.DigitalSequenceBlock(alphabet, sequences)
        for hits in pyhmmer.hmmer.hmmsearch(
            loaded.hmms, block, cpus=max(threads, 1), bit_cutoffs="trusted"
        ):
            family = loaded.family_of[hits.query.name]
            for hit in hits.included:
                best = max(
                    (
                        (d.alignment.hmm_to - d.alignment.hmm_from + 1) / d.alignment.hmm_length
                        for d in hit.domains.included
                    ),
                    default=0.0,
                )
                if best >= min_hmm_coverage:
                    families_of_gene[hit.name].add(family)
                else:
                    stats["hits_low_coverage_dropped"] += 1
    contig, family = [], []
    dropped = 0
    for name in sorted(families_of_gene, key=lambda n: tuple(int(x) for x in n.split("_"))):
        fams = families_of_gene[name]
        if len(fams) > 1:
            dropped += 1
            continue
        contig.append(int(name.split("_")[0]))
        family.append(next(iter(fams)))
    stats["genes_multi_family_dropped"] = dropped
    return np.array(contig, dtype=np.int64), np.array(family, dtype=np.int64), stats


def _read_cache(path: Path, key: str, ids: Sequence[str], families: tuple[str, ...]):
    index = {c: i for i, c in enumerate(ids)}
    fam_index = {f: i for i, f in enumerate(families)}
    contig, family = [], []
    with open(path) as fh:
        if fh.readline().rstrip("\n") != f"# binner marker cache v{CACHE_SCHEMA} key={key}":
            return None
        if fh.readline().rstrip("\n") != "contig_id\tfamily":
            return None
        for line in fh:
            c, f = line.rstrip("\n").split("\t")
            contig.append(index[c])
            family.append(fam_index[f])
    return np.array(contig, dtype=np.int64), np.array(family, dtype=np.int64)


def _write_cache(path: Path, key: str, ids, families, contig, family) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".tmp{os.getpid()}")
    with open(tmp, "w") as fh:
        fh.write(f"# binner marker cache v{CACHE_SCHEMA} key={key}\n")
        fh.write("contig_id\tfamily\n")
        for c, f in zip(contig, family, strict=True):
            fh.write(f"{ids[c]}\t{families[f]}\n")
    tmp.replace(path)


def find_markers(
    ids: Sequence[str],
    seqs: Sequence[str],
    panel: Panel,
    hmm_path: str | Path,
    *,
    min_hmm_coverage: float = 0.5,
    threads: int = 1,
    cache_dir: str | Path | None = None,
) -> tuple[MarkerTable, dict]:
    """Find the panel's marker gene copies on each contig; returns (table, statistics)."""
    if not 0 < min_hmm_coverage <= 1:
        raise ValueError("min_hmm_coverage must be in (0, 1]")
    start = time.perf_counter()
    loaded = load_panel(panel, hmm_path)
    stats: dict = {"panel": panel.name, "panel_sha256": panel.sha256}
    key = _cache_key(ids, seqs, panel, min_hmm_coverage)
    path = Path(cache_dir) / f"markers-{key[:24]}.tsv" if cache_dir is not None else None
    cached = _read_cache(path, key, ids, loaded.families) if path and path.exists() else None
    if cached is not None:
        contig, family = cached
        stats["cache"] = "hit"
    else:
        t0 = time.perf_counter()
        proteins = _call_genes(seqs, threads)
        stats["seconds_genes"] = round(time.perf_counter() - t0, 2)
        t0 = time.perf_counter()
        contig, family, search_stats = _search(proteins, loaded, min_hmm_coverage, threads)
        stats["seconds_search"] = round(time.perf_counter() - t0, 2)
        stats.update(search_stats)
        if path is not None:
            _write_cache(path, key, ids, loaded.families, contig, family)
            stats["cache"] = "written"
        else:
            stats["cache"] = "off"
    table = MarkerTable(loaded.families, loaded.family_hmm_length, contig, family)
    stats.update(
        copies=int(len(contig)),
        contigs_with_markers=int(len(np.unique(contig))),
        cache_key=key[:24],
        seconds=round(time.perf_counter() - start, 2),
    )
    return table, stats
