"""Truth for contigs a run made itself (E077's reassembled bins), by alignment.

Purpose: a real-assembly dataset's truth labels its own contigs (E066: each contig aligned to
its sample's gold-standard contigs). A binner that rebuilds bins from reads (`binner.reassemble`)
makes new contigs, which need the same labels before truth can score them.

Inputs: the new contigs (FASTA; ids `<sample><separator><name>`), the gold-standard contigs of
the same samples (FASTA, ids `<sample><separator><name>`), their truth table (contig_id,
genome_id[, length]) and the separator.

Method: E066's `label.py`, per sample. minimap2 (`-c -x asm20 -s 100 --secondary=yes -N 10`)
aligns the sample's new contigs to its gold-standard contigs. Per contig and genome, the
genome's alignments are chained greedily (best first, each new one overlapping the chosen ones
on the contig by at most 10%): covered bp and edits (NM plus every contig base outside them).
With `best` the genome of fewest edits, a contig is labelled `best` if best covers at least 90%
of it and every other genome that does has at least two more edits; otherwise (ambiguous,
chimeric or unaligned) it is unknown, which counts against a bin's purity.

Output: contig -> genome ("" for unknown) and contig -> length, for `Truth.with_rebuilt`.
"""

from __future__ import annotations

import subprocess
import tempfile
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

COVER = 0.9
OVERLAP = 0.1


def _chain(alignments: list[tuple[int, int, int, int]]) -> tuple[int, int]:
    """(covered bp, NM sum) of a greedy chain of (qs, qe, matches, nm), best first."""
    chosen: list[tuple[int, int]] = []
    covered = nm = 0
    for qs, qe, _, edit in sorted(alignments, key=lambda a: -a[2]):
        span = qe - qs
        shared = sum(max(0, min(qe, b) - max(qs, a)) for a, b in chosen)
        if shared > OVERLAP * span:
            continue
        chosen.append((qs, qe))
        covered += span - shared
        nm += edit
    return covered, nm


def decide(length: int, by_genome: dict[str, list]) -> str:
    """The contig's genome, or "" when it is ambiguous, chimeric or unaligned."""
    scored = []
    for g, als in by_genome.items():
        covered, nm = _chain(als)
        scored.append((nm + (length - covered), covered, g))
    if not scored:
        return ""
    scored.sort()
    edits, covered, best = scored[0]
    if covered < COVER * length:
        return ""
    full = [s for s in scored[1:] if s[1] >= COVER * length]
    if full and full[0][0] - edits <= 1:
        return ""
    return best


def _fasta(path: Path):
    import gzip

    opener = gzip.open if str(path).endswith(".gz") else open
    name, chunks = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def label_contigs(new_fasta: str | Path, gold_fasta: str | Path, gold_truth: str | Path,
                  separator: str, threads: int = 1,
                  minimap2: str = "minimap2") -> tuple[dict[str, str], dict[str, int]]:  # fmt: skip
    """Labels and lengths of the new contigs (see the module docstring)."""
    new = dict(_fasta(Path(new_fasta)))
    length = {c: len(s) for c, s in new.items()}
    samples = {c.split(separator, 1)[0] for c in new}
    genome_of: dict[str, str] = {}
    with open(gold_truth) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ci, gi = head.index("contig_id"), head.index("genome_id")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ci].split(separator, 1)[0] in samples and f[gi] not in ("", "NA", "__unknown__"):
                genome_of[f[ci]] = f[gi]
    labels = {c: "" for c in new}
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with ExitStack() as stack:
            gold_files = {s: stack.enter_context(open(work / f"gold-{k}.fa", "w"))
                          for k, s in enumerate(sorted(samples))}  # fmt: skip
            for name, seq in _fasta(Path(gold_fasta)):
                s = name.split(separator, 1)[0]
                if s in gold_files and name in genome_of:
                    gold_files[s].write(f">{name}\n{seq}\n")
        for k, s in enumerate(sorted(samples)):
            query = work / f"new-{k}.fa"
            with open(query, "w") as fh:
                for c, seq in new.items():
                    if c.split(separator, 1)[0] == s:
                        fh.write(f">{c}\n{seq}\n")
            result = subprocess.run(
                [minimap2, "-t", str(threads), "-c", "-x", "asm20", "-s", "100", "--secondary=yes",
                 "-N", "10", str(work / f"gold-{k}.fa"), str(query)],
                capture_output=True, text=True, check=True,
            )  # fmt: skip
            groups: dict[str, dict[str, list]] = defaultdict(lambda: defaultdict(list))
            for line in result.stdout.splitlines():
                f = line.split("\t")
                nm = next(int(x[5:]) for x in f[12:] if x.startswith("NM:i:"))
                groups[f[0]][genome_of[f[5]]].append((int(f[2]), int(f[3]), int(f[9]), nm))
            for c, by_genome in groups.items():
                labels[c] = decide(length[c], by_genome)
    return labels, length
