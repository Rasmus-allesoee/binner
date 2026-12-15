"""E066: label one sample's real contigs with genomes, by alignment to its gold-standard contigs.

Truth, for scoring and diagnosis only. Nothing in this folder feeds `src/binner`.

A sample's gold-standard contigs (GSA) are the read-covered parts of its genomes, each with
CAMI's genome id. A real assembler's contig from the same reads lies inside them, apart from
assembly errors, strains it merged, and chimeras. minimap2 aligns the real contigs to the
GSA (PAF with base-level alignments, `-c`, secondaries kept). Per contig and per genome, the
genome's alignments are chained greedily (best first, each new one overlapping the chosen
ones on the contig by at most 10%): `covered` bp and `edits`, the alignments' edit distance
(NM) plus every contig base outside them. Then, with `best` the genome of fewest edits:
- `labelled`: best covers at least 90% of the contig, and every other genome that does has
  at least 2 more edits;
- `ambiguous`: another genome also covers 90% with at most 1 edit more (identical
  sequence in two genomes: a repeat, a mobile element, near-identical strains);
- `chimeric`: best covers less than 90%, but all genomes together cover at least 90%;
- `unaligned`: less than 90% aligns to any genome.
Only `labelled` contigs get a genome in truth.tsv; the rest are unknown, which counts against
a bin's purity in the harness.

Usage: python label.py PAF CONTIGS_FASTA SITE_TRUTH SAMPLE OUT_PREFIX
- PAF: minimap2 output (gzip allowed) of the real contigs against the sample's GSA contigs;
- CONTIGS_FASTA: the real contigs (gzip allowed), ids `S<n>C<m>`;
- SITE_TRUTH: the gold-standard site's truth.tsv (contig_id, genome_id, length);
- SAMPLE: the sample prefix, e.g. S7, or `all` for a co-assembly (labelled against every
  sample's gold-standard contigs).
Writes OUT_PREFIX.truth.tsv (contig_id, genome_id, length), OUT_PREFIX.labels.tsv.gz (per
contig: status, genome, covered, edits, second genome and its edits) and OUT_PREFIX.json.
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import Counter, defaultdict

import numpy as np

COVER = 0.9
OVERLAP = 0.1
STATUSES = ("labelled", "ambiguous", "chimeric", "unaligned")


def _open(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def lengths(path: str) -> dict[str, int]:
    out: dict[str, int] = {}
    name, n = None, 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.rstrip("\n"))
    if name is not None:
        out[name] = n
    return out


def gsa_genomes(path: str, sample: str) -> dict[str, str]:
    """Gold-standard contig -> genome, for one sample's contigs, or all with sample `all`."""
    prefix = "" if sample == "all" else sample + "C"
    out = {}
    with _open(path) as fh:
        next(fh)
        for line in fh:
            if line.startswith(prefix):
                c, g, _ = line.rstrip("\n").split("\t")
                out[c] = g
    return out


def chain(alignments: list[tuple[int, int, int, int]]) -> tuple[int, int]:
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


def union(intervals: list[tuple[int, int]]) -> int:
    total, end = 0, -1
    for a, b in sorted(intervals):
        if b > end:
            total += b - max(a, end)
            end = b
    return total


def decide(length: int, by_genome: dict[str, list]) -> tuple[str, str, int, int, str, int]:
    """(status, genome, covered, edits, second genome, its edits) of one contig."""
    scored = []
    for g, als in by_genome.items():
        covered, nm = chain(als)
        scored.append((nm + (length - covered), covered, g))
    scored.sort()
    if not scored:
        return "unaligned", "", 0, length, "", length
    edits, covered, best = scored[0]
    full = [s for s in scored[1:] if s[1] >= COVER * length]
    second, second_edits = (full[0][2], full[0][0]) if full else ("", length)
    if covered >= COVER * length:
        if full and second_edits - edits <= 1:
            return "ambiguous", best, covered, edits, second, second_edits
        return "labelled", best, covered, edits, second, second_edits
    every = union([(a[0], a[1]) for als in by_genome.values() for a in als])
    status = "chimeric" if every >= COVER * length else "unaligned"
    return status, best, covered, edits, second, second_edits


def read_paf(path: str, genome_of: dict[str, str]):
    """Per real contig: {genome: [(qs, qe, matches, nm), ...]}, the PAF grouped by query."""
    current, group = None, defaultdict(list)
    with _open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q = f[0]
            if q != current:
                if current is not None:
                    yield current, group
                current, group = q, defaultdict(list)
            nm = next((int(t[5:]) for t in f[12:] if t.startswith("NM:i:")), None)
            if nm is None:
                raise SystemExit("PAF without NM tags: run minimap2 with -c")
            group[genome_of[f[5]]].append((int(f[2]), int(f[3]), int(f[9]), nm))
    if current is not None:
        yield current, group


def main(paf: str, contigs: str, site_truth: str, sample: str, out: str) -> None:
    length = lengths(contigs)
    genome_of = gsa_genomes(site_truth, sample)
    rows: dict[str, tuple] = {}
    for q, group in read_paf(paf, genome_of):
        rows[q] = decide(length[q], group)
    count, bp = Counter(), Counter()
    identity = []
    with open(out + ".truth.tsv", "w") as t, gzip.open(out + ".labels.tsv.gz", "wt") as d:
        t.write("contig_id\tgenome_id\tlength\n")
        d.write("contig_id\tlength\tstatus\tgenome\tcovered\tedits\tsecond\tsecond_edits\n")
        for c, n in length.items():
            row = rows.get(c) or ("unaligned", "", 0, n, "", n)
            status, g = row[0], row[1]
            t.write(f"{c}\t{g if status == 'labelled' else ''}\t{n}\n")
            d.write(f"{c}\t{n}\t" + "\t".join(map(str, row)) + "\n")
            count[status] += 1
            bp[status] += n
            if status == "labelled":
                identity.append((1 - row[3] / n, n))
    ident = np.array(identity) if identity else np.zeros((0, 2))
    w = ident[:, 1] if len(ident) else ident
    record = {
        "sample": sample,
        "contigs": len(length),
        "bp": int(sum(length.values())),
        "by_status": {s: {"contigs": count[s], "bp": bp[s]} for s in STATUSES},
        "labelled_bp_share": round(bp["labelled"] / max(sum(bp.values()), 1), 4),
        "genomes": len({r[1] for r in rows.values() if r[0] == "labelled"}),
        "edits_per_kb_labelled": round(
            float(((1 - ident[:, 0]) * w).sum() / max(w.sum(), 1) * 1000), 3),
        "exact_labelled_bp_share": round(
            float(w[ident[:, 0] == 1].sum() / max(w.sum(), 1)), 4),
    }  # fmt: skip
    with open(out + ".json", "w") as fh:
        json.dump(record, fh, indent=1)
    print(json.dumps(record))


if __name__ == "__main__":
    main(*sys.argv[1:])
