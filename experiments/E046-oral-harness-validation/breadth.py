"""E046 diagnostic: score multi-split bins with breadth-based recall (scratch, not the harness).

Question: do the published evaluators behind TaxVAMB's and VAMB's CAMI II numbers
(BinBencher's "assemblies" metric, VAMB's old benchmark) measure recall as the
part of a genome covered by a bin's contigs, relative to the part covered by
that genome's contigs in all samples together? If so, a per-sample bin of a
genome that is assembled in several samples must cover most of the union of
their positions, which is stricter than our per-sample bp denominator.

Inputs: CAMI's per-sample gsa_mapping.tsv.gz files (contig, genome, source
sequence, start, end), a binning TSV (contig_id, bin_id), the sample separator.
Bins are split by sample (as in our protocol; `--no-split` keeps them whole) and kept if they hold at least
`--min-bin-bp` bp of scored contigs. For each genome, recall of a bin = union
length of the bin's intervals on that genome / union length of all scored
contigs' intervals on that genome; precision = bp of that genome in the bin / bin
bp. A genome counts once if any bin reaches recall >= 0.9 and precision >= 0.95
(BinBencher's high-quality thresholds).

Output: one line of counts per universe (all contigs, and contigs >= 2 kb).
"""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path


def union_length(intervals: list[tuple[int, int]]) -> int:
    total, end = 0, -1
    for a, b in sorted(intervals):
        if a > end:
            total += b - a + 1
            end = b
        elif b > end:
            total += b - end
            end = b
    return total


def read_mappings(folder: Path) -> dict[str, tuple[str, str, int, int]]:
    contigs: dict[str, tuple[str, str, int, int]] = {}
    for path in sorted(folder.glob("*.gsa_mapping.tsv.gz")):
        with gzip.open(path, "rt") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            assert header[:7] == [
                "#anonymous_contig_id", "genome_id", "tax_id", "contig_id",
                "number_reads", "start_position", "end_position",
            ], header  # fmt: skip
            for line in handle:
                f = line.rstrip("\n").split("\t")
                start, end = sorted((int(f[5]), int(f[6])))
                contigs[f[0]] = (f[1], f[3], start, end)
    return contigs


def read_bins(path: Path) -> dict[str, str]:
    binning = {}
    with open(path) as handle:
        for line in handle:
            contig, label = line.rstrip("\n").split("\t")[:2]
            if contig != "contig_id":
                binning[contig] = label
    return binning


def score(contigs, binning, separator, min_contig, min_bin_bp, recall=0.9, precision=0.95):
    """HQ genomes, bins kept, genomes; `separator=None` keeps bins unsplit."""
    def length(c):
        return contigs[c][3] - contigs[c][2] + 1

    scored = {c for c in contigs if length(c) >= min_contig}
    genome_intervals: dict[str, dict[str, list]] = defaultdict(lambda: defaultdict(list))
    for c in scored:
        g, seq, a, b = contigs[c]
        genome_intervals[g][seq].append((a, b))
    breadth = {
        g: sum(union_length(iv) for iv in seqs.values()) for g, seqs in genome_intervals.items()
    }
    bins: dict[str, list[str]] = defaultdict(list)
    for c, label in binning.items():
        if c in scored:
            bins[f"{c.split(separator, 1)[0]}|{label}" if separator else label].append(c)
    recovered, kept = set(), 0
    for members in bins.values():
        bin_bp = sum(length(c) for c in members)
        if bin_bp < min_bin_bp:
            continue
        kept += 1
        by_genome: dict[str, list[str]] = defaultdict(list)
        for c in members:
            by_genome[contigs[c][0]].append(c)
        for g, cs in by_genome.items():
            if sum(length(c) for c in cs) / bin_bp < precision:
                continue
            per_seq: dict[str, list] = defaultdict(list)
            for c in cs:
                per_seq[contigs[c][1]].append(contigs[c][2:])
            covered = sum(union_length(iv) for iv in per_seq.values())
            if covered / breadth[g] >= recall:
                recovered.add(g)
    return len(recovered), kept, len(breadth)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--mappings", type=Path, required=True)
    p.add_argument("--bins", type=Path, required=True, nargs="+")
    p.add_argument("--separator", default="C")
    p.add_argument("--no-split", action="store_true", help="score bins without splitting them by sample")
    p.add_argument("--min-bin-bp", type=int, default=200_000)
    args = p.parse_args()
    contigs = read_mappings(args.mappings)
    for path in args.bins:
        binning = read_bins(path)
        separator = None if args.no_split else args.separator
        for min_contig in (0, 2000):
            nc, kept, genomes = score(contigs, binning, separator, min_contig, args.min_bin_bp)
            split = "unsplit" if args.no_split else "split"
            print(f"{path.name}\t{split}\tcontigs>={min_contig}\tHQ genomes {nc}\tbins kept {kept}\tgenomes {genomes}")


if __name__ == "__main__":
    main()
