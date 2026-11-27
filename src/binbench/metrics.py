"""Genome-binning metrics in the style of AMBER (the CAMI evaluator).

For each bin, the *majority genome* is the genome contributing most base pairs.

- purity       = majority bp / bin bp           (contamination = 1 - purity)
- completeness = majority bp / genome size      (genome size from the Truth object)

A genome counts as *recovered* at a quality level when some bin whose majority
genome it is has completeness > c and contamination < x (strict inequalities, as
in AMBER and the VAMB/SemiBin/COMEBin papers). Each genome is counted at most
once per level. The headline number is NC (near-complete): completeness > 90%,
contamination < 5%. NC is also split two ways, because single-contig genomes
are easy wins on gold-standard assemblies and must not hide weak grouping of
fragmented genomes:

- by the recovering bin: `nc_single_contig` / `nc_multi_contig`, whether that
  bin holds one or several of the genome's contigs;
- by the genome: `nc_fragment_required` counts NC genomes whose longest contig
  is at most 90% of the genome size, so that no single contig could be NC.
  `genomes_fragment_required` is how many such genomes the truth holds.

Multi-sample "multi-split" binning (VAMB-style) clusters the concatenated
per-sample assemblies and then splits every bin by sample. Pass the separator
between sample name and contig name (e.g. "C" for ids like "S1C123") to split
bins before scoring. Contig-level details remain available in the report for
diagnostics, for example by length stratum.

`min_contig_bp` restricts the scored universe to contigs of at least that length
(see `Truth.restrict`): shorter contigs leave both the truth and the binning.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping

from binbench.truth import UNKNOWN_GENOME, Truth

# (name, completeness threshold, contamination threshold)
LEVELS: tuple[tuple[str, float, float], ...] = (
    ("comp90_cont05", 0.90, 0.05),
    ("comp90_cont10", 0.90, 0.10),
    ("comp70_cont05", 0.70, 0.05),
    ("comp70_cont10", 0.70, 0.10),
    ("comp50_cont05", 0.50, 0.05),
    ("comp50_cont10", 0.50, 0.10),
)
HEADLINE = {"nc": "comp90_cont05", "mq": "comp50_cont10"}


def split_by_sample(binning: Mapping[str, str], separator: str) -> dict[str, str]:
    """Split each bin by the sample prefix of its contig ids ("S1C7" -> sample "S1")."""
    out: dict[str, str] = {}
    for contig, label in binning.items():
        if separator not in contig:
            raise ValueError(f"contig {contig!r} has no sample separator {separator!r}")
        sample = contig.split(separator, 1)[0]
        out[contig] = f"{label}|{sample}"
    return out


def evaluate(
    binning: Mapping[str, str],
    truth: Truth,
    *,
    min_bin_bp: int = 0,
    split_separator: str | None = None,
    min_contig_bp: int = 0,
) -> dict:
    """Score a binning against truth and return a JSON-serializable report.

    Contigs shorter than `min_contig_bp` are removed from truth and binning first.
    Bins smaller than `min_bin_bp` (after any sample split) are discarded before
    scoring, as most published comparisons do. Contigs in the binning that are
    absent from the truth raise ValueError: a dataset's truth must cover every
    contig that can be binned.
    """
    missing = [c for c in binning if c not in truth.contig_genome]
    if missing:
        raise ValueError(f"{len(missing)} binned contigs are not in the truth, e.g. {missing[0]!r}")
    if min_contig_bp > 0:
        truth = truth.restrict(min_contig_bp)
        binning = {c: b for c, b in binning.items() if c in truth.contig_length}
    if split_separator:
        binning = split_by_sample(binning, split_separator)

    members: dict[str, list[str]] = defaultdict(list)
    for contig, label in binning.items():
        members[label].append(contig)

    per_bin = []
    discarded = 0
    for label in sorted(members):
        contigs = members[label]
        size = sum(truth.contig_length[c] for c in contigs)
        if size < min_bin_bp:
            discarded += 1
            continue
        bp_by_genome: dict[str, int] = defaultdict(int)
        n_by_genome: dict[str, int] = defaultdict(int)
        for c in contigs:
            bp_by_genome[truth.contig_genome[c]] += truth.contig_length[c]
            n_by_genome[truth.contig_genome[c]] += 1
        unknown_bp = bp_by_genome.pop(UNKNOWN_GENOME, 0)
        if bp_by_genome:
            majority, majority_bp = max(bp_by_genome.items(), key=lambda kv: (kv[1], kv[0]))
        else:
            majority, majority_bp = None, 0
        purity = majority_bp / size if size else 0.0
        completeness = majority_bp / truth.genome_size[majority] if majority else 0.0
        per_bin.append(
            {
                "bin": label,
                "contigs": len(contigs),
                "bp": size,
                "majority_genome": majority,
                "majority_bp": majority_bp,
                "majority_contigs": n_by_genome[majority] if majority else 0,
                "unknown_bp": unknown_bp,
                "purity": purity,
                "completeness": completeness,
            }
        )

    recovered: dict[str, set[str]] = {name: set() for name, _, _ in LEVELS}
    nc_multi: set[str] = set()  # NC genomes recovered by a bin holding >1 of their contigs
    for b in per_bin:
        if b["majority_genome"] is None:
            continue
        contamination = 1.0 - b["purity"]
        for name, comp_t, cont_t in LEVELS:
            if b["completeness"] > comp_t and contamination < cont_t:
                recovered[name].add(b["majority_genome"])
                if name == HEADLINE["nc"] and b["majority_contigs"] > 1:
                    nc_multi.add(b["majority_genome"])

    # Genome-level split: can a single contig of this genome be NC at all?
    nc_level = {name: comp for name, comp, _ in LEVELS}[HEADLINE["nc"]]
    longest: dict[str, int] = defaultdict(int)
    n_contigs: dict[str, int] = defaultdict(int)
    for contig, genome in truth.contig_genome.items():
        if genome != UNKNOWN_GENOME:
            longest[genome] = max(longest[genome], truth.contig_length[contig])
            n_contigs[genome] += 1
    longest_fraction = {
        g: (longest[g] / size if size else 0.0) for g, size in truth.genome_size.items()
    }
    fragment_required = {g for g, f in longest_fraction.items() if f <= nc_level}

    # Best bin per genome: the bin holding most of that genome's bp.
    genome_bins: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    kept_labels = {b["bin"] for b in per_bin}
    for contig, label in binning.items():
        genome = truth.contig_genome[contig]
        if label in kept_labels and genome != UNKNOWN_GENOME:
            genome_bins[genome][label] += truth.contig_length[contig]
    purity_of = {b["bin"]: b["purity"] for b in per_bin}
    per_genome = []
    for genome in truth.genomes:
        bins = genome_bins.get(genome, {})
        best, best_bp = max(bins.items(), key=lambda kv: (kv[1], kv[0])) if bins else (None, 0)
        per_genome.append(
            {
                "genome": genome,
                "size": truth.genome_size[genome],
                "contigs": n_contigs[genome],
                "longest_contig_fraction": longest_fraction[genome],
                "best_bin": best,
                "best_completeness": best_bp / truth.genome_size[genome],
                "best_bin_purity": purity_of.get(best) if best else None,
            }
        )

    assigned_bp = sum(b["bp"] for b in per_bin)
    majority_total = sum(b["majority_bp"] for b in per_bin)
    counts = {name: len(genomes) for name, genomes in recovered.items()}
    return {
        "protocol": {
            "min_bin_bp": min_bin_bp,
            "min_contig_bp": min_contig_bp,
            "split_separator": split_separator,
            "genome_size_source": truth.genome_size_source,
            "thresholds": "completeness > c and contamination < x (strict)",
        },
        "genomes_total": len(truth.genomes),
        "truth_bp": truth.total_bp,
        "bins_scored": len(per_bin),
        "bins_discarded_small": discarded,
        "assigned_bp": assigned_bp,
        "assigned_fraction": assigned_bp / truth.total_bp if truth.total_bp else 0.0,
        "bp_weighted_purity": majority_total / assigned_bp if assigned_bp else 0.0,
        "recovered": counts,
        "nc": counts[HEADLINE["nc"]],
        "nc_multi_contig": len(nc_multi),
        "nc_single_contig": counts[HEADLINE["nc"]] - len(nc_multi),
        "nc_fragment_required": len(recovered[HEADLINE["nc"]] & fragment_required),
        "genomes_fragment_required": len(fragment_required),
        "mq": counts[HEADLINE["mq"]],
        "per_bin": per_bin,
        "per_genome": per_genome,
    }


def summary(report: dict) -> dict:
    """The compact part of a report that goes into the run log."""
    keys = (
        "nc",
        "nc_single_contig",
        "nc_multi_contig",
        "nc_fragment_required",
        "genomes_fragment_required",
        "mq",
        "recovered",
        "genomes_total",
        "bins_scored",
        "assigned_fraction",
        "bp_weighted_purity",
        "protocol",
    )
    return {k: report[k] for k in keys}
