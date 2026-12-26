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

- by the recovering bin: `nc_multi_contig` counts NC genomes recovered by some
  bin holding several of their contigs; `nc_single_contig` is the rest;
- by the genome: a genome copy is *fragment-required* when its longest contig
  is at most 90% of its size, so that no single contig could be NC.
  `nc_fragment_required` counts NC genomes recovered from such a copy, and
  `genomes_fragment_required` counts genomes with at least one such copy.

Multi-sample "multi-split" binning (VAMB-style) clusters the concatenated
per-sample assemblies and then splits every bin by sample. Pass the separator
between sample name and contig name (e.g. "C" for ids like "S1C123"). Then:

- bins are split by sample before scoring (and before the bin-size floor);
- each genome is scored per sample: the sample's copy of genome g is the
  genome "S1|g", sized from that sample's contigs only (`Truth.by_sample`), so
  a per-sample bin can reach 100% of it;
- `nc`, `mq` and `recovered` count *distinct* genomes, recovered at that level
  in any sample, as SemiBin2 ("distinct strains"), VAMB and GenomeFace do;
- `nc_genome_sample_pairs`, `mq_genome_sample_pairs` count genome-sample pairs,
  out of `genome_sample_pairs_total` (all three are None without a split);
- fragment-required is a property of each sample's copy: a genome counts in
  `nc_fragment_required` only if it is NC in a sample where its copy there is
  fragment-required. Being NC from one long contig in another sample does not
  count.

Without a separator every genome is one copy and both readings coincide.

`quality_sum` (E069) has no cliff: for each distinct genome, the best score
completeness - 5 x contamination over the bins whose majority genome it is (any
sample), floored at 0, summed over genomes. It is in genome units (a perfect bin
adds 1), so a mechanism that raises bins from 85% to 89% shows here and not in NC.
Contig-level details remain available in the report (per-bin and per-genome
tables, with a `sample` column) for diagnostics, for example by length stratum.

`min_contig_bp` restricts the scored universe to contigs of at least that length
(see `Truth.restrict`): shorter contigs leave both the truth and the binning.
`evaluate_universes` scores the headline universe and a secondary floor (for
example all contigs and contigs >= 2,000 bp) in one call.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping

from binbench.truth import UNKNOWN_GENOME, Truth, sample_of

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
    return {contig: f"{label}|{sample_of(contig, separator)}" for contig, label in binning.items()}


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
    With `split_separator`, bins are split by sample and genomes are scored per
    sample (see the module docstring). Bins smaller than `min_bin_bp` (after any
    sample split) are discarded before scoring, as most published comparisons do.
    Contigs in the binning that are absent from the truth raise ValueError: a
    dataset's truth must cover every contig that can be binned.
    """
    missing = [c for c in binning if c not in truth.contig_genome]
    if missing:
        raise ValueError(f"{len(missing)} binned contigs are not in the truth, e.g. {missing[0]!r}")
    if min_contig_bp > 0:
        truth = truth.restrict(min_contig_bp)
        binning = {c: b for c, b in binning.items() if c in truth.contig_length}
    # `origin` maps each scored genome key to its (sample, genome); keys are
    # per-sample ("S1|g") with a split and plain genome ids without one.
    origin: dict[str, tuple[str | None, str]]
    if split_separator:
        truth, origin = truth.by_sample(split_separator)
        binning = split_by_sample(binning, split_separator)
    else:
        origin = {g: (None, g) for g in truth.genome_size}

    def distinct(keys: Iterable[str]) -> set[str]:
        return {origin[k][1] for k in keys}

    members: dict[str, list[str]] = defaultdict(list)
    for contig, label in binning.items():
        members[label].append(contig)

    per_bin = []
    majority_of: dict[str, str] = {}  # bin label -> majority genome key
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
            majority_of[label] = majority
        else:
            majority, majority_bp = None, 0
        purity = majority_bp / size if size else 0.0
        completeness = majority_bp / truth.genome_size[majority] if majority else 0.0
        if truth.rebuilt:  # rebuilt contigs may hold more of a genome than its assembled bp
            completeness = min(completeness, 1.0)
        per_bin.append(
            {
                "bin": label,
                "sample": sample_of(contigs[0], split_separator) if split_separator else None,
                "contigs": len(contigs),
                "bp": size,
                "majority_genome": origin[majority][1] if majority else None,
                "majority_bp": majority_bp,
                "majority_contigs": n_by_genome[majority] if majority else 0,
                "unknown_bp": unknown_bp,
                "purity": purity,
                "completeness": completeness,
            }
        )

    # Recovery per genome key (per sample with a split), then distinct genomes.
    recovered_keys: dict[str, set[str]] = {name: set() for name, _, _ in LEVELS}
    nc_multi_keys: set[str] = set()  # recovered NC by a bin holding >1 of their contigs
    for b in per_bin:
        key = majority_of.get(b["bin"])
        if key is None:
            continue
        contamination = 1.0 - b["purity"]
        for name, comp_t, cont_t in LEVELS:
            if b["completeness"] > comp_t and contamination < cont_t:
                recovered_keys[name].add(key)
                if name == HEADLINE["nc"] and b["majority_contigs"] > 1:
                    nc_multi_keys.add(key)
    recovered = {name: distinct(keys) for name, keys in recovered_keys.items()}
    nc_keys = recovered_keys[HEADLINE["nc"]]
    best_quality: dict[str, float] = {}  # genome -> its best completeness - 5 x contamination
    for b in per_bin:
        key = majority_of.get(b["bin"])
        if key is not None:
            genome = origin[key][1]
            q = b["completeness"] - 5 * (1.0 - b["purity"])
            best_quality[genome] = max(best_quality.get(genome, 0.0), q)
    nc_multi = distinct(nc_multi_keys)

    # Per genome copy: can a single contig of it be NC at all?
    nc_level = {name: comp for name, comp, _ in LEVELS}[HEADLINE["nc"]]
    longest: dict[str, int] = defaultdict(int)
    n_contigs: dict[str, int] = defaultdict(int)
    for contig, key in truth.contig_genome.items():
        if key != UNKNOWN_GENOME:
            longest[key] = max(longest[key], truth.contig_length[contig])
            n_contigs[key] += 1
    longest_fraction = {
        k: (longest[k] / size if size else 0.0) for k, size in truth.genome_size.items()
    }
    fragment_required = {k for k, f in longest_fraction.items() if f <= nc_level}

    # Best bin per genome copy: the bin holding most of its bp.
    genome_bins: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    kept_labels = {b["bin"] for b in per_bin}
    for contig, label in binning.items():
        key = truth.contig_genome[contig]
        if label in kept_labels and key != UNKNOWN_GENOME:
            genome_bins[key][label] += truth.contig_length[contig]
    purity_of = {b["bin"]: b["purity"] for b in per_bin}
    per_genome = []
    for key in truth.genomes:
        bins = genome_bins.get(key, {})
        best, best_bp = max(bins.items(), key=lambda kv: (kv[1], kv[0])) if bins else (None, 0)
        sample, genome = origin[key]
        per_genome.append(
            {
                "genome": genome,
                "sample": sample,
                "size": truth.genome_size[key],
                "contigs": n_contigs[key],
                "longest_contig_fraction": longest_fraction[key],
                "best_bin": best,
                "best_completeness": best_bp / truth.genome_size[key],
                "best_bin_purity": purity_of.get(best) if best else None,
            }
        )

    split = bool(split_separator)
    assigned_bp = sum(b["bp"] for b in per_bin)
    majority_total = sum(b["majority_bp"] for b in per_bin)
    counts = {name: len(genomes) for name, genomes in recovered.items()}
    return {
        "protocol": {
            "min_bin_bp": min_bin_bp,
            "min_contig_bp": min_contig_bp,
            "split_separator": split_separator,
            "genome_scope": "per sample, distinct genomes counted" if split else "dataset",
            "genome_size_source": truth.genome_size_source,
            "thresholds": "completeness > c and contamination < x (strict)",
        },
        "genomes_total": len(distinct(truth.genome_size)),
        "genome_sample_pairs_total": len(truth.genome_size) if split else None,
        "truth_bp": truth.total_bp,
        "bins_scored": len(per_bin),
        "bins_discarded_small": discarded,
        "assigned_bp": assigned_bp,
        "assigned_fraction": assigned_bp / truth.total_bp if truth.total_bp else 0.0,
        "bp_weighted_purity": majority_total / assigned_bp if assigned_bp else 0.0,
        "recovered": counts,
        "nc": counts[HEADLINE["nc"]],
        "nc_genome_sample_pairs": len(nc_keys) if split else None,
        "nc_multi_contig": len(nc_multi),
        "nc_single_contig": counts[HEADLINE["nc"]] - len(nc_multi),
        "nc_fragment_required": len(distinct(nc_keys & fragment_required)),
        "genomes_fragment_required": len(distinct(fragment_required)),
        "mq": counts[HEADLINE["mq"]],
        "mq_genome_sample_pairs": len(recovered_keys[HEADLINE["mq"]]) if split else None,
        "quality_sum": round(sum(best_quality.values()), 3),
        "per_bin": per_bin,
        "per_genome": per_genome,
    }


def evaluate_universes(
    binning: Mapping[str, str],
    truth: Truth,
    *,
    min_bin_bp: int = 0,
    split_separator: str | None = None,
    min_contig_bp: int = 0,
    secondary_min_contig_bp: int | None = None,
) -> tuple[dict, dict | None]:
    """Score the headline universe (`min_contig_bp`) and, if set, a secondary floor.

    Returns (headline report, secondary report). The secondary report is None
    when `secondary_min_contig_bp` is None or equals `min_contig_bp`.
    """
    common = {"min_bin_bp": min_bin_bp, "split_separator": split_separator}
    headline = evaluate(binning, truth, min_contig_bp=min_contig_bp, **common)
    if secondary_min_contig_bp is None or secondary_min_contig_bp == min_contig_bp:
        return headline, None
    return headline, evaluate(binning, truth, min_contig_bp=secondary_min_contig_bp, **common)


def summary(report: dict) -> dict:
    """The compact part of a report that goes into the run log."""
    keys = (
        "nc",
        "nc_genome_sample_pairs",
        "nc_single_contig",
        "nc_multi_contig",
        "nc_fragment_required",
        "genomes_fragment_required",
        "mq",
        "mq_genome_sample_pairs",
        "quality_sum",
        "recovered",
        "genomes_total",
        "genome_sample_pairs_total",
        "bins_scored",
        "assigned_fraction",
        "bp_weighted_purity",
        "protocol",
    )
    return {k: report[k] for k in keys}
