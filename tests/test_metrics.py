"""Hand-computed checks of the AMBER-style metrics."""

import pytest

from binbench.metrics import evaluate, evaluate_universes, split_by_sample
from binbench.truth import Truth, load_truth


def toy_truth() -> Truth:
    genome = {"c1": "g1", "c2": "g1", "c3": "g1", "c4": "g2", "c5": "g2", "c6": ""}
    length = {"c1": 100, "c2": 100, "c3": 100, "c4": 200, "c5": 100, "c6": 50}
    return Truth(genome, length, {"g1": 300, "g2": 300}, "assembly")


BINNING = {"c1": "A", "c2": "A", "c3": "A", "c4": "B", "c6": "B", "c5": "C"}


def test_counts_and_purity():
    r = evaluate(BINNING, toy_truth())
    bins = {b["bin"]: b for b in r["per_bin"]}
    assert bins["A"]["purity"] == 1.0 and bins["A"]["completeness"] == 1.0
    assert bins["B"]["purity"] == pytest.approx(200 / 250)  # unknown contig c6 is contamination
    assert bins["B"]["completeness"] == pytest.approx(200 / 300)
    assert bins["C"]["completeness"] == pytest.approx(100 / 300)
    assert r["nc"] == 1 and r["mq"] == 1  # only g1 is recovered
    assert r["nc_multi_contig"] == 1 and r["nc_single_contig"] == 0
    assert r["assigned_fraction"] == pytest.approx(650 / 650)
    best = {g["genome"]: g for g in r["per_genome"]}
    assert best["g2"]["best_bin"] == "B"


def test_quality_sum_takes_each_genomes_best_bin():
    # g1: bin A, 1 - 5 x 0 = 1. g2: bin B scores 2/3 - 5 x 0.2 < 0, bin C 1/3 - 0 = 1/3.
    r = evaluate(BINNING, toy_truth())
    assert r["quality_sum"] == pytest.approx(1 + 1 / 3, abs=1e-3)
    assert evaluate({"c4": "B", "c6": "B"}, toy_truth())["quality_sum"] == 0.0  # floored at 0


def test_min_bin_size_discards_before_scoring():
    r = evaluate(BINNING, toy_truth(), min_bin_bp=150)
    assert r["bins_scored"] == 2 and r["bins_discarded_small"] == 1
    assert r["assigned_bp"] == 550
    assert r["bp_weighted_purity"] == pytest.approx(500 / 550)


def test_thresholds_are_strict():
    truth = Truth({"a": "g", "b": "g"}, {"a": 90, "b": 10}, {"g": 100}, "assembly")
    r = evaluate({"a": "X"}, truth)  # completeness exactly 0.90 is not > 0.90
    assert r["nc"] == 0
    single = evaluate({"a": "X"}, Truth({"a": "g"}, {"a": 100}, {"g": 100}, "assembly"))
    assert single["nc_single_contig"] == 1 and single["nc_multi_contig"] == 0
    assert r["recovered"]["comp70_cont05"] == 1


def test_fragment_required_is_a_genome_property():
    # g1: three 100 bp contigs (longest 1/3 of the genome) -> fragment-required.
    # g2: longest contig 200 of 300 bp -> also fragment-required (0.67 <= 0.90).
    r = evaluate(BINNING, toy_truth())
    assert r["genomes_fragment_required"] == 2
    assert r["nc_fragment_required"] == 1  # g1 is NC, and needed its fragments
    genomes = {g["genome"]: g for g in r["per_genome"]}
    assert genomes["g1"]["contigs"] == 3
    assert genomes["g2"]["longest_contig_fraction"] == pytest.approx(200 / 300)
    # A genome whose longest contig is > 90% of it can be NC from one contig.
    truth = Truth({"a": "g", "b": "g"}, {"a": 95, "b": 5}, {"g": 100}, "assembly")
    both = evaluate({"a": "X", "b": "X"}, truth)
    assert both["nc"] == 1 and both["nc_multi_contig"] == 1
    assert both["genomes_fragment_required"] == 0 and both["nc_fragment_required"] == 0


def test_min_contig_bp_restricts_the_scored_universe():
    # Dropping contigs < 150 bp leaves only c4 (g2, 200 bp); g1 has no contigs left.
    r = evaluate(BINNING, toy_truth(), min_contig_bp=150)
    assert r["genomes_total"] == 1 and r["truth_bp"] == 200
    assert r["bins_scored"] == 1 and r["nc"] == 1  # bin B is now pure and complete g2
    assert r["protocol"]["min_contig_bp"] == 150
    with pytest.raises(ValueError):  # unknown contigs are still an error
        evaluate({"zzz": "A"}, toy_truth(), min_contig_bp=150)


def test_restrict_keeps_reference_sizes():
    truth = Truth({"a": "g", "b": "g"}, {"a": 95, "b": 5}, {"g": 1000}, "ref.tsv")
    kept = truth.restrict(10)
    assert kept.genome_size == {"g": 1000} and set(kept.contig_length) == {"a"}
    assert truth.restrict(0) is truth


def test_unknown_contig_is_an_error():
    with pytest.raises(ValueError):
        evaluate({"zzz": "A"}, toy_truth())


def test_multisplit_separates_samples():
    genome = {"S1C1": "g", "S1C2": "g", "S2C1": "g", "S2C2": "g"}
    length = dict.fromkeys(genome, 100)
    # Each sample's assembly holds its own copy of g; the global size covers both.
    truth = Truth(genome, length, {"g": 400}, "assembly")
    split = split_by_sample(dict.fromkeys(genome, "B"), "C")
    assert len(set(split.values())) == 2
    r = evaluate(dict.fromkeys(genome, "B"), truth, split_separator="C")
    assert r["bins_scored"] == 2
    # Each sample's half is a complete copy of g there: one distinct genome, two pairs.
    assert r["nc"] == 1 and r["nc_genome_sample_pairs"] == 2
    assert r["genome_sample_pairs_total"] == 2
    with pytest.raises(ValueError, match="no sample separator"):
        evaluate(
            {"X1": "B"}, Truth({"X1": "g"}, {"X1": 10}, {"g": 10}, "assembly"), split_separator="C"
        )


def multisplit_truth() -> Truth:
    """Three genomes, each present in samples S1 and S2.

    g1: fragmented in both samples (2 x 100 bp each).
    g2: one 300 bp contig in S1; fragmented in S2 (2 x 100 bp).
    g3: one 200 bp contig in S1; fragmented in S2 (2 x 100 bp).
    """
    rows = [
        ("S1C1", "g1", 100), ("S1C2", "g1", 100), ("S2C1", "g1", 100), ("S2C2", "g1", 100),
        ("S1C3", "g2", 300), ("S2C3", "g2", 100), ("S2C4", "g2", 100),
        ("S1C5", "g3", 200), ("S2C5", "g3", 100), ("S2C6", "g3", 100),
        ("S2C7", "", 50),
    ]  # fmt: skip
    genome = {c: g for c, g, _ in rows}
    length = {c: n for c, _, n in rows}
    sizes = {"g1": 400, "g2": 500, "g3": 400}  # global, summed over both samples
    return Truth(genome, length, sizes, "assembly")


# Cluster labels before the split. g1 is NC only in S1; g2 in both samples; g3 only in
# S1, from its single contig there (its fragmented S2 copy is split over bins D and E).
MULTISPLIT_BINS = {
    "S1C1": "A", "S1C2": "A", "S2C1": "A", "S2C2": "B",
    "S1C3": "C", "S2C3": "C", "S2C4": "C",
    "S1C5": "D", "S2C5": "D", "S2C6": "E", "S2C7": "E",
}  # fmt: skip


def test_multisplit_scores_each_genome_per_sample():
    truth = multisplit_truth()
    r = evaluate(MULTISPLIT_BINS, truth, split_separator="C")
    bins = {b["bin"]: b for b in r["per_bin"]}
    # Sized within S1 (200 bp), not over both samples (400 bp): the S1 bin is complete.
    assert bins["A|S1"]["completeness"] == 1.0 and bins["A|S1"]["sample"] == "S1"
    assert bins["A|S1"]["majority_genome"] == "g1"
    assert bins["A|S2"]["completeness"] == pytest.approx(0.5)
    assert r["genomes_total"] == 3 and r["genome_sample_pairs_total"] == 6
    # NC pairs: S1|g1, S1|g2, S2|g2, S1|g3. Distinct genomes: g1, g2, g3.
    assert r["nc"] == 3 and r["nc_genome_sample_pairs"] == 4
    assert r["mq"] == 3 and r["mq_genome_sample_pairs"] == 4  # 50% is not > 50%
    # Multi-contig NC bins: A|S1 (g1) and C|S2 (g2); g3 only from one contig.
    assert r["nc_multi_contig"] == 2 and r["nc_single_contig"] == 1
    # Fragment-required copies: S1|g1, S2|g1, S2|g2, S2|g3. g3 is NC only from its
    # unfragmented S1 copy, so it does not count as an NC fragment-required genome.
    assert r["genomes_fragment_required"] == 3 and r["nc_fragment_required"] == 2
    copies = {(g["sample"], g["genome"]): g for g in r["per_genome"]}
    assert len(copies) == 6 and copies[("S2", "g3")]["size"] == 200
    assert copies[("S1", "g2")]["longest_contig_fraction"] == 1.0
    # Without the split, genomes keep their global sizes and none reaches NC.
    whole = evaluate(MULTISPLIT_BINS, truth)
    assert whole["nc_genome_sample_pairs"] is None and whole["genome_sample_pairs_total"] is None
    assert whole["per_genome"][0]["sample"] is None


def test_by_sample_sizes():
    truth = multisplit_truth()
    per_sample, origin = truth.by_sample("C")
    assert per_sample.genome_size["S1|g1"] == 200 and per_sample.genome_size["S2|g2"] == 200
    assert origin["S2|g3"] == ("S2", "g3") and per_sample.contig_genome["S2C7"] == ""
    # A reference size applies to every sample's copy.
    ref = Truth({"S1C1": "g", "S2C1": "g"}, {"S1C1": 50, "S2C1": 60}, {"g": 100}, "ref.tsv")
    assert ref.by_sample("C")[0].genome_size == {"S1|g": 100, "S2|g": 100}


def test_secondary_universe():
    headline, secondary = evaluate_universes(BINNING, toy_truth(), secondary_min_contig_bp=150)
    assert headline["nc"] == 1 and headline["protocol"]["min_contig_bp"] == 0
    assert headline["recovered"] == evaluate(BINNING, toy_truth())["recovered"]
    # >= 150 bp keeps only c4 (g2), which bin B then holds pure and complete.
    assert secondary["protocol"]["min_contig_bp"] == 150
    assert secondary["genomes_total"] == 1 and secondary["nc"] == 1
    assert evaluate_universes(BINNING, toy_truth())[1] is None
    same = evaluate_universes(BINNING, toy_truth(), min_contig_bp=150, secondary_min_contig_bp=150)
    assert same[1] is None
    # Both universes are split and scored per sample in multi-split mode.
    _, ms = evaluate_universes(
        MULTISPLIT_BINS, multisplit_truth(), split_separator="C", secondary_min_contig_bp=150
    )
    # Only S1C3 (g2, 300 bp) and S1C5 (g3, 200 bp) are left, each complete in S1.
    assert ms["nc"] == 2 and ms["nc_genome_sample_pairs"] == 2 and ms["genomes_total"] == 2


def test_load_truth_formats(tmp_path):
    plain = tmp_path / "t.tsv"
    plain.write_text("contig_id\tgenome_id\tlength\nc1\tg1\t100\nc2\tNA\t5\n")
    t = load_truth(plain)
    assert t.genome_size == {"g1": 100} and t.contig_genome["c2"] == ""
    cami = tmp_path / "gsa_mapping.tsv"
    cami.write_text(
        "@Version:0.9.1\n@SampleID:x\n@@SEQUENCEID\tBINID\tTAXID\t_LENGTH\nc1\tg1\t1\t70\n"
    )
    assert load_truth(cami).contig_length == {"c1": 70}
    nolen = tmp_path / "n.tsv"
    nolen.write_text("contig_id\tgenome_id\nc1\tg1\n")
    assert load_truth(nolen, lengths={"c1": 9}).genome_size == {"g1": 9}
    with pytest.raises(ValueError):
        load_truth(nolen)
