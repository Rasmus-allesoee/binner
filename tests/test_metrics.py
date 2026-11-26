"""Hand-computed checks of the AMBER-style metrics."""

import pytest

from binbench.metrics import evaluate, split_by_sample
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


def test_unknown_contig_is_an_error():
    with pytest.raises(ValueError):
        evaluate({"zzz": "A"}, toy_truth())


def test_multisplit_separates_samples():
    genome = {"S1C1": "g", "S1C2": "g", "S2C1": "g", "S2C2": "g"}
    length = dict.fromkeys(genome, 100)
    # Each sample's assembly holds its own copy of g; assembly-conditional size covers both.
    truth = Truth(genome, length, {"g": 400}, "assembly")
    split = split_by_sample(dict.fromkeys(genome, "B"), "C")
    assert len(set(split.values())) == 2
    r = evaluate(dict.fromkeys(genome, "B"), truth, split_separator="C")
    assert r["bins_scored"] == 2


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
