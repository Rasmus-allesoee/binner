"""binbench.relabel and Truth.with_rebuilt: truth for contigs a run made (E077)."""

import numpy as np

from binbench.metrics import evaluate
from binbench.relabel import decide, label_contigs
from binbench.truth import Truth


def _seq(rng, n):
    return "".join(rng.choice(list("ACGT"), size=n))


def test_decide_follows_e066s_rules():
    assert decide(1000, {"g1": [(0, 1000, 990, 2)]}) == "g1"
    assert decide(1000, {"g1": [(0, 500, 495, 1)]}) == ""  # half covered: unaligned
    # two genomes cover it within one edit: ambiguous
    assert decide(1000, {"g1": [(0, 1000, 990, 2)], "g2": [(0, 1000, 990, 3)]}) == ""
    assert decide(1000, {"g1": [(0, 1000, 990, 2)], "g2": [(0, 1000, 980, 9)]}) == "g1"


def test_label_contigs_aligns_each_sample_to_its_own_gold_contigs(tmp_path):
    rng = np.random.default_rng(5)
    g1, g2 = _seq(rng, 9000), _seq(rng, 9000)
    gold = tmp_path / "gold.fa"
    gold.write_text(f">S1C1\n{g1[:5000]}\n>S1C2\n{g1[5000:]}\n>S1C3\n{g2}\n>S2C1\n{g2}\n")
    truth = tmp_path / "gold-truth.tsv"
    truth.write_text("contig_id\tgenome_id\tlength\nS1C1\tG1\t5000\nS1C2\tG1\t4000\n"
                     "S1C3\tG2\t9000\nS2C1\tG2\t9000\n")  # fmt: skip
    new = tmp_path / "new.fa"
    chimera = g1[1000:3000] + g2[1000:3000]
    new.write_text(f">S1CR0.0\n{g1[2000:7000]}\n>S1CR0.1\n{chimera}\n>S2CR1.0\n{g2[100:4100]}\n")
    labels, lengths = label_contigs(new, gold, truth, "C")
    assert labels == {"S1CR0.0": "G1", "S1CR0.1": "", "S2CR1.0": "G2"}
    assert lengths["S1CR0.1"] == 4000


def test_rebuilt_contigs_do_not_change_genome_sizes_and_completeness_is_capped():
    truth = Truth({"S1C1": "G1", "S1C2": "G1", "S1C3": "G2"},
                  {"S1C1": 600, "S1C2": 400, "S1C3": 1000}, {"G1": 1000, "G2": 1000},
                  "assembly")  # fmt: skip
    rebuilt = truth.with_rebuilt({"S1CR0.0": "G1", "S1CR0.1": "G3"},
                                 {"S1CR0.0": 1100, "S1CR0.1": 50})  # fmt: skip
    split, _ = rebuilt.by_sample("C")
    assert split.genome_size == {"S1|G1": 1000, "S1|G2": 1000}
    assert split.contig_genome["S1CR0.1"] == ""  # a genome the sample's contigs never held
    report = evaluate({"S1CR0.0": "a", "S1CR0.1": "a", "S1C3": "b"}, rebuilt, split_separator="C")
    a = next(b for b in report["per_bin"] if b["bin"] == "a|S1")
    assert a["completeness"] == 1.0 and a["purity"] == 1100 / 1150
