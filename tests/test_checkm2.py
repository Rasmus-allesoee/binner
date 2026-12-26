"""binbench.checkm2: CheckM2 scoring of cards without truth (E070), with a fake CheckM2."""

import json
import shutil

import pytest

from binbench import checkm2
from binbench.baselines import Inputs, _semibin2_command
from binbench.cli import main as binbench_main

# Per bin, by its first contig: (completeness, contamination) the fake CheckM2 reports.
QUALITY = {"S1C1": (95.0, 2.0), "S1C3": (92.0, 6.0), "S2C1": (60.0, 3.0), "S2C3": (88.0, 1.0)}


def write_contigs(path, lengths):
    with open(path, "w") as fh:
        for name, length in lengths.items():
            fh.write(f">{name} x\n{'ACGT' * (length // 4)}\n")


def fake_runner(calls):
    def run(bin_dir, out_dir, threads, database):
        out_dir.mkdir(parents=True)
        rows = []
        for fna in sorted(bin_dir.glob("*.fna")):
            first = fna.read_text().split("\n", 1)[0][1:]
            comp, cont = QUALITY.get(first, (30.0, 0.0))
            rows.append(f"{fna.stem}\t{comp}\t{cont}\tGradient Boost (General Model)\t11\t5000")
        calls.append(len(rows))
        header = "\t".join(
            ("Name", "Completeness", "Contamination", "Completeness_Model_Used",
             "Translation_Table_Used", "Genome_Size")
        )  # fmt: skip
        (out_dir / "quality_report.tsv").write_text(header + "\n" + "\n".join(rows) + "\n")
        return out_dir / "quality_report.tsv"

    return run


@pytest.fixture
def cohort(tmp_path):
    lengths = {f"S{s}C{i}": 1000 for s in (1, 2) for i in range(1, 7)}
    contigs = tmp_path / "contigs.fna"
    write_contigs(contigs, lengths)
    db = tmp_path / "db.dmnd"
    db.write_text("fake database")
    return contigs, db


def test_score_splits_by_sample_skips_small_bins_and_caches(cohort, tmp_path):
    contigs, db = cohort
    binning = {
        "S1C1": "a", "S1C2": "a",  # NC
        "S1C3": "b", "S1C4": "b",  # contaminated near miss (MQ)
        "S2C1": "a", "S2C2": "a",  # bin a's sample-2 part: MQ only
        "S2C3": "c", "S2C4": "c",  # incomplete near miss: NC no, MQ yes
        "S2C5": "d",  # under the minimum bin size: not scored
    }  # fmt: skip
    calls = []
    kwargs = dict(min_bin_bp=2000, split_separator="C", cache_dir=tmp_path / "cache", threads=2,
                  database=db, runner=fake_runner(calls), version="1.1.0 (fake)")  # fmt: skip
    report = checkm2.score(contigs, binning, **kwargs)
    s = checkm2.summary(report)
    assert calls == [4] and s["bins"] == 5 and s["bins_scored"] == 4
    assert {r["bin"] for r in report["rows"]} == {"a|S1", "b|S1", "a|S2", "c|S2"}
    assert s["nc"] == 1 and s["mq"] == 4
    assert s["quality_sum"] == pytest.approx((95 - 10 + 92 - 30 + 60 - 15 + 88 - 5) / 100)
    assert s["grid"][">90"] == {"<5": 1, "5-10": 1, ">=10": 0}
    assert s["grid"]["70-90"]["<5"] == 1 and s["grid"]["50-70"]["<5"] == 1
    assert s["nc_per_sample"] == {"S1": 1}
    assert s["bp_scored"] == 8000 and s["assigned_fraction"] == pytest.approx(8000 / 12000)
    assert s["bp_weighted_purity"] is None and s["protocol"]["evaluator"] == "checkm2"
    assert s["protocol"]["database"]["name"] == "db.dmnd"

    # Another binning sharing two bins: CheckM2 runs only on the new one.
    other = {k: v for k, v in binning.items() if not k.startswith("S2")}
    other |= {"S2C1": "z", "S2C2": "z", "S2C3": "z"}
    s2 = checkm2.summary(checkm2.score(contigs, other, **kwargs))
    assert calls == [4, 1] and s2["bins_scored"] == 3 and s2["nc"] == 1

    # A different CheckM2 version does not reuse the cache.
    checkm2.score(contigs, binning, **(kwargs | {"version": "1.0.2"}))
    assert calls == [4, 1, 4]


def test_score_refuses_contigs_missing_from_the_assembly(cohort, tmp_path):
    contigs, db = cohort
    with pytest.raises(ValueError, match="not in"):
        checkm2.score(contigs, {"S9C1": "a"}, min_bin_bp=0, split_separator="C",
                      cache_dir=tmp_path, threads=1, database=db, runner=fake_runner([]),
                      version="x")  # fmt: skip


def test_database_is_required(monkeypatch):
    monkeypatch.delenv("CHECKM2DB", raising=False)
    with pytest.raises(SystemExit, match="CHECKM2DB"):
        checkm2.database_path()


def test_cli_scores_a_card_without_truth_by_checkm2(community, tmp_path, monkeypatch, capsys):
    cards, data = tmp_path / "cards", tmp_path / "data"
    for name in ("cards", "results", "runs"):
        (tmp_path / name).mkdir()
    (cards / "toy-real.yaml").write_text(
        "id: toy-real\ntitle: toy\nrole: dev\nstatus: ready\nkind: real\n"
        "source: {}\nhistory: synthetic\n"
        "files: {contigs: contigs.fna, depth: depth.tsv}\n"
        "protocol: {min_bin_bp: 0, split_separator: C}\n"
    )
    (data / "toy-real").mkdir(parents=True)
    for key in ("contigs", "depth"):
        shutil.copy(community[key], data / "toy-real" / community[key].name)
    db = tmp_path / "db.dmnd"
    db.write_text("fake")
    env = {"BINNER_DATASETS": cards, "BINNER_DATA": data, "CHECKM2DB": db,
           "BINNER_RESULTS": tmp_path / "results", "BINNER_RUNS": tmp_path / "runs"}  # fmt: skip
    for key, value in env.items():
        monkeypatch.setenv(key, str(value))
    calls = []
    monkeypatch.setattr(checkm2, "run_checkm2", fake_runner(calls))
    monkeypatch.setattr(checkm2, "checkm2_version", lambda pixi=None: "1.1.0 (fake)")
    config = tmp_path / "small.yaml"
    config.write_text("min_cluster_size: 5\nmin_bin_bp: 0\n")
    run = ["run", "--dataset", "toy-real", "--config", str(config), "--label", "r"]
    assert binbench_main(run) == 0
    record = json.loads((tmp_path / "results" / "runs.jsonl").read_text().splitlines()[0])
    assert record["metrics"]["evaluator"] == "checkm2" and record["metrics_secondary"] is None
    assert record["metrics"]["bins_scored"] >= 2 and calls
    bins = tmp_path / "runs" / record["run_id"] / "binner" / "bins.tsv"
    assert binbench_main(["eval", "--dataset", "toy-real", "--bins", str(bins), "--label", "e",
                          "--threads", "1"]) == 0  # fmt: skip
    assert len(calls) == 1  # the same bins: all from the cache
    with pytest.raises(SystemExit, match="no truth"):
        binbench_main(["eval", "--dataset", "toy-real", "--bins", str(bins),
                       "--min-contig-bp", "2000"])  # fmt: skip
    capsys.readouterr()
    assert binbench_main(["table", "--dataset", "toy-real"]) == 0
    table = capsys.readouterr().out
    assert "r (CheckM2)" in table and "e (CheckM2)" in table


def test_semibin2_trains_one_sample_per_three_threads(tmp_path):
    depth = [tmp_path / f"S{i}.tsv.gz" for i in range(8)]
    inp = Inputs(contigs=tmp_path / "c.fna", depth=tmp_path / "d.tsv", bams=[],
                 split_depth=depth, separator="C")  # fmt: skip
    script = _semibin2_command(inp, tmp_path, tmp_path, 16, "cpu")[2]
    assert "xargs -P 5 " in script and "bin_short" in script and '-t 3 --write' in script
    script = _semibin2_command(inp, tmp_path, tmp_path, 6, "cpu")[2]
    assert "xargs -P 2 " in script


def test_rebuilt_contigs_are_read_and_keyed_by_their_sequences(cohort, tmp_path):
    # E077: a reassembled run names contigs it made; ids like S1CR0.0 repeat across runs with
    # other sequences, so the extra FASTA's checksum joins the cache key.
    contigs, db = cohort
    extra = tmp_path / "rebuilt.fna"
    write_contigs(extra, {"S1CR0.0": 2000})
    binning = {"S1CR0.0": "a", "S1C3": "b", "S1C4": "b"}
    calls = []
    kwargs = dict(min_bin_bp=0, split_separator="C", cache_dir=tmp_path / "cache", threads=1,
                  database=db, runner=fake_runner(calls), version="x")  # fmt: skip
    report = checkm2.score(contigs, binning, extra_contigs=extra, **kwargs)
    assert {r["bin"]: r["bp"] for r in report["rows"]} == {"a|S1": 2000, "b|S1": 2000}
    assert report["total_bp"] == 12000  # the dataset's own contigs only
    checkm2.score(contigs, binning, extra_contigs=extra, **kwargs)
    assert calls == [2]  # cached
    write_contigs(extra, {"S1CR0.0": 3000})
    checkm2.score(contigs, binning, extra_contigs=extra, **kwargs)
    assert calls == [2, 2]  # new sequences, new key
    with pytest.raises(ValueError, match="both"):
        write_contigs(extra, {"S1C1": 1000})
        checkm2.score(contigs, {"S1C1": "a"}, extra_contigs=extra, **kwargs)
