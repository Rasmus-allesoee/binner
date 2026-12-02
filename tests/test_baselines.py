"""binbench.baselines: input adapters, output readers and the runner, with a fake pixi.

The fake `pixi` runs each command with fake tools first on PATH. Every fake tool
records its arguments and writes output in that tool's own format, so the runner's
command lines, SemiBin2's step script and the bin conversion are tested without
installing any binner.
"""

import gzip
import json
import random
import sys
import textwrap

import pytest

from binbench.baselines import (
    TOOLS,
    filter_fasta,
    read_fasta_bins,
    read_table_bins,
    run_baseline,
    vamb_abundance,
)
from binbench.cli import main as binbench_main
from binbench.datasets import load_registry

CONTIGS = {"S1C0": 3000, "S1C1": 500, "S2C0": 3000, "S2C1": 1500}
TRUTH = {"S1C0": "g1", "S1C1": "g1", "S2C0": "g2", "S2C1": "g2"}

FAKE_PIXI = textwrap.dedent(
    """\
    import json, os, subprocess, sys
    args = sys.argv[1:]
    if args[0] == "list":
        env = args[args.index("-e") + 1]
        pkg = {"semibin2": "semibin"}.get(env, env)
        print(json.dumps([{"name": pkg, "version": "9.9", "build": "fake_0"}]))
        sys.exit(0)
    cmd = args[args.index("--") + 1:]
    with open(os.environ["FAKE_PIXI_LOG"], "a") as handle:
        handle.write(json.dumps(cmd) + "\\n")
    env = dict(os.environ, PATH=os.environ["FAKE_BIN"] + os.pathsep + os.environ["PATH"])
    sys.exit(subprocess.run(cmd, env=env).returncode)
    """
)

FAKE_TOOL = textwrap.dedent(
    """\
    import gzip, json, os, pathlib, sys
    tool, cmd = pathlib.Path(sys.argv[0]).name, sys.argv[1:]
    with open(os.environ["FAKE_TOOL_LOG"], "a") as handle:
        handle.write(json.dumps([tool, *cmd]) + "\\n")
    def opt(flag):
        return cmd[cmd.index(flag) + 1]
    if tool == "fail":
        sys.exit(3)
    if tool == "metabat2":
        prefix = opt("-o")
        for n, contigs in ((1, ["S1C0", "S2C0"]), (2, ["S2C1"])):
            with open(f"{prefix}.{n}.fa", "w") as out:
                out.write("".join(f">{c} depth info\\nACGT\\n" for c in contigs))
    elif tool == "vamb":
        out = pathlib.Path(opt("--outdir"))
        out.mkdir()
        (out / "vae_clusters_unsplit.tsv").write_text(
            "clustername\\tcontigname\\nv1\\tS1C0\\nv1\\tS2C0\\nv2\\tS2C1\\n")
    elif tool == "SemiBin2" and cmd[0] == "single_easy_bin":
        out = pathlib.Path(opt("-o"))
        (out / "output_prerecluster_bins").mkdir(parents=True)
        (out / "contig_bins.tsv").write_text("contig\\tbin\\nS1C0\\t2\\nS2C1\\t2\\n")
        (out / "output_prerecluster_bins" / "SemiBin_2.fa").write_text(">S1C0\\nACGT\\n")
    elif tool == "SemiBin2" and cmd[0] == "generate_sequence_features_multi":
        samples = pathlib.Path(opt("-o")) / "samples"
        for sample in ("S1", "S2"):
            (samples / sample).mkdir(parents=True)
            (samples / f"{sample}.fa").write_text(">0\\nACGT\\n")
            for name in ("data.csv", "data_split.csv"):
                (samples / sample / name).write_text("x\\n")
    elif tool == "SemiBin2" and cmd[0] == "train_self":
        assert pathlib.Path(opt("--data")).exists() and pathlib.Path(opt("--data-split")).exists()
        (pathlib.Path(opt("-o")) / "model.pt").write_text("model")
        print("trained", opt("-o"))
    elif tool == "SemiBin2" and cmd[0] == "bin_short":
        out = pathlib.Path(opt("-o"))
        assert pathlib.Path(opt("-i")).exists() and pathlib.Path(opt("--model")).exists()
        rows = {"S1": [("0", "0"), ("1", "-1")], "S2": [("0", "4"), ("1", "4")]}[out.name]
        (out / "output_prerecluster_bins").mkdir()
        (out / "contig_bins.tsv").write_text(
            "contig\\tbin\\n" + "".join(f"{c}\\t{b}\\n" for c, b in rows))
        with gzip.open(out / "output_prerecluster_bins" / "SemiBin_7.fa.gz", "wt") as fa:
            fa.write("".join(f">{c}\\nACGT\\n" for c, _ in rows))
    elif tool == "run_comebin.sh":
        res = pathlib.Path(opt("-o")) / "comebin_res"
        res.mkdir(parents=True)
        (res / "comebin_res.tsv").write_text("S1C0\\tgroup1\\nS2C0\\tgroup1\\nS2C1\\tgroup2\\n")
    else:
        sys.exit(f"fake {tool}: unexpected arguments {cmd}")
    """
)


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    cards, data = tmp_path / "cards", tmp_path / "data"
    for name in ("cards", "results", "runs"):
        (tmp_path / name).mkdir()
    rng = random.Random(1)
    # (id, BAMs, split-contig depth files, multi-split)
    for ds_id, bams, split_files, multi in (
        ("toy-ms", True, 0, True),
        ("toy-nobam", False, 0, True),
        ("toy-split", False, 5, True),
        ("toy-mam", False, 5, False),
        ("toy-split4", False, 4, True),
    ):
        files = "{contigs: contigs.fna.gz, depth: depth.tsv, truth: truth.tsv"
        files += ", bams: bam" if bams else ""
        files += ", split_depth: split_depth}" if split_files else "}"
        protocol = "{min_bin_bp: 0, split_separator: C}" if multi else "{min_bin_bp: 0}"
        (cards / f"{ds_id}.yaml").write_text(
            f"id: {ds_id}\ntitle: toy\nrole: dev\nstatus: ready\nkind: simulated\n"
            f"source: {{}}\nhistory: synthetic\nfiles: {files}\nprotocol: {protocol}\n"
        )
        folder = data / ds_id
        folder.mkdir(parents=True)
        with gzip.open(folder / "contigs.fna.gz", "wt") as out:
            for contig, length in CONTIGS.items():
                seq = "".join(rng.choice("ACGT") for _ in range(length))
                out.write(f">{contig}\n{seq[:700]}\n{seq[700:]}\n")
        (folder / "depth.tsv").write_text(
            "contig_id\tS1\tS2\n" + "".join(f"{c}\t5.0\t1.0\n" for c in CONTIGS)
        )
        (folder / "truth.tsv").write_text(
            "contig_id\tgenome_id\tlength\n"
            + "".join(f"{c}\t{TRUTH[c]}\t{n}\n" for c, n in CONTIGS.items())
        )
        if split_files:
            (folder / "split_depth").mkdir()
            for n in range(1, split_files + 1):
                (folder / "split_depth" / f"S{n}.tsv.gz").write_bytes(gzip.compress(b"S1C0_1\t1\n"))
        if bams:
            (folder / "bam").mkdir()
            for sample in ("S1", "S2"):
                (folder / "bam" / f"{sample}.bam").write_bytes(b"")
                (folder / "bam" / f"{sample}.bam.bai").write_bytes(b"")
    fake_bin = tmp_path / "fake_bin"
    fake_bin.mkdir()
    for name, body in [("pixi", FAKE_PIXI)] + [
        (tool, FAKE_TOOL) for tool in ("metabat2", "vamb", "SemiBin2", "run_comebin.sh", "fail")
    ]:
        (fake_bin / name).write_text(f"#!{sys.executable}\n{body}")
        (fake_bin / name).chmod(0o755)
    monkeypatch.setenv("PIXI_EXE", str(fake_bin / "pixi"))
    monkeypatch.setenv("FAKE_BIN", str(fake_bin))
    monkeypatch.setenv("FAKE_PIXI_LOG", str(tmp_path / "calls.jsonl"))
    monkeypatch.setenv("FAKE_TOOL_LOG", str(tmp_path / "tools.jsonl"))
    monkeypatch.setenv("BINNER_DATASETS", str(cards))
    monkeypatch.setenv("BINNER_DATA", str(data))
    monkeypatch.setenv("BINNER_RESULTS", str(tmp_path / "results"))
    monkeypatch.setenv("BINNER_RUNS", str(tmp_path / "runs"))
    return tmp_path


def calls(tmp_path, name="calls"):
    lines = (tmp_path / f"{name}.jsonl").read_text().splitlines()
    return [json.loads(line) for line in lines]


def bins(path):
    lines = path.read_text().splitlines()
    assert lines[0] == "contig_id\tbin_id"
    return dict(line.split("\t") for line in lines[1:])


def test_vamb_abundance_renames_only_the_first_header_field(tmp_path):
    depth = tmp_path / "depth.tsv"
    depth.write_text("contig_id\tS1\tS2\nS1C0\t1.5\t0\n")
    vamb_abundance(depth, tmp_path / "abundance.tsv")
    assert (tmp_path / "abundance.tsv").read_text() == "contigname\tS1\tS2\nS1C0\t1.5\t0\n"


def test_filter_fasta_keeps_contigs_strictly_longer(tmp_path):
    src = tmp_path / "in.fna"
    src.write_text(">a x\n" + "A" * 600 + "\n" + "C" * 401 + "\n>b\n" + "G" * 1000 + "\n>c\nT\n")
    assert filter_fasta(src, tmp_path / "out.fna", 1000) == (1, 3)
    assert (tmp_path / "out.fna").read_text() == ">a\n" + "A" * 600 + "C" * 401 + "\n"


def test_read_fasta_bins(tmp_path):
    (tmp_path / "bin.1.fa").write_text(">c1 note\nAC\n>c2\nGT\n")
    with gzip.open(tmp_path / "bin.2.fa.gz", "wt") as out:
        out.write(">c3\nAC\n")
    assert read_fasta_bins(tmp_path, "bin.*", prefix="S1C") == {
        "S1Cc1": "bin.1", "S1Cc2": "bin.1", "S1Cc3": "bin.2"
    }  # fmt: skip
    (tmp_path / "bin.3.fa").write_text(">c1\nAC\n")
    with pytest.raises(ValueError, match="two bins"):
        read_fasta_bins(tmp_path, "bin.*")


def test_read_table_bins_named_and_numbered(tmp_path):
    named = tmp_path / "named.tsv"
    named.write_text("bin\tcontig\n3\tc1\n-1\tc2\n")
    assert read_table_bins(named, "contig", "bin", prefix="S1C", bin_prefix="S1_") == {
        "S1Cc1": "S1_3"
    }
    numbered = tmp_path / "numbered.tsv"
    numbered.write_text("c1\tgroup0\nc2\tgroup1\n")
    assert read_table_bins(numbered, 0, 1) == {"c1": "group0", "c2": "group1"}


EXPECTED = {
    "metabat2": {"S1C0": "bin.1", "S2C0": "bin.1", "S2C1": "bin.2"},
    "vamb": {"S1C0": "v1", "S2C0": "v1", "S2C1": "v2"},
    "semibin2": {"S1C0": "S1_0", "S2C0": "S2_4", "S2C1": "S2_4"},
    "comebin": {"S1C0": "group1", "S2C0": "group1", "S2C1": "group2"},
}


@pytest.mark.parametrize("tool", sorted(TOOLS))
def test_run_baseline_converts_each_tool(workspace, tool):
    ds = load_registry()["toy-ms"]
    out = workspace / "out" / tool
    record = run_baseline(tool, ds, out, threads=4, commit="abc")
    assert bins(out / "bins.tsv") == EXPECTED[tool]
    assert record["exit_code"] == 0 and record["version"] == "9.9 (fake_0)"
    assert record["binnings"]["bins"]["contigs"] == 3
    saved = json.loads((out / "baseline.json").read_text())
    assert saved["command"] == record["command"] == calls(workspace)[-1]
    assert saved["binbench_commit"] == "abc" and saved["threads"] == 4
    assert not (out / "work").exists()


def test_tool_command_lines(workspace):
    ds = load_registry()["toy-ms"]
    for tool in sorted(TOOLS):
        run_baseline(tool, ds, workspace / "out" / tool, threads=4)
    cmd = dict(zip(sorted(TOOLS), calls(workspace), strict=True))
    assert "--cvExt" in cmd["metabat2"] and cmd["metabat2"][
        cmd["metabat2"].index("-a") + 1
    ].endswith("depth.tsv")
    assert cmd["vamb"][-2:] == ["-o", "C"]  # binsplit on the card's separator
    assert cmd["semibin2"][:2] == ["bash", "-c"]  # SemiBin2's documented steps, see below
    comebin = cmd["comebin"]
    assert comebin[comebin.index("-p") + 1].endswith("/bam") and comebin[-2:] == ["-d", "cpu"]


def test_comebin_gets_contigs_longer_than_1kb_by_default(workspace):
    out = workspace / "out"
    record = run_baseline("comebin", load_registry()["toy-ms"], out, threads=1)
    fasta = record["command"][record["command"].index("-a") + 1]
    assert fasta.endswith("contigs.min1001.fna")
    assert record["contigs_filtered"] == {"min_bp": 1001, "kept": 3, "read": 4}
    assert record["min_contig"].startswith("longer than 1,000 bp")


def test_comebin_min_contig_override(workspace):
    out = workspace / "out"
    record = run_baseline("comebin", load_registry()["toy-ms"], out, threads=1, min_contig_bp=2000)
    assert record["command"][record["command"].index("-a") + 1].endswith("contigs.min2000.fna")
    assert record["contigs_filtered"] == {"min_bp": 2000, "kept": 2, "read": 4}
    assert record["min_contig"] == "at least 2,000 bp (--min-contig; filtered here)"
    assert json.loads((out / "baseline.json").read_text())["contigs_filtered"]["kept"] == 2


def test_min_contig_refused_for_tools_with_their_own_rule(workspace):
    with pytest.raises(SystemExit, match="own length rule"):
        run_baseline(
            "vamb", load_registry()["toy-ms"], workspace / "out", threads=1, min_contig_bp=2000
        )
    assert not (workspace / "out").exists()


def test_cli_baseline_min_contig(workspace):
    out = workspace / "out"
    args = ["baseline", "--tool", "comebin", "--dataset", "toy-ms", "--out", str(out)]
    assert binbench_main([*args, "--min-contig", "2000"]) == 0
    assert json.loads((out / "baseline.json").read_text())["contigs_filtered"]["min_bp"] == 2000


def test_semibin2_runs_its_documented_steps_per_sample(workspace):
    out = workspace / "out"
    run_baseline("semibin2", load_registry()["toy-ms"], out, threads=12)
    steps = [c for c in calls(workspace, "tools") if c[0] == "SemiBin2"]
    features = steps[0]
    assert features[1] == "generate_sequence_features_multi" and features[-2:] == ["-t", "12"]
    assert features[features.index("-s") + 1] == "C"
    bam_args = features[features.index("-b") + 1 : features.index("-s")]
    assert [p.rsplit("/", 1)[1] for p in bam_args] == ["S1.bam", "S2.bam"]
    for sample in ("S1", "S2"):
        train = next(c for c in steps if c[1] == "train_self" and c[-5].endswith(sample))
        assert train[-4:] == ["-t", "3", "--engine", "cpu"]
        binning = next(c for c in steps if c[1] == "bin_short" and c[3].endswith(f"{sample}.fa"))
        assert "--write-pre-reclustering-bins" in binning and binning[-2:] == ["--engine", "cpu"]
        assert binning[binning.index("-t") + 1] == "6"  # 12 threads over 2 samples at once
    for sample in ("S1", "S2"):  # both steps log to the sample's own file
        assert "trained" in (out / "tool" / "semibin2" / "samples" / f"{sample}.log").read_text()
    log = (out / "tool.log").read_text()
    assert "trained" in log and "== " in log  # each sample's log ends up in tool.log
    assert bins(out / "bins.tsv") == EXPECTED["semibin2"]


def test_semibin2_prerecluster_bins(workspace):
    out = workspace / "out"
    run_baseline("semibin2", load_registry()["toy-ms"], out, threads=1)
    assert bins(out / "bins_prerecluster.tsv") == {
        c: f"{c[:2]}_SemiBin_7" for c in ("S1C0", "S1C1", "S2C0", "S2C1")
    }


def test_tools_needing_bams_refuse_without_them(workspace):
    ds = load_registry()["toy-nobam"]
    with pytest.raises(SystemExit, match="needs BAM files"):
        run_baseline("comebin", ds, workspace / "out" / "comebin", threads=1)
    for ds_id in ("toy-nobam", "toy-split4"):  # SemiBin2 also takes 5 or more depth files
        with pytest.raises(SystemExit, match="SemiBin2 needs BAM files or split-contig depth"):
            run_baseline("semibin2", load_registry()[ds_id], workspace / "out" / ds_id, threads=1)


def test_semibin2_uses_split_contig_depth_without_bams(workspace):
    out = workspace / "out"
    record = run_baseline("semibin2", load_registry()["toy-split"], out, threads=12)
    features = next(
        c for c in calls(workspace, "tools") if c[1] == "generate_sequence_features_multi"
    )
    assert "-b" not in features
    depth = features[features.index("-a") + 1 : features.index("-s")]
    assert [p.rsplit("/", 1)[1] for p in depth] == [f"S{n}.tsv.gz" for n in range(1, 6)]
    assert len(record["inputs"]["split_depth"]) == 5 and record["inputs"]["bams"] == []
    assert bins(out / "bins.tsv") == EXPECTED["semibin2"]


def test_ignore_bams_makes_semibin2_use_split_contig_depth(workspace, tmp_path):
    # toy-ms has BAMs; with split depth too, --ignore-bams picks the depth route.
    folder = workspace / "data" / "toy-ms" / "split_depth"
    folder.mkdir()
    for n in range(1, 6):
        (folder / f"S{n}.tsv.gz").write_bytes(gzip.compress(b"S1C0_1\t1\n"))
    card = workspace / "cards" / "toy-ms.yaml"
    card.write_text(card.read_text().replace("bams: bam}", "bams: bam, split_depth: split_depth}"))
    out = workspace / "out"
    args = ["baseline", "--tool", "semibin2", "--dataset", "toy-ms", "--out", str(out)]
    assert binbench_main([*args, "--ignore-bams"]) == 0
    features = next(
        c for c in calls(workspace, "tools") if c[1] == "generate_sequence_features_multi"
    )
    assert "-a" in features and "-b" not in features
    record = json.loads((out / "baseline.json").read_text())
    assert record["inputs"]["ignore_bams"] is True and record["inputs"]["bams"] == []


def test_semibin2_single_sample_with_split_contig_depth(workspace):
    out = workspace / "out"
    run_baseline("semibin2", load_registry()["toy-mam"], out, threads=4)
    cmd = calls(workspace, "tools")[-1]
    assert cmd[:2] == ["SemiBin2", "single_easy_bin"] and "-b" not in cmd
    assert len(cmd[cmd.index("-a") + 1 : cmd.index("-o")]) == 5
    assert "--self-supervised" in cmd and "--write-pre-reclustering-bins" in cmd
    assert bins(out / "bins.tsv") == {"S1C0": "2", "S2C1": "2"}
    assert bins(out / "bins_prerecluster.tsv") == {"S1C0": "SemiBin_2"}


def test_failed_tool_keeps_its_record(workspace, monkeypatch):
    from binbench import baselines

    tool = baselines.TOOLS["metabat2"]
    broken = baselines.Tool(
        "metabat2", tool.env, tool.package, lambda *a: ["fail"], tool.collect, ""
    )
    monkeypatch.setitem(baselines.TOOLS, "metabat2", broken)
    out = workspace / "out"
    with pytest.raises(SystemExit, match="exit code 3"):
        run_baseline("metabat2", load_registry()["toy-ms"], out, threads=1)
    assert json.loads((out / "baseline.json").read_text())["exit_code"] == 3
    with pytest.raises(SystemExit, match="exists"):
        run_baseline("metabat2", load_registry()["toy-ms"], out, threads=1)


def test_cli_baseline_then_eval_keeps_the_tool_record(workspace):
    out = workspace / "out"
    assert (
        binbench_main(["baseline", "--tool", "vamb", "--dataset", "toy-ms", "--out", str(out)]) == 0
    )
    assert (
        binbench_main(
            [
                "eval",
                "--dataset",
                "toy-ms",
                "--bins",
                str(out / "bins.tsv"),
                "--tool-meta",
                str(out / "baseline.json"),
                "--label",
                "vamb",
            ]
        )  # fmt: skip
        == 0
    )
    record = json.loads((workspace / "results" / "runs.jsonl").read_text().splitlines()[-1])
    assert record["tool"]["tool"] == "vamb" and record["metrics"]["bins_scored"] == 3
    with pytest.raises(SystemExit, match="--upload needs"):
        binbench_main(
            ["baseline", "--tool", "vamb", "--dataset", "toy-ms", "--out", str(out / "x"),
             "--upload"]
        )  # fmt: skip
