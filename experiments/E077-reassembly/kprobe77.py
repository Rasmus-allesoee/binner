"""E077 speed round 2 probe: fewer SPAdes k-mer rounds and a lower read cap, on dev samples.

Usage:
  kprobe77.py --contigs C --bins BINS_ASSEMBLED_TSV --reads READS_TSV --samples D10,D20,D24
              --separator C --seed 20 --threads 16 --work WORK --out OUT
              [--configs A=auto:100 B=21,77:100 D=21,77:50] [--refs DIR] [--cache DIR]

The product's stage (binner.reassemble.reassemble_bins) runs on the binning restricted to the
samples' contigs, so every target gets the product's own read set (same noise floor, 100x cap
and seed). Its assembler is replaced: each target's reads go through every config in turn
(SPAdes `--only-assembler`, one thread, `-k` as given or SPAdes' own choice for `auto`, the
pairs thinned at random to `cov` times the bin's length when `cov` < 100), in the stage's own
work folder, as the product would. The first config must be `auto:100` (the product); its
contigs go back to the stage, which checks the probe reproduces the product's choices.

Afterwards each config gets the product's choice: our markers score the original and the
rebuilt bin (rebuilt contigs plus the original's uncovered contigs under 1 kb); the rebuilt one
replaces it if its DAS Tool score is higher, or equal with a higher N50.

Outputs in OUT: bins-<X>.tsv (contig_id, bin_id: the samples' binning with X's replacements),
rebuilt-<X>.fna (X's kept contigs) and probe.json (per target: pairs, per-config seconds, SPAdes
exit code, contigs, before and after scores, replaced; per config: totals).
"""

from __future__ import annotations

import argparse
import json
import random
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import binner.reassemble as ra
from binner.io import read_fasta
from binner.markers import PANELS, find_markers, reference_path
from binner.select import DasToolParams, dastool_score, quality


def parse_configs(items: list[str]) -> dict[str, tuple[str, float]]:
    configs = {}
    for item in items:
        name, spec = item.split("=", 1)
        ks, cov = spec.split(":")
        configs[name] = (ks, float(cov))
    first = next(iter(configs.values()))
    if first != ("auto", 100.0):
        raise SystemExit("the first config must be auto:100 (the product)")
    return configs


def thin(path: Path, n_max: int, seed: int, out: Path) -> int:
    """At most n_max pairs of `path` (8-line records), drawn at random (seeded), to `out`."""
    with open(path) as fh:
        lines = fh.readlines()
    records = ["".join(lines[i : i + 8]) for i in range(0, len(lines), 8)]
    if len(records) > n_max:
        records = random.Random(seed).sample(records, n_max)
    with open(out, "w") as fh:
        fh.writelines(records)
    return len(records)


def run_spades(reads: Path, work: Path, ks: str) -> tuple[list[str], int]:
    shutil.rmtree(work, ignore_errors=True)
    command = ["spades.py", "--only-assembler", "-t", "1", "-m", "32",
               "--12", str(reads), "-o", str(work)]  # fmt: skip
    if ks != "auto":
        command += ["-k", ks]
    log = Path(str(work) + ".log")
    with open(log, "w") as fh:
        code = subprocess.run(command, stdout=fh, stderr=subprocess.STDOUT).returncode
    contigs: list[str] = []
    if code == 0 and (work / "contigs.fasta").exists():
        contigs = [s for _, s in read_fasta(work / "contigs.fasta") if len(s) >= ra.MIN_CONTIG]
    shutil.rmtree(work, ignore_errors=True)
    log.unlink(missing_ok=True)
    return contigs, code


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--contigs", required=True)
    p.add_argument("--bins", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--samples", required=True)
    p.add_argument("--separator", required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--work", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--configs", nargs="+", default=["A=auto:100", "B=21,77:100", "D=21,77:50"])
    p.add_argument("--refs", default=None)
    p.add_argument("--cache", default=None)
    p.add_argument("--markers", default="semibin2-107")
    args = p.parse_args()

    configs = parse_configs(args.configs)
    samples = args.samples.split(",")
    sep = args.separator
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    work = Path(args.work)
    if args.refs is None or args.cache is None:
        from binbench.datasets import cache_dir, refs_dir

        args.refs = args.refs or str(refs_dir())
        args.cache = args.cache or str(cache_dir())
    panel = PANELS[args.markers]
    hmm = reference_path(panel, args.refs)

    binning = {}
    with open(args.bins) as fh:
        for line in fh:
            c, b = line.rstrip("\n").split("\t")
            if c != "contig_id" and c.split(sep, 1)[0] in samples:
                binning[c] = b
    table = {s: v for s, v in ra.read_reads_table(args.reads).items() if s in samples}
    if set(table) != set(samples):
        raise SystemExit(f"reads table lacks {sorted(set(samples) - set(table))}")
    reads_tsv = out / "reads.tsv"
    reads_tsv.write_text("".join("\t".join([s, *v]) + "\n" for s, v in table.items()))
    print(f"{len(binning)} binned contigs in {samples}", flush=True)

    caps: dict[str, tuple[int, int]] = {}
    original_select = ra.select_pairs

    def select_recorded(path, max_nm, max_pairs, seed, chosen):
        caps[str(chosen)] = (max_pairs, seed)
        return original_select(path, max_nm, max_pairs, seed, chosen)

    ra.select_pairs = select_recorded
    results: dict[str, dict] = {}
    lock = threading.Lock()

    def assembler(reads: Path, job_work: Path, threads: int) -> list[str]:
        max_pairs, seed = caps[str(reads)]
        done = {}
        for name, (ks, cov) in configs.items():
            source, n = reads, None
            if cov < 100:
                source = Path(str(job_work) + f".{name}.fq")
                n = thin(reads, int(max_pairs * cov / 100), seed, source)
            t = time.perf_counter()
            contigs, code = run_spades(source, Path(str(job_work) + f".{name}"), ks)
            done[name] = {"seconds": round(time.perf_counter() - t, 1), "code": code,
                          "contigs": contigs, "pairs": n}  # fmt: skip
            if source != reads:
                source.unlink(missing_ok=True)
        with lock:
            results[str(reads)] = done
            times = " ".join(f"{k}={v['seconds']:.0f}s" for k, v in done.items())
            print(f"{len(results)} done: {reads.parent.name}/{reads.name} {times}", flush=True)
        return done["A"]["contigs"]

    t0 = time.perf_counter()
    params = ra.ReassembleParams(min_completeness=50.0, max_coverage=100.0, min_bin_bp=200_000,
                                 seed=args.seed)  # fmt: skip
    product_binning, product_kept, stats = ra.reassemble_bins(
        args.contigs, binning, ra.read_reads_table(reads_tsv), panel, hmm, work,
        separator=sep, params=params, threads=args.threads, cache_dir=args.cache,
        assembler=assembler,
    )  # fmt: skip
    stage_seconds = time.perf_counter() - t0
    print(f"stage done in {stage_seconds / 60:.1f} min: {stats['seconds']}", flush=True)

    # Each target's reads file: the stage's own layout (sample s<i>, the target's index k).
    order: dict[str, list[str]] = {}
    for key in stats["bins"]:
        order.setdefault(key.split("|", 1)[1], []).append(key)
    unit_of_path = {}
    for si, sample in enumerate(sorted(order)):
        for k, key in enumerate(order[sample]):
            unit_of_path[str(work / f"s{si}" / f"{k}.reads.fq")] = key
    missing = set(results) - set(unit_of_path)
    if missing:
        raise SystemExit(f"unmapped reads files: {sorted(missing)[:3]}")

    seqs = {}
    wanted = set(binning)
    for name, seq in read_fasta(args.contigs):
        if name in wanted:
            seqs[name] = seq
    members: dict[str, list[str]] = {}
    for c, b in binning.items():
        members.setdefault(f"{b}|{c.split(sep, 1)[0]}", []).append(c)
    dparams = DasToolParams()

    def score(groups: dict[str, list[str]], sequences: dict[str, str]) -> dict:
        ids = sorted({c for cs in groups.values() for c in cs})
        if not ids:
            return {}
        index = {c: i for i, c in enumerate(ids)}
        tab, _ = find_markers(ids, [sequences[c] for c in ids], panel, hmm,
                              threads=args.threads, cache_dir=args.cache)  # fmt: skip
        counts = tab.counts(len(ids)).toarray()
        res = {}
        for g, cs in groups.items():
            q = quality(counts[[index[c] for c in cs]].sum(axis=0), panel.n_families)
            s = dastool_score(q, dparams) if q.unique else -1.0
            n50 = ra._n50([len(sequences[c]) for c in cs])
            res[g] = (q.completeness, q.contamination, s, n50)
        return res

    assembled = {unit_of_path[p]: r for p, r in results.items()}
    before = score({key: members[key] for key in assembled}, seqs)
    report: dict = {"samples": samples, "configs": {k: list(v) for k, v in configs.items()},
                    "stage": stats["seconds"], "stage_wall_s": round(stage_seconds, 1),
                    "targets": {}, "totals": {}}  # fmt: skip
    for key, row in stats["bins"].items():
        report["targets"][key] = {"pairs": row["pairs"], "product_replaced": row.get("replaced")}
    for name in configs:
        new_seqs, candidates, carried = {}, {}, {}
        for k, key in enumerate(sorted(assembled)):
            contigs = assembled[key][name]["contigs"]
            if not contigs:
                continue
            sample = key.split("|", 1)[1]
            ids = [f"{sample}{sep}{name}R{k}.{i}" for i in range(len(contigs))]
            new_seqs.update(zip(ids, contigs, strict=True))
            short = {c: seqs[c] for c in members[key] if len(seqs[c]) < ra.MIN_CONTIG}
            carried[key] = ra.uncovered(short, contigs, work / f"carry-{name}{k}")
            candidates[key] = ids + carried[key]
        after = score(candidates, {**new_seqs, **seqs})
        result = dict(binning)
        kept = {}
        n_rep = 0
        for key in assembled:
            r = assembled[key][name]
            old, new = before[key], after.get(key)
            take = new is not None and (new[2], new[3]) > (old[2], old[3])
            report["targets"][key][name] = {
                "seconds": r["seconds"], "code": r["code"], "contigs": len(r["contigs"]),
                "pairs": r["pairs"], "before": [round(x, 4) for x in old],
                "after": None if new is None else [round(x, 4) for x in new], "replaced": take,
            }  # fmt: skip
            if take:
                n_rep += 1
                b = key.split("|", 1)[0]
                for c in members[key]:
                    if c not in carried.get(key, ()):
                        del result[c]
                for c in candidates[key]:
                    if c in new_seqs:
                        result[c] = b
                        kept[c] = new_seqs[c]
        with open(out / f"bins-{name}.tsv", "w") as fh:
            fh.write("contig_id\tbin_id\n")
            for c, b in result.items():
                fh.write(f"{c}\t{b}\n")
        with open(out / f"rebuilt-{name}.fna", "w") as fh:
            for c, s in kept.items():
                fh.write(f">{c}\n{s}\n")
        cpu = sum(assembled[key][name]["seconds"] for key in assembled)
        failed = sum(assembled[k][name]["code"] != 0 for k in assembled)
        report["totals"][name] = {"replaced": n_rep, "cpu_seconds": round(cpu, 1), "failed": failed}
        print(f"config {name}: replaced {n_rep} of {len(assembled)}, cpu {cpu / 3600:.2f} h",
              flush=True)  # fmt: skip

    # The probe's config A must make the product's choices.
    mismatch = [
        k
        for k in assembled
        if report["targets"][k]["A"]["replaced"] != bool(stats["bins"][k].get("replaced"))
    ]
    report["a_mismatch"] = mismatch
    (out / "probe.json").write_text(json.dumps(report, indent=1) + "\n")
    print(f"A reproduces the product's choices: {not mismatch} ({len(mismatch)} differ)")
    sys.exit(0 if not mismatch else 3)


if __name__ == "__main__":
    main()
