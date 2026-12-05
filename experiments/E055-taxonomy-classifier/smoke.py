"""E055 smoke test on the Mac: Metabuli's build and classify on a toy database.

Checks the VM job's Metabuli command line and `labels.py`'s parsing before the
378 GB database is downloaded. Truth is used only to make the toy database.

- Reference: the contigs of the 8 Skin genomes with the most bp in sample S1, taken
  from the other samples, labelled with each genome's NCBI taxid (CAMI's taxdump).
- Query: those genomes' eligible contigs in S1, plus 2,000 other eligible S1 contigs.
- Runs `metabuli build` and `metabuli classify --seq-mode 3 --lineage 1` (pixi
  environment `metabuli`), then parses the result with `labels.py` and prints, per
  query genome, how its contigs were labelled.

Usage: pixi run python experiments/E055-taxonomy-classifier/smoke.py
Output: scratch/E055/smoke/ (toy database, query, Metabuli's output).
"""

from __future__ import annotations

import csv
import random
import shutil
import subprocess
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from binbench.datasets import data_root, load_registry
from binbench.truth import load_truth, sample_of
from binner.io import read_fasta

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "scratch" / "E055" / "smoke"
SEPARATOR = "C"
PIXI = shutil.which("pixi") or "/opt/miniconda3/envs/pixi/bin/pixi"


def main() -> None:
    import importlib.util
    import sys

    spec = importlib.util.spec_from_file_location("e055_labels", HERE / "labels.py")
    labels = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = labels  # dataclasses look their module up there
    spec.loader.exec_module(labels)

    ds = load_registry()["cami2-skin"]
    truth = load_truth(ds.path("truth"))
    taxa = {}
    with open(data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == "cami2-skin":
                taxa[rec["genome_id"]] = rec
    bp_s1 = Counter()
    for contig, genome in truth.contig_genome.items():
        if sample_of(contig, SEPARATOR) == "S1" and genome in taxa:
            bp_s1[genome] += truth.contig_length[contig]
    chosen = [g for g, _ in bp_s1.most_common(8)]
    print("toy genomes:", [(g, taxa[g]["species"]) for g in chosen])

    if OUT.exists():
        shutil.rmtree(OUT)
    (OUT / "refs").mkdir(parents=True)
    (OUT / "taxonomy").mkdir()
    for name in ("nodes.dmp", "names.dmp"):
        shutil.copy(data_root() / "cami2-taxonomy" / name, OUT / "taxonomy" / name)
    (OUT / "taxonomy" / "merged.dmp").write_text("")

    rng = random.Random(0)
    others = []
    n_query = 0
    with ExitStack() as stack:
        ref_fh = {g: stack.enter_context(open(OUT / "refs" / f"{g}.fna", "w")) for g in chosen}
        acc = stack.enter_context(open(OUT / "acc2taxid.tsv", "w"))
        acc.write("accession\taccession.version\ttaxid\tgi\n")
        query = stack.enter_context(open(OUT / "query.fna", "w"))
        for name, seq in read_fasta(ds.path("contigs")):
            genome = truth.contig_genome.get(name)
            in_s1 = sample_of(name, SEPARATOR) == "S1"
            if genome in ref_fh and not in_s1:
                ref_fh[genome].write(f">{name}\n{seq}\n")
                acc.write(f"{name}\t{name}\t{taxa[genome]['taxid']}\t0\n")
            elif in_s1 and len(seq) >= 1000:
                if genome in ref_fh:
                    query.write(f">{name}\n{seq}\n")
                    n_query += 1
                elif rng.random() < 0.08:
                    others.append((name, seq))
        for name, seq in others[:2000]:
            query.write(f">{name}\n{seq}\n")
    (OUT / "refs.txt").write_text("".join(f"{OUT / 'refs' / f'{g}.fna'}\n" for g in chosen))
    print(f"query: {n_query} contigs of the toy genomes + {min(2000, len(others))} others")

    def metabuli(*args: str) -> None:
        cmd = [PIXI, "run", "--manifest-path", str(ROOT / "pixi.toml"), "-e", "metabuli",
               "metabuli", *args]  # fmt: skip
        with open(OUT / "metabuli.log", "a") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)

    metabuli("build", str(OUT / "db"), str(OUT / "refs.txt"), str(OUT / "acc2taxid.tsv"),
             "--taxonomy-path", str(OUT / "taxonomy"), "--threads", "8",
             "--max-ram", "8")  # fmt: skip
    metabuli("classify", "--seq-mode", "3", "--lineage", "1", "--threads", "8",
             "--max-ram", "8", str(OUT / "query.fna"), str(OUT / "db"), str(OUT / "out"),
             "toy")  # fmt: skip

    calls = labels.read_classifications(OUT / "out" / "toy_classifications.tsv")
    ids = list(calls)
    lengths = np.array([truth.contig_length[c] for c in ids])
    models = labels.label_models(lengths, ids, calls)
    species = labels.rank_labels(ids, calls, "species")[1]
    print(f"parsed {len(calls)} calls; classified {sum(c.classified for c in calls.values())}")
    for model, lab in models.items():
        print(f"  {model}: {int((lab >= 0).sum())} labelled")
    rows = Counter()
    for i, contig in enumerate(ids):
        genome = truth.contig_genome.get(contig, "")
        key = taxa[genome]["species"] if genome in chosen else "other genome"
        lab = models["M"][i]
        rows[(key, species[lab] if lab >= 0 else "-")] += 1
    for (truth_species, called), n in sorted(rows.items()):
        print(f"  {truth_species:40s} -> {called:40s} {n}")


if __name__ == "__main__":
    main()
