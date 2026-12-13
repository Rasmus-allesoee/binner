# binner

A metagenomic genome binner for human-associated microbiomes, developed as open
research, plus `binbench`, the harness that scores it honestly against
published binners on standard benchmarks.

**Status (2026-12-13):** the binner v0 is the default
(`configs/default.yaml`).
- What it is: marker genes, kNN graphs and a Leiden grid per sample, DAS
  Tool selection, recruitment by genome models and a linear classifier of the
  run's own bins, and a *virtual co-assembly*: contigs of all samples merged
  along unambiguous overlaps and binned once more
  ([E065](experiments/E065-short-contig-bins/README.md)).
- Result: on three multi-split dev sites (CAMI II Gastrointestinal, Oral and
  marine, gold-standard assemblies) it recovers 742 near-complete genomes,
  against SemiBin2's 431. Real assemblies are the next test.
- Next: work continues in milestones; see [STATE.md](STATE.md) and
  [docs/plan.md](docs/plan.md).

The project continues [dl_binner](https://github.com/Rasmus-allesoee/dl_binner),
now frozen, whose lessons are in [docs/lessons.md](docs/lessons.md).

## Quick start

```bash
pixi install          # create the environment from pixi.lock (osx-64 or linux-64)
pixi run check        # lint + tests
pixi run binbench refs  # install the marker HMM (declared reference) into data/refs
pixi run binner run --contigs contigs.fna.gz --depth depth.tsv \
  --config configs/default.yaml --refs data/refs --threads 8 --out out/
# multi-split input (samples' assemblies concatenated, ids like S1C123): add --separator C
pixi run binbench datasets
pixi run binbench eval --truth truth.tsv --bins out/bins.tsv
```

[pixi](https://pixi.sh) manages the environment. On the owner's Mac it is
installed as `/opt/miniconda3/envs/pixi/bin/pixi` (created with
`conda create -n pixi -c conda-forge pixi`).

## Layout

| Path | Contents |
| --- | --- |
| `src/binner/` | The binner (never sees benchmark truth) |
| `src/binbench/` | Datasets, truth, AMBER-style metrics, run log, sealed test sets |
| `configs/` | Binner configs |
| `datasets/` | One card per benchmark dataset |
| `experiments/` | One short note per experiment |
| `results/` | Run log (`runs.jsonl`) and test-set ledger |
| `docs/` | Intent, lessons, plan, benchmarks, architecture, cloud, decisions |
| `scripts/gcp.sh` | Google Cloud helper |

How agents (Claude Code, Codex) work here: [AGENTS.md](AGENTS.md).
