# binner

A metagenomic genome binner for human-associated microbiomes, developed as open
research, plus `binbench`, the harness that scores it honestly against
published binners on standard benchmarks.

**Status (2026-12-03):** the binner v0 is the default
(`configs/default.yaml`).
- What it is: marker genes, a candidate pool, and DAS Tool selection. The
  pool holds long contigs, graph clusterings and groups of long contigs.
- Result: on the three single-sample dev targets it recovers 113
  near-complete genomes on all contigs, against SemiBin2's 87
  ([E049](experiments/E049-v0-pipeline/README.md),
  [E050](experiments/E050-pool-growth/README.md)). On the three multi-split
  dev sites (CAMI II Oral, Gastrointestinal, Skin) it recovers 543 against
  SemiBin2's 451 ([E051](experiments/E051-multisplit/README.md)).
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
