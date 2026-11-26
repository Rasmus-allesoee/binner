# binner

A metagenomic genome binner for human-associated microbiomes, developed as open
research, plus `binbench`, the harness that scores it honestly against
published binners on standard benchmarks.

**Status (2026-11-27):** foundation only. The harness works and a floor
baseline exists. The real binner is being built in milestones; see
[STATE.md](STATE.md) and [docs/plan.md](docs/plan.md). The project continues
[dl_binner](https://github.com/Rasmus-allesoee/dl_binner), now frozen, whose
lessons are in [docs/lessons.md](docs/lessons.md).

## Quick start

```bash
pixi install          # create the environment from pixi.lock (osx-64 or linux-64)
pixi run check        # lint + tests
pixi run binner run --contigs contigs.fna.gz --depth depth.tsv --out out/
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
