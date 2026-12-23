# binner

A metagenomic genome binner for human-associated microbiomes, developed as open
research, plus `binbench`, the harness that scores it honestly against
published binners on standard benchmarks.

**Status (2026-12-23):** the default (`configs/default.yaml`) is v0 on a learned
representation ([E072](experiments/E072-encoder-stage/README.md),
[E073](experiments/E073-stronger-encoder/README.md), D055).
- What it is: two contrastive encoders trained on each sample's own contigs (4-mers
  and the depth of each contig's two halves; in-batch negatives, as COMEBin), then
  marker genes, kNN graphs and a Leiden grid per sample and encoder, DAS Tool
  selection, recruitment by a linear classifier of the run's own bins, and a
  *virtual co-assembly*: contigs of all
  samples merged along overlaps and binned once more
  ([E065](experiments/E065-short-contig-bins/README.md)).
- Result: on a real human-gut cohort (8 samples, scored with CheckM2) it
  recovers 325 near-complete genomes, against SemiBin2's 265, in about two hours
  on 16 vCPUs ([E070](experiments/E070-real-cohort/README.md),
  [E071](experiments/E071-learned-representation/README.md),
  [E073](experiments/E073-stronger-encoder/README.md)).
- Next: see [STATE.md](STATE.md) and [docs/plan.md](docs/plan.md).

The project continues [dl_binner](https://github.com/Rasmus-allesoee/dl_binner),
now frozen, whose lessons are in [docs/lessons.md](docs/lessons.md).

## Quick start

```bash
pixi install          # create the environment from pixi.lock (osx-64 or linux-64)
pixi run check        # lint + tests
pixi run binbench refs  # install the marker HMM (declared reference) into data/refs
# depth per sample from its SAM (secondary alignments kept), with each contig's two halves
pixi run binner depth sample --sam S1.sam --name S1 --halves --out-prefix depth/S1
pixi run binner depth merge --out depth.tsv.gz depth/*.depth.tsv.gz
pixi run binner depth merge --halves --out halves.tsv.gz depth/*.halves.tsv.gz
pixi run binner run --contigs contigs.fna.gz --depth depth.tsv.gz --split-depth halves.tsv.gz \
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
