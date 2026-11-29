# E046 — Harness validation on multi-split Oral

Status: running (2026-11-29) · Verdict: pending
Branch: none (harness code in `src/binbench`, no `src/binner` change) · Datasets: `cami2-oral`; smoke tests on `cami2-gastrointestinal-mam-s0`

## Question

Does our setup reproduce published numbers? The datasets come from
`binbench prepare`, depth from strobealign `--aemb`, and scoring is per-sample
multi-split with distinct-genome NC. Every later claim that we beat a published
tool rests on this, so it comes first in step 6 (D023,
[benchmarks.md](../docs/benchmarks.md) "Harness validation rule"). Multi-split
Oral is the one site where TaxVAMB 2026 printed SemiBin2, COMEBin, VAMB and
MetaBAT2 under one protocol, and only Oral has the BAMs COMEBin and SemiBin2
need.

## Plan

Written before any VM run (2026-11-29). `binbench baseline` runs each tool in
its own pixi environment with its documented recommended settings
(`src/binbench/baselines.py`) and converts its bins. `binbench eval
--tool-meta` scores them and keeps the tool's record (version, command, wall
time, peak memory) in the run log.

| Tool | Version | Input from `cami2-oral` | Command (essentials) | Own length rule |
| --- | --- | --- | --- | --- |
| SemiBin2 | 2.6.1 | contigs + 10 sorted BAMs | `multi_easy_bin`'s steps (`-s C`, self-supervised, `--write-pre-reclustering-bins`), CPU | 1,000 or 2,500 bp per sample |
| VAMB | 5.0.4 | contigs + `--aemb` depth | `vamb bin default -o C`, CPU | 2,000 bp |
| MetaBAT2 | 2.18 | contigs + `--aemb` depth | `metabat2 --cvExt`, defaults | 2,500 bp |
| COMEBin | 1.1.0 | contigs > 1 kb + 10 BAMs | `run_comebin.sh`, defaults, GPU | > 1,000 bp |

**Deviations from TaxVAMB's runs** (`taxvamb_2026_paper.md:192,220`), recorded
not corrected:
- *Mapper:* strobealign 0.20 for every tool, against bwa-mem 0.7.15.
  MetaBAT2 reads `--aemb` depth (`--cvExt`) instead of
  `jgi_summarize_bam_contig_depths`.
- *Input universe:* TaxVAMB removed contigs ≤ 2 kb before binning. We give
  every tool all contigs and let it apply its own rule; the 2 kb universe is
  applied only at scoring.
- *Versions:* SemiBin2 2.6.1 (theirs 2.2.1, GPU), COMEBin 1.1.0 (theirs
  1.0.4), MetaBAT2 2.18 (theirs 2.17-66). VAMB 5.0.4 is the same.
- *Evaluator:* binbench (AMBER-style, completeness > 90% and contamination
  < 5%, bins ≥ 200 kb after the split, distinct genomes) against BinBencher
  (recall ≥ 0.9, precision ≥ 0.95, floor not stated).

**Measured:** NC on all contigs and at ≥ 2 kb, NC genome–sample pairs, MQ,
bp-weighted purity, assigned fraction, wall time and peak memory. SemiBin2's
pre-reclustering bins are scored too. Ceilings (perfect bins): 758 NC on all
contigs, 516 at ≥ 2 kb.

**Decision rule** (benchmarks.md, fixed 2026-11-28):
- *Pass* if, in the ≥ 2 kb universe (distinct NC), SemiBin2, COMEBin and VAMB
  are each within ±15% of TaxVAMB's HQ assemblies, and MetaBAT2 is the lowest
  of the four.

  | Tool | TaxVAMB, published | Pass range |
  | --- | ---: | ---: |
  | SemiBin2 | 178 | 151–205 |
  | COMEBin | 206 | 175–237 |
  | VAMB | 198 | 168–228 |
  | MetaBAT2 | 72 | lowest of the four |
- *Pass:* the harness is trusted; run tier 1 on the other dev datasets.
- *A tool misses:* check that tool's setup first, then the protocol, in this
  order: (1) rerun it on contigs > 2 kb only, as TaxVAMB did; (2) compare
  distinct genomes with genome–sample pairs and the bin floor; (3) compare
  `--aemb` depth with BAM-derived depth. No further baselines until the miss
  is explained.
- *Several tools miss in the same direction:* suspect the harness, not the
  tools, and stop.

**Cost estimate** (credits; each job is estimated again before it starts):
- MetaBAT2, VAMB and SemiBin2 in one CPU job (revised, see below):
  n2-standard-32, 200 GB pd-balanced, about 4–5 hours, about $7–8 (8-hour
  cap, at most about $13).
- COMEBin: one GPU (its paper: about 6 hours on a GPU for 250,000 contigs; we
  have 541,263 contigs over 1 kb; CPU mode is "noticeably longer"), about
  6–12 hours, about $6–14, on a T4 (`scripts/gcp.sh run --gpu`) once one is free.
- In all, about $13–27 including the stopped first job.

**Smoke tests on the Mac** (`cami2-gastrointestinal-mam-s0`, not part of the
verdict): MetaBAT2 and VAMB run end to end. SemiBin2 and COMEBin need BAMs,
which the MAM targets lack, so their first real run is on the VM.

**Change, 2026-11-29, before any result: how SemiBin2 and VAMB are run.** The
decision rule is unchanged.
- *First job* (`20261129t122908z-e046-semibin2`, n2-standard-32): SemiBin2's
  coverage took 3 minutes and its features 13. Training then ran at 187 s per
  epoch with two thirds of the CPU time in the kernel. Each sample trains on up
  to 4 million pairs for 15 epochs, about 47 minutes per sample, so 10 samples
  would pass the 8-hour cap. The job was stopped (about $1.50; log in
  `binner/baselines/cami2-oral-semibin2-cpu-aborted/`).
- *Plan B, a GPU:* us-central1-a had no free T4 for over two hours.
- *Measured on the Mac:* neither tool gets faster with more threads.
  - SemiBin2, one epoch at a tenth of the size: 72 s at 8 threads, 56 s at 4,
    47 s at 2, 72 s at 1. Its data loader builds each batch item by item in
    Python, so a single thread sets the pace.
  - VAMB, epochs on the GI MAM target: 11–21 s at 8 threads, 10 s at 4,
    11–13 s at 2, 12–13 s at 1.
- *Route chosen:* CPU.
  - *SemiBin2:* `multi_easy_bin` is `generate_sequence_features_multi`, then
    `train_self` and `bin_short` for each sample; its documentation suggests
    running these steps yourself to go faster. Features run once with 32
    threads; then 5 samples at a time each run `train_self` (3 threads) and
    `bin_short` (6 threads), with the same defaults as `multi_easy_bin`. This
    changes the scheduling, not the method.
  - *VAMB:* 4 threads, alongside SemiBin2 on the same VM; expected about 4–5
    hours.
  - *MetaBAT2:* unchanged.
  - *COMEBin* needs the GPU (CUDA build); it waits for a free T4.

## Results

Smoke tests (GI MAM target, ceiling 67 NC):

| Tool | NC | MQ | Bins | Wall | Run |
| --- | ---: | ---: | ---: | ---: | --- |
| MetaBAT2 | 15 | 19 | 46 | 27 s | `20261129T122548Z-3f4891` |
| VAMB | 16 | 23 | 47 | 51 min (Mac, 8 threads) | `20261129T131806Z-0985cc` |

On the Mac, VAMB first failed because conda-forge's PyTorch for macOS installs
`torch_shm_manager` without the executable bit; `chmod +x` on it fixed that.
Linux does not use the helper.

Multi-split Oral: pending.

## Verdict and next

Pending.
