# E046 — Harness validation on multi-split Oral

Status: done (2026-11-29; COMEBin still to run) · Verdict: keep, the harness passes for SemiBin2, VAMB and MetaBAT2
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

Multi-split Oral (ceilings 758 NC on all contigs, 516 at ≥ 2 kb). NC and MQ
count distinct genomes; pairs are genome–sample pairs.

| Tool | NC ≥ 2 kb | NC, all contigs | NC pairs ≥ 2 kb | MQ ≥ 2 kb | Purity (bp) | Assigned, all / ≥ 2 kb | Wall, peak memory | Run |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| SemiBin2 | 172 | 163 | 347 | 255 | 84.1% | 52.6% / 91.9% | 2.3 h (32 vCPUs), 23.6 GB | `20261129T165018Z-089711` |
| SemiBin2, before reclustering | 128 | 119 | 208 | 201 | 63.1% | 52.7% / 92.0% | (same run) | `20261129T165036Z-06c3d9` |
| VAMB | 181 | 146 | 405 | 239 | 78.6% | 50.3% / 88.0% | 77 min (4 threads), 1.0 GB | `20261129T153917Z-faf99f` |
| MetaBAT2 | 121 | 111 | 265 | 163 | 74.0% | 45.8% / 79.5% | 4.6 min, 5.2 GB | `20261129T142728Z-3bab50` |
| COMEBin | not run | | | | | | waiting for a GPU | |

All three ran in one job (`20261129t141718z-e046-cpu`, commit `b9909cc`,
n2-standard-32, 2 h 27 min, exit 0), about $3.9 of credits; with the stopped
first job, E046 has used about $5.4. Bins, `baseline.json` and logs are in the
bucket under `binner/baselines/`: `cami2-oral-semibin2-20261129T142624Z`,
`cami2-oral-vamb-20261129T142146Z` and `cami2-oral-metabat2-20261129T142146Z`.
- *SemiBin2's time:* coverage and features took 17 minutes, then two rounds of
  five samples. Training took 45–54 minutes per sample and binning with
  reclustering 5–9 minutes.
- *SemiBin2's reclustering* adds 44 NC at ≥ 2 kb (128 to 172) and lifts purity
  from 63% to 84%, as E044 saw on the pooled assembly.

**Diagnostic: MetaBAT2 is far above its published 72 (TaxVAMB) and about 73
(VAMB 2021).** Scoring the same bins without the per-sample split, so that each
genome's size is its contigs pooled over all samples, gives 68 NC at ≥ 2 kb and
34 on all contigs (run `20261129T143912Z-e60397`, label
`E046-metabat2-diag-pooled`). The published evaluators seem closer to that
reading. Per-sample sizing is lenient: a genome assembled to only 300 kb in one
sample counts as complete there if a bin holds 270 kb of it.

Two further diagnostics from `breadth.py` (scratch code in this folder; these
numbers are not harness runs). It scores recall the way BinBencher's
"assemblies" metric and VAMB's old benchmark describe it: the part of the
genome a bin's contigs cover, over the part covered by that genome's contigs
in all samples together (positions from CAMI's `gsa_mapping.tsv.gz`), with
precision ≥ 0.95, recall ≥ 0.9 and the 200 kb floor.

| Bins | Recall | NC, all contigs | NC ≥ 2 kb |
| --- | --- | ---: | ---: |
| perfect bins, split by sample | breadth | 695 | 481 |
| MetaBAT2, split by sample | breadth | 111 | 117 |
| MetaBAT2, unsplit | breadth | 90 | 95 |
| VAMB, split by sample | breadth | 145 | 168 |
| SemiBin2, split by sample | breadth | 162 | 169 |
| SemiBin2 before reclustering, split by sample | breadth | 118 | 125 |

- Breadth-based recall changes little (117 against 121), so the per-sample
  denominator is not the main cause.
- VAMB, the same version TaxVAMB used, lands within the band under both
  readings: 181 with our scoring and 168 with breadth recall, against 198.
  SemiBin2 does too: 172 and 169, against 178. So the scoring reproduces
  published numbers, and MetaBAT2's surplus lies in how MetaBAT2 was run or
  fed.
- Leaving MetaBAT2's bins unsplit, as the papers may have done since MetaBAT2
  has no split step, explains part of the gap (95). The rest may come from
  MetaBAT2's version, our depth (`--aemb` read as `--cvExt`, without variance)
  or the mapper; this experiment cannot separate them.

## Verdict and next

**Keep: the harness passes for the three tools that ran; COMEBin's check is
still open.** At ≥ 2 kb, distinct genomes:

| Tool | Ours | TaxVAMB, published | Difference | Pass range | Result |
| --- | ---: | ---: | ---: | ---: | --- |
| SemiBin2 | 172 | 178 | −3% | 151–205 | pass |
| VAMB | 181 | 198 | −9% | 168–228 | pass |
| MetaBAT2 | 121 | 72 | +68% | lowest | pass (lowest of the three) |
| COMEBin | — | 206 | — | 175–237 | not run: no T4 was free |

- **What this shows.** Two different strong architectures, a contrastive model
  with marker reclustering and a VAE, land within 3% and 9% of their
  published numbers. That holds on our prepared data, `--aemb` depth (VAMB),
  BAM coverage (SemiBin2) and our scoring. They also land in their published
  order relative to MetaBAT2. Comparisons against SemiBin2 and VAMB under
  this protocol can be trusted.
- **Both land slightly low.** Plausible causes are the 200 kb floor after
  splitting, strict thresholds, strobealign against bwa-mem, and giving tools
  all contigs instead of contigs over 2 kb. The gap is small and inside the
  band, so the rule's "same direction" stop does not apply.
- **MetaBAT2 is not a calibration point.** It is the lowest, as the rule
  asks, but 68% above its published number. Scoring its bins unsplit
  explains part of that; version, `--aemb` depth without variance and the
  mapper may explain the rest. Do not quote our MetaBAT2 against the papers'.
- **On all contigs** (our headline universe), SemiBin2 leads with 163 NC
  against VAMB's 146, and it is the purest (84%). It is the main comparator
  for milestone 2.
- **COMEBin** moves to tier 2. Run it with `--device cuda` when a T4 is free;
  on CPU it would take an estimated 15–30 hours. Oral's BAMs stay in the
  bucket until then.

**Next (D024):** tier 1 on the rest of the dev suite. SemiBin2 needs BAMs or
strobealign `--aemb` depth on its split contigs (`SemiBin2 split_contigs`,
which makes halves `<contig>_1` and `_2`; at least 5 samples). Step 5 kept
whole-contig depth only, so Gastrointestinal, Skin and the three MAM targets
need their reads mapped again.
