# E071 — A representation for real data

Status: done (2026-12-21), **keep** (D053) · Branch: `exp/E071-learned-representation` (merged)
Datasets: `prjna820119-megahit-s3` (new probe subset), `prjna820119-megahit`; real-assembly tier
for the winner

## Question

On the real gut cohort SemiBin2 beats the default 265 to 221 NC (E070, D050). For 68 of the 87
genomes it gets and we miss, no candidate in v0's pool is NC: v0's clusters never hold the
whole genome. Its clustering alone (before reclustering) gets 244. Does a different
representation close that gap inside v0's pipeline (graph, Leiden grid, selection,
recruitment)? If a learned one does, build our own.

## Diagnosis first (offline, no new runs; `diag71.py`, `diag71b.py`)

E070's local files, three seeded samples (below), contigs ≥ 1 kb (163,747). Reference genomes
are SemiBin2's 110 CheckM2-NC bins there (run `20261219T050542Z-4405ef`): 79 *shared* (the
default's bin holding most of them is NC too) and 31 *targets*. A target's contigs in the
default's bin (run `20261218T235849Z-71a4db`) are its *core* (67.3 Mbp); the rest are *missing*
(17.5 Mbp).

**What differs about the missing contigs** (`diag71-prjna820119-megahit.json`; depth of each
contig against its genome's core, in log(1 + depth), over the samples where the genome is
present; bp-weighted shares):

| | Missing | Target core | Shared genomes |
| --- | ---: | ---: | ---: |
| own-sample deviation > 0.3 | 33% | 10% | 10% |
| level (mean over present samples) beyond ±0.3 | 54% | 6% | 8% |
| shape (RMS around that level) > 0.3 | 70% | 17% | 14% |
| level, 10th / 50th / 90th percentile | −0.79 / −0.31 / +0.07 | −0.18 / 0.00 / +0.18 | −0.21 / −0.01 / +0.16 |
| absolute GC deviation, median / 90th | 2.3 / 6.7 points | 1.0 / 2.9 | 1.0 / 3.1 |
| correlation of level with GC deviation | 0.11 | 0.15 | 0.20 |

The missing contigs are mostly *lower* than their genome in the *other* samples, and their
profile across samples is out of line; their own-sample depth deviates much less. It is not
GC-dependent coverage (the correlation is weak). The likeliest reading: every person carries
their own strains, so genes present in this person's strain are often absent or rarer in the
other people's. CAMI II's samples share their strains, so its depth is consistent across
samples by construction, and v0 (depth weighted 4, every sample's column alike) was tuned there.

**Which feature spaces keep them next to their genome** (10 nearest neighbours within the
sample; bp-weighted share of neighbours in the same reference genome, and in another one):

| Space | Missing: same | Missing: other | Target core: same | Shared: same | Shared: other |
| --- | ---: | ---: | ---: | ---: | ---: |
| v0 (`depth_weight` 4) | 0.585 | 0.080 | 0.967 | 0.925 | 0.014 |
| v0, weight 2 | 0.674 | 0.074 | 0.986 | 0.946 | 0.014 |
| v0, weight 1 | 0.747 | 0.066 | 0.991 | 0.957 | 0.015 |
| v0, weight 0.7 | 0.767 | 0.065 | 0.992 | 0.959 | 0.015 |
| v0, weight 0.5 | 0.780 | 0.057 | 0.992 | 0.961 | 0.014 |
| 4-mers only | 0.717 | 0.101 | 0.953 | 0.917 | 0.035 |
| depth only | 0.472 | 0.089 | 0.892 | 0.874 | 0.018 |
| depth profile (level removed), weight 4 | 0.562 | 0.071 | 0.949 | 0.915 | 0.015 |
| profile 2, level 1 | 0.658 | 0.068 | 0.983 | 0.943 | 0.012 |
| SemiBin2's input (raw 4-mers and depth, column then row sums) | 0.793 | 0.036 | 0.975 | 0.948 | 0.020 |
| **own sample 2, other samples 0.5** | **0.842** | 0.039 | **0.994** | **0.970** | **0.010** |
| own 1, other 0.5 | 0.822 | 0.047 | 0.994 | 0.967 | 0.010 |
| own 2, other 0.25 | 0.837 | 0.044 | 0.990 | 0.966 | 0.011 |
| own 2, other 1 | 0.778 | 0.059 | 0.993 | 0.963 | 0.011 |
| own 2, other 0 | 0.800 | 0.065 | 0.977 | 0.946 | 0.018 |
| own 1, other 0 | 0.790 | 0.069 | 0.975 | 0.941 | 0.022 |

*Own/other*: each sample's graph weights its own two depth columns (plain and EM) apart from
the other samples' fourteen. Removing the level (a profile) does not help: the deviation is
not a uniform shift. Weighting the sample's own depth above the others' gives the best
neighbourhoods on every group, better than SemiBin2's input space, with fewer neighbours from
other genomes. The other samples still carry signal (weight 0 is worse than 0.5).

**Caveat:** SemiBin2's bins define the reference genomes, which favours spaces like its own.
The *shared* genomes, which both binners recover NC, are the fairer check, and they agree.
Neighbourhoods are not bins: only the probe below can show NC.

## Probe (written before any run)

**Data:** `prjna820119-megahit-s3`, the contigs of D20, D10 and D24 (the first three of
`numpy.random.default_rng(71).permutation` over the card's eight), with all 16 depth columns
and all eight split-depth files. v0 bins each sample on its own graph, so this is the full
cohort's binning of those three samples (only the z-scoring runs over fewer contigs). They
hold 27 of E070's 68 clustering losses and 4 of its 19 selection losses
(`gate71-targets.json`). E070 on them: default 94 NC, no pooled pass 93, SemiBin2 110.

**Found while running (not a rule change):** the base arm gives 86 NC on the subset, against
E070's 93 for the same config on these samples. v0 z-scores each depth column over the contigs
it reads; in the subset, the five absent samples' columns hold only reads mapped across from
other people, so their spread is smaller and z-scoring enlarges them. The subset therefore
weights other samples' depth more than the full cohort does. Arms still compare on identical
inputs, but effect sizes must be confirmed on all eight samples (step 4).

**Owner's caution on three samples:** depth across samples strengthens up to about 15–20
samples. The probe does not shrink that axis: every arm sees all eight samples' depth. What it
shrinks is the number of genomes, so differences of a few NC are noise; the gate counts the
fixed 27 losses, and the full cohort (step 4) reports the five samples outside the probe apart.

**Arms** (no pooled pass in any; v0 arms differ from D043's `configs/e063.yaml` in the keys named):

| Arm | Config | What it tests |
| --- | --- | --- |
| base | `e063` | the default without the pooled pass |
| own | `e071-own` (`depth_weight` 0.5, `depth_own_weight` 2) | the diagnosis's best space |
| w1 | `e071-w1` (`depth_weight` 1) | the prompt's control: a lower depth weight |
| l2500 | `e071-l2500` (`min_contig_length` 2500) | SemiBin2's length rule here |
| sbemb | `e071-sbemb` (2500, `features: file`) | v0 on SemiBin2's learned embedding |
| semibin2 | SemiBin2 2.6.1, as in E070 | the reference, with its models kept |

`depth_own_weight` and `features` are new v0 keys (off by default; old digests unchanged).
`emb71.py` embeds each contig with SemiBin2's own per-sample model and input normalization,
exactly as its clustering does.

**Measures per arm** (CheckM2 1.1.0, database v3): NC, MQ, Q, bins and bp binned, binner time
and peak memory; `cand70.py` against E070's SemiBin2 NC bins of the three samples; offline
`miss70.py`. A loss is *recovered in the pool* when the arm's final bins hold it NC (one NC bin
holds more than half its bp) or its pool has an NC candidate among the five closest; *recovered
in bins* when its final bins hold it NC.

**Rule:**
1. *Gate (prompt step 2):* an arm passes when it recovers in the pool at least 14 of the 27
   clustering losses and its NC is at least base's. If none passes, stop: report where each
   loss lies (pool, selection, recruitment) from `cand70` and `miss70`.
2. *Learned or not:* our own encoder (step 3) is built only if `sbemb` passes the gate *and*
   beats the best hand-made arm that passes: at least +3 NC, or at least 5 more losses
   recovered in the pool. A learned representation has to earn its training time against a
   reweighting that costs nothing. If a hand-made arm passes and `sbemb` does not beat it, that
   arm goes to step 4 and the encoder waits, with this evidence recorded.
3. *Which hand-made arm:* the passing arm with the most NC; ties to the most losses recovered,
   then to Q.

## Probe results (job `20261219t165331z-e071-probe`)

CheckM2 on D20, D10 and D24 (`gate71-prjna820119-megahit-s3.json`); losses are E070's 27
clustering losses on these samples; binner time is the binner's own stages on 16 vCPUs.

| Arm | Run | NC | MQ | Q | NC per sample (D20, D10, D24) | Losses recovered: pool / bins | bp binned | Binner time |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| base | `20261219T171257Z-515f89` | 86 | 192 | 143.4 | 30, 26, 30 | 3 / 3 | 573 Mbp | 15.0 min |
| own | `20261219T173912Z-327a5d` | 110 | 186 | 143.8 | 42, 30, 38 | 19 / 16 | 612 Mbp | 12.0 min |
| w1 | `20261219T200807Z-21c03f` | 109 | 197 | 150.4 | 44, 34, 31 | 15 / 12 | 613 Mbp | 11.7 min |
| l2500 | `20261219T203147Z-46a39e` | 85 | 170 | 134.2 | 31, 26, 28 | 8 / 6 | 500 Mbp | 3.7 min |
| **sbemb** | `20261219T194718Z-25e2d3` | **116** | 183 | 147.0 | 40, 38, 38 | **26 / 20** | 514 Mbp | 5.6 min |
| SemiBin2 | `20261219T194515Z-ff90e7` | 111 | **202** | **156.4** | 37, 38, 36 | — | — | 89 min (job) |
| SemiBin2 before reclustering | `20261219T194645Z-64e52c` | 104 | 187 | 146.0 | 33, 37, 34 | — | — | |

- **The gate passes** for own, w1 and sbemb; l2500 fails (the floor alone does nothing).
  SemiBin2 on the subset gives 111, as in E070 (110): its run reproduces.
- **Rule 2: the encoder is built.** sbemb beats the best hand-made arm (own, 110) by 6 NC and 7
  losses, both over the thresholds. At the same 2.5 kb floor the embedding is worth +31 NC over
  v0's features (l2500 85). v0's graph, Leiden grid and selection on SemiBin2's embedding beat
  SemiBin2's own clustering and reclustering (116 against 111 and 104): the gap was the
  representation, not the rest of the pipeline.
- **But MQ and Q:** sbemb's MQ (183) and Q (147.0) trail w1 (197, 150.4) and SemiBin2 (202,
  156.4); its 2.5 kb floor bins 100 Mbp less than the 1 kb arms. The losses are counted against
  SemiBin2's own bins, which favours its embedding; the NC counts are not biased that way.
- **Three samples are noisy:** own and w1 differ by 1 NC in sum but by up to 7 per sample.

## Our encoder (prompt step 3; written before its runs)

`enc71.py` (PyTorch in the `ml` environment for the prototype; the owner allows PyTorch in
`src` when it is the better tool, D052) reimplements SemiBin2's multi-sample training from its source, then varies
one thing at a time:

| Arm | Features | v0 floor | Tests |
| --- | --- | --- | --- |
| enc-rep-2500 | `enc-rep` | 2,500 (`e071-sbemb`) | the reimplementation against sbemb (116) |
| enc-rep-1k | `enc-rep` (same model) | 1,000 (`e071-enc1k`) | embedding contigs from 1 kb |
| enc-aug-1k | `enc-aug` | 1,000 | the diagnosis's augmentation: other samples' depth lowered in one half of each pair |
| enc-aug-2500 | `enc-aug` | 2,500 | the augmentation at SemiBin2's floor |

**Rule:** the best encoder arm (NC, then losses recovered in the pool, then Q) goes to step 4 if
its NC is at least 114 (sbemb's 116 less two, the probe's noise) and at least own's 110 + 3;
`aug` replaces `rep` only with at least +2 NC or 3 more losses recovered. If no encoder arm
qualifies, step 4 takes own (or w1, by rule 3) and the encoder is recorded as not reproduced.

**First encoder run (job `20261219t213557z-e071-enc`), an implementation error, not a result:**
enc-rep-2500 96 NC (`20261219T230243Z-c92e30`), enc-rep-1k 94 (`20261219T231857Z-83bb5d`),
enc-aug-1k 95 (`20261219T234520Z-1a15b0`), enc-aug-2500 101 (`20261220T000853Z-220224`); training
took 72–83 minutes per sample with all six trainings at once. The reimplementation missed one
step of SemiBin2's abundance route (`utils.split_data`): each depth column of a sample is divided
by ceil(mean / 100) x 100 over its halves (here 100 for every column). With that step, our D20
inputs fed to SemiBin2's own saved D20 model reproduce its embedding to 9e-7 over all 18,652
contigs (k-mer columns in SemiBin2's order; `--dump-features`). The rule is unchanged; the
encoder arms run again as `enc2-*` (job `20261220t081639z-e071-enc2`).

**Encoder results (job `20261220t081639z-e071-enc2`; `gate71-prjna820119-megahit-s3.json`):**

| Arm | Run | NC | MQ | Q | NC per sample | Losses: pool / bins | bp binned | Binner time |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| enc-rep-2500 | `20261220T094325Z-b6760d` | 118 | 177 | 143.1 | 40, 38, 40 | 26 / 23 | 519 Mbp | 5.6 min |
| **enc-rep-1k** | `20261220T095939Z-b1b731` | **124** | 192 | 154.2 | 44, 37, 43 | 24 / 23 | 581 Mbp | 15.0 min |
| enc-aug-1k | `20261220T102557Z-899ce2` | 122 | **196** | **156.5** | 42, 39, 41 | 25 / 24 | 573 Mbp | 12.1 min |
| enc-aug-2500 | `20261220T104924Z-820d3b` | 120 | 182 | 146.6 | 39, 39, 42 | 26 / 24 | 515 Mbp | 3.1 min |

- **The reimplementation reproduces SemiBin2's model** (118 against sbemb's 116 at the same
  floor).
- **By the rule, enc-rep-1k goes to step 4:** 124 NC ≥ 114 and ≥ own + 3. Embedding contigs
  from 1 kb adds 6 NC, 15 MQ and 11.1 Q over the 2.5 kb floor. It is 38 NC over base and 13 over
  SemiBin2 on the same samples.
- **The augmentation does not replace rep:** 122 against 124 NC and one more loss recovered,
  short of +2 NC or +3 losses. It gives the best MQ and Q, so it stays a candidate for later.
- **Training** takes 74–83 minutes per sample with six trainings sharing 16 vCPUs (SemiBin2's 4
  million cannot-link pairs per epoch, 15 epochs); the binner's own stages add 12–15 minutes.

**Step 4 runs** (job below): our encoder trained on all eight cohort samples, then
`e071-enc1k` and `e071-enc1k-pool` on the full cohort (CheckM2), and both on Oral's real
assembly (truth; its split depth exists). Marine's real assembly has no split depth; it runs
once, as the holdout, only if the winner holds on the cohort and Oral.

## Step 4 results so far

**Real cohort, all eight samples, no pooled pass** (job `20261220t113138z-e071-full`, run
`20261220T131636Z-652f79`, CheckM2): our encoder in v0 gives **312 NC** (MQ 510, Q 398.8, 546
bins scored, 1.50 Gbp binned).

| Arm | NC | NC outside the probe (5 samples) | MQ | Q | NC per sample (D7, D3, D20, D25, D9, D30, D24, D10) |
| --- | ---: | ---: | ---: | ---: | --- |
| Default (D046) | 221 | 127 | 512 | 378.9 | 14, 24, 34, 34, 23, 32, 32, 28 |
| Taxonomy mode (D049) | 242 | 142 | 545 | 421.5 | 15, 25, 37, 39, 26, 37, 36, 27 |
| SemiBin2 | 265 | 155 | 520 | 398.2 | 18, 32, 35, 40, 25, 40, 39, 36 |
| **enc1k** | **312** | **188** | 510 | 398.8 | 23, 35, 44, 51, 36, 43, 43, 37 |

- By the cohort rule it keeps: NC above 221, Q not lower, and the five samples outside the
  probe gain 61 NC. It leads SemiBin2 in every sample. The three probe samples give 124, as on
  the subset.
- Time: the encoder trains in about 100 minutes per sample with eight at once on 16 vCPUs
  (2 threads each); the binner's own stages take 40 minutes. SemiBin2 took 171 minutes in all.
- The same job's Oral runs binned but were not scored (the job did not fetch the card's
  truth), and the pooled run ran out of the job's time. They run again in job
  `20261220t183118z-e071-full2`, with the own arm on the cohort and marine's split depth and
  encoder for the holdout.

**Second step-4 job** (`20261220t183118z-e071-full2`):

| Run | Dataset | NC | MQ | Q | Purity (bp) | Assigned | Notes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| `20261220T191635Z-ba79a2` enc1k + pooled pass | cohort (CheckM2) | 312 | 526 | 406.7 | — | 0.608 | 760 bins; the pass adds 35 min |
| `20261220T210021Z-2bfa11` own (no encoder) | cohort (CheckM2) | 276 | 462 | 359.2 | — | 0.574 | the hand-made fallback |
| `20261217T175137Z-4ff6a9` default (D046, E069) | Oral real (truth) | 73 | 107 | 89.3 | 0.848 | 0.631 | |
| `20261220T183417Z-036002` enc1k + pooled pass | Oral real (truth) | 73 | 106 | 87.7 | 0.841 | 0.626 | |
| `20261220T190126Z-255206` enc1k, no pass | Oral real (truth) | 61 | 74 | 65.1 | 0.820 | 0.444 | D043 (no pass) gave 60 |

- **The pooled pass stays with the encoder:** on the cohort it adds no NC but MQ +16 and Q +7.9
  (the rule's "NC or Q"); on Oral's real assembly it is worth 12 NC.
- **Oral's purity guard passes:** −0.007 bp-weighted purity (the veto is 0.01) and NC unchanged.
  CAMI II's samples share their strains, so the cohort's gain cannot show there; the guard asks
  only that nothing is lost.
- **The own-sample reweighting does not hold up on all eight samples:** 276 NC but MQ and Q fall
  below the default's (462 against 512; 359.2 against 378.9). On three samples it had matched
  w1 and SemiBin2; the encoder is the robust gain.
- Marine's split depth was made (10 samples, about 2 minutes each); its encoder ran out of the
  job's 7 hours and runs again in job `20261221t000327z-e071-marine`, then the holdout run.

**Marine holdout, once** (job `20261221t000327z-e071-marine`, commit `026bb52`): our encoder
trained on marine's ten samples, then `e071-enc1k-pool`, scored against truth.

| Run | Dataset | NC | NC pairs | MQ | Q | Purity (bp) | Assigned | Binner time |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `20261218T002058Z-259204` default (D046, E069) | marine real | 90 | 399 | 109 | 93.5 | 0.9075 | 0.589 | 95 min |
| `20261221T023959Z-3f02d1` enc1k + pooled pass | marine real | 88 | 390 | 110 | 93.2 | 0.9098 | 0.579 | 110 min |

- **Purity rises** (+0.002; the veto is −0.01). NC falls by 2 (2.2%; the rule's line for
  *change* is 10%). MQ +1, Q −0.3. As expected, a site whose samples share their strains gains
  nothing from the encoder; the guard asks only that nothing large is lost.
- **Time:** training took 2.5 hours on 16 vCPUs (eight samples at once, 100 minutes each with 2
  threads; the last two 50 minutes). The binner took 110 minutes against 95: its Leiden grid
  runs 58 minutes on the embedding against 42 on v0's features.

## Verdict (by the rules written before the runs)

**Keep** (D053). The learned representation passes every check:

| Check | Rule | Result |
| --- | --- | --- |
| Real cohort, 8 samples (decides NC) | NC over 221, Q not lower, the 5 samples outside the probe not lower | 312 NC (+91; SemiBin2 265), Q 398.8 against 378.9; outside the probe 188 against 127 |
| Pooled pass with the encoder | kept if it adds NC or Q on the cohort | no NC, MQ +16, Q +7.9: kept |
| Oral real (purity guard) | purity not down by more than 0.01; NC fall over 10% means change | −0.007; NC 73 = 73 |
| Marine real (holdout, once) | as Oral | +0.002; NC 90 → 88 (−2.2%) |

- **What is kept:** a per-sample contrastive encoder (SemiBin2's training, reimplemented and
  checked against its saved model) embedding contigs from 1 kb, as v0's features, with the
  pooled pass. Everything after the features (graph, Leiden grid, DAS Tool selection,
  recruitment, pooled pass) is v0's.
- **Not yet the default.** The encoder lives in `enc71.py` and reads split depth (each
  contig's two halves per sample), which only E066's experiment tool makes; `configs/default.yaml`
  cannot depend on either. It also trains for hours (2.5 h on marine). Porting it into
  `src/binner`, making split depth in `binner depth`, and cutting the training time are one
  unit with one validation (E072), rather than two validations of the same change.
- **Removed:** `depth_own_weight` (the own-sample reweighting) left `src/binner` and
  `configs/e071-own.yaml` was deleted: it held on three samples but lost MQ and Q on all eight.
  `features: file` stays (it reads any embedding, so the product's encoder and outside
  models such as GenomeFace can be compared on equal terms).
- **Gold-standard suite:** not run (D051: milestones only). It runs when E072 promotes the
  encoder to the default.
- **Spend:** about $6.6 of the $10.

## Full checks for the winner (written before any run)

Tiers (D051, decided here; see below): the real cohort decides NC; the real-assembly tier
guards purity, where CheckM2 is blind; the gold-standard suite is reported at milestones only.

- **Real cohort, all eight samples, CheckM2:** the winner with and without the pooled pass
  (E070's open Q3). *Keep* when NC rises over the default's 221 with Q not lower, and the five
  samples outside the probe do not lose NC in sum (a holdout for settings chosen on three).
- **Real-assembly tier (truth):** Oral (design, default 73 NC, run `20261217T175137Z-4ff6a9`
  family) and marine once (holdout, 90). *Veto* if bp-weighted purity drops by more than 0.01
  on either. CAMI II's samples share their strains, which rewards weighting other samples'
  depth, so NC there may fall: a fall over 10% on either site means *change* (an adaptive
  weight, set per run from its own bins) rather than keep.
- **Pooled pass:** kept in the default only if it adds NC or Q on the cohort with the winner.

## Tiers (D051)

The owner asked whether the three tiers still earn their cost. Each run now has to justify
itself against about $56 of credits to 12 January.

- **Real cohort:** the only tier with real reads and real people. It decides NC.
- **Real-assembly tier (Oral, marine):** real assembler contigs with truth. It is the only
  place we can measure purity on realistic contigs: CheckM2 sees contamination only through
  marker genes (E070: about a seventh of SemiBin2's added bp carries another genus). It stays,
  as the purity guard.
- **Gold-standard suite:** error-free contigs that exist nowhere in practice; it overstated
  recovery three- to fourfold (E066), and its gains did not transfer (E065's +136 NC on marine
  gave none on real contigs; E070). It leaves the per-experiment decision and is reported at
  milestones, for comparison with published CAMI II numbers.

## Budget

The probe is one Spot job on c3d-highmem-16 (about $0.24 per hour): subset, SemiBin2 on three
samples (about an hour), five v0 arms with CheckM2 and `cand70` (about 30 minutes each); about
4 hours, about $1. Step 4 about $2–3; an encoder, if built, about $2–3 more. Within the $10.

## Research notes (related work for the representation)

- **SemiBin2** (local source, 2.6.1): per sample, an MLP (inputs → 512 → 512 → 100, batch
  norm, leaky ReLU, dropout 0.2) trained 15 epochs with a contrastive margin loss; must-links
  are the two halves of each long contig (with their own split depth), cannot-links random
  pairs (up to 4 million per epoch). With five or more samples the input is normalized by
  column sums, then each row by its sum. Clustering: kNN on the embedding intersected with kNN
  on the input, Infomap with length weights.
- **COMEBin** (Nat Commun 2024): contrastive multi-view learning; views are random
  subsequences of each contig, six per contig, with their own 4-mers and coverage; a coverage
  network and a combining network; Leiden with marker-based choice of parameters. The fragments
  carry real within-contig coverage variation, the kind the missing contigs show.
- **CompleteBin** (RECOMB-Microbiome 2025; bioRxiv 2025.04.20.649691): a Transformer pretrained
  on reference genomes plus dynamic contrastive learning, for contigs from 850 bp. Preprint; no
  independent benchmark yet.
- **GenomeFace** (bioRxiv 2024.02.07.579326): a composition network pretrained on 43,000
  genomes and a separate abundance network; an independent benchmark (Yazhini et al. 2025)
  found its embedding most accurate on marine and plant data.
- **Independent benchmarks** (Yazhini et al., Briefings in Bioinformatics 2025; Han et al.
  2025): SemiBin2 and COMEBin bin best on real data, though not always with the most accurate
  embedding; COMEBin is the slowest (up to two days multi-sample). QuickBin (bioRxiv 2026)
  reports COMEBin failing on 43% of 297 samples.
- **None of these weights a sample's own depth apart from the others'.** All treat the
  samples' columns alike (SemiBin2's normalization, VAMB's relative abundance). The diagnosis
  suggests that a cross-sectional cohort needs the asymmetry, whatever the encoder.
