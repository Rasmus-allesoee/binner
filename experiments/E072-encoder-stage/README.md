# E072 — The learned encoder as a fast product stage

Status: done (2026-12-22), **keep** (promoted, D054); speed target not reached (*change*) · Branch:
`exp/E072-encoder-stage` (merged)
Datasets: `prjna820119-megahit-s3` (probe), `prjna820119-megahit` (decides NC),
`cami2-oral-megahit` (purity guard, D051); marine real not rerun (E071's holdout); the
gold-standard suite deferred to the milestone after E073

## Question

E071 (D053) showed that a contrastive encoder, SemiBin2's training reimplemented in
`enc71.py`, takes the real gut cohort from 221 to 312 NC. It is not a product: it reads split
depth (each contig's two halves per sample) from a second mapping to a FASTA of halves, and it
trains for 100 minutes per sample (2.5 hours on marine's ten samples, 16 vCPUs). Can it become
a `binner` stage that makes its own split depth and trains several times faster, without
losing what it gained?

## Plan

**Product changes** (all off by default until promotion):
- `binner depth sample --halves` also writes each contig's two halves' plain depth from the SAM
  it already reads: each mate's bases go to the half holding its alignment's midpoint, split
  1/n over tied placements as plain depth is. Halves are `len // 2` and the rest, as
  SemiBin2's `split_contigs`. The two halves' bases add up to the plain column exactly (a
  test). `binner depth merge --halves` makes one table, `binner run --split-depth`.
  No second mapping is needed.
- `features: encoder` (`binner.encoder`, PyTorch CPU in the default environment, D052): the
  E071 recipe, with its constants as config keys. Each sample's model gets the same seed,
  so its embedding does not depend on the other samples or the order they run in. Pairs are
  gathered batch by batch instead of materialized (E071 built two 4-million-row arrays per
  epoch, about 4.7 GB per training).
- **Equivalence check (Mac):** for one cohort sample, the same split depth and seed, the stage
  reproduces `enc71.py`'s embedding (same recipe).

**Probe** (job 1; `prjna820119-megahit-s3`, 3 samples, CheckM2; split depth from the product
on a fresh mapping of all eight samples, which also checks that the depth columns equal the
card's). Arms change one thing from A0 unless stated:

| Arm | Recipe | Work per sample vs A0 |
| --- | --- | ---: |
| A0 | E071's recipe: per-sample models, 15 epochs, up to 4 million random negatives per epoch | 1 |
| B | up to 1 million negatives | 1/4 |
| C | up to 400,000 negatives | 1/10 |
| D | C, 8 epochs | 1/19 |
| J | the best of B–D, one model trained on all samples' contigs | 1/(that x samples) |
| L | the chosen recipe with a third of the Leiden grid (percentile 100 only: 32 runs) | Leiden 1/3 |

**Rule, written before any run:**
- *Halves:* A0 must reach at least 121 NC (E071's 124 with the second mapping, less 3). If it
  does not, the product's halves are compared with the aemb halves before any speed arm counts.
- *Speed:* the chosen recipe is the fastest arm with NC ≥ A0 − 3 and Q ≥ 0.99 x A0's Q. It
  must hold the same with a second seed (the owner's worry: a fast recipe must not be brittle).
  J is chosen over per-sample models only if it also passes; L only if it passes on top.
- *Speed target:* on the cohort (8 samples, 16 vCPUs) the encoder's wall time is no longer than
  the binner's own stages without the pooled pass (E071: 40 minutes); the stretch goal is 15.
- *Validation* (job 2, once): the chosen recipe with the pooled pass, entirely through the
  product (`binner depth sample --halves`, `features: encoder`). **Keep and promote** if the
  cohort gives ≥ 309 NC with Q ≥ 398.8 and the five samples outside the probe ≥ 185 (E071: 188),
  and the purity guard holds on Oral and marine real against the current default (D051:
  purity not down by more than 0.01; an NC fall over 10% means *change*). If the fast recipe
  fails but A0 holds, promote A0 and record the speed as not reached (*change*). Then rebase
  `configs/taxonomy.yaml` on the new default and run the gold-standard suite (milestone,
  reported).

**Budget:** job 1 about 4 hours (mapping 8 samples, A0's training, five fast arms, CheckM2),
about $1; job 2 about 5 hours (mapping Oral and marine, three runs), about $1.5; the gold
suite about $2–3. Within the $8.

## Results

**Equivalence (Mac, `equiv72.py`, `equiv72-D20.json`):** for D20 (49,938 contigs of at least 1
kb; 1 epoch, 100,000 negatives, 4 threads, the same environment) `binner.encoder` and
`enc71.py` give the same embedding bit for bit (largest difference 0.0).

**Probe, round 1** (job `20261221t104752z-e072-probe`, commit `9b8ae3e`, 6.6 hours):
- *Split depth from the product:* mapping each of the eight samples and `binner depth sample
  --halves` took 3–4 minutes per sample; the depth it writes beside the halves equals the
  card's depth table on all 1,757,848 contigs (largest difference 0.0).

| Arm | Run | NC | MQ | Q | Steps per sample | Training per sample (5 threads) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| **A0** (E071's recipe) | `20261221T112422Z-7c0fe7` | **125** | 198 | 156.0 | 29,400 | 49–51 min |
| B (1 M negatives) | `20261221T133807Z-c2049d` | 112 | 185 | 144.9 | 7,410 | 12–13 min |
| B, seed 1 | `20261221T164737Z-90c70b` | 116 | 185 | 146.8 | 7,410 | 12–14 min |
| C (400 k) | `20261221T124132Z-c5cb6a` | 92 | 182 | 137.0 | 3,015 | 5–6 min |
| C, seed 1 | `20261221T145818Z-a26ad6` | 100 | 183 | 139.7 | 3,015 | 6 min |
| D (400 k, 8 epochs) | `20261221T131133Z-2b747d` | 94 | 179 | 136.4 | 1,608 | 3 min |
| D, seed 1 | `20261221T152736Z-79a5f6` | 84 | 177 | 133.6 | 1,608 | 3 min |
| JC (C, one model) | `20261221T161923Z-9aace0` | 86 | 168 | 124.3 | 3,195 | 4 min (one) |
| JD (D, one model) | `20261221T141516Z-06d72f` | 68 | 163 | 117.7 | 1,704 | 2 min (one) |
| JD, seed 1 | `20261221T155330Z-a32dc5` | 64 | 150 | 111.8 | 1,704 | 2 min (one) |
| L (A0's embedding, 32 Leiden runs) | `20261221T144123Z-9c6f90` | 122 | 198 | 155.4 | — | binner 6.2 min against 14.4 |

- **The halves rule passes:** A0 gives 125 (E071: 124 from a second mapping).
- **No faster recipe passes** (the line is 122 NC, Q 154.4). NC follows the number of
  optimizer steps: 29,400 steps give 125, 7,410 give 112–116, about 3,000 give 92–100 and
  1,608 give 84–94. Fewer negatives at the same batch size means fewer steps: the model is
  undertrained, not short of distinct negatives. Undertrained models also vary more between
  seeds (8–10 NC).
- **One model for all samples loses badly** (64–86), even at C's number of steps: a sample's
  own model matters.
- **L passes at the line** (122, Q 155.4 ≥ 154.4) without a second seed yet.

**Round 2, written before its runs** (same rule, same A0 reference). Round 1 says the steps,
not the negatives, are what training needs; a smaller batch keeps A0's steps per epoch at a
fraction of the work. Each arm runs with two seeds:

| Arm | Recipe | Steps per epoch | Work vs A0 |
| --- | --- | ---: | ---: |
| E | 1 M negatives, batches of 512 | 1,976 | 1/4 |
| F | 400 k negatives, batches of 204 | 2,020 | 1/10 |
| L, seed 1 | A0's embedding, 32 Leiden runs, seed 1 | — | Leiden 1/3 |
| EL | E's embedding, 32 Leiden runs | — | Leiden 1/3 |

The fastest of E and F that passes with both seeds is chosen; L joins it only if L passes with
seed 1 and on E's (or F's) embedding. If neither passes, A0 goes to validation (*change*: the
speed target is not reached).

**Round 2 results** (job `20261221t173211z-e072-round2`; a Spot reclaim stopped it after E and
F, at 85 minutes):

| Arm | Run | NC | MQ | Q | Steps per sample | Pairs seen | Training per sample |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A0 (round 1) | `20261221T112422Z-7c0fe7` | 125 | 198 | 156.0 | 29,400 | 60 M | 49–51 min |
| E (1 M, batches of 512) | `20261221T173511Z-b3b9c1` | 118 | 188 | 148.3 | 29,650 | 15 M | 13 min |
| F (400 k, batches of 204) | `20261221T181444Z-058612` | 115 | 188 | 147.6 | 30,300 | 6 M | 6 min |

- **Neither passes** (the line is 122 NC and Q 154.4); a second seed cannot change that. With
  A0's steps, a quarter of its pairs gives 118 and a tenth 115. B (the same 15 M pairs in
  7,410 steps) gave 112 and 116. So steps help a little, but the encoder's quality follows the
  pairs it sees: SemiBin2's 4 million negatives per epoch are not waste.
- **Decision by the rule:** A0, E071's recipe, goes to validation; the speed target is not
  reached (*change*). L is not adopted: it sits exactly on the line with one seed. A cheaper,
  data-driven way to shorten the Leiden grid (drop the runs whose clusters never win
  selection) is left for later.

**Validation, written before its runs** (job V; config `e072-val`: A0 with the default's
pooled pass, all through the product):
- *Cohort* (`prjna820119-megahit`, CheckM2): **keep and promote** with at least 309 NC, Q at
  least 398.8, and at least 185 NC on the five samples outside the probe.
- *Oral real* (truth; the product's own halves, mapped in this job): purity not down by more
  than 0.01 against the default's 0.8478 (run `20261217T175137Z-4ff6a9`); an NC fall over 10%
  means *change*.
- *Marine real is not run again.* It was E071's holdout, scored once with this recipe
  (`20261221T023959Z-3f02d1`: 88 NC, purity +0.002); A0 is that recipe, and the product's
  halves reproduce E071's results on the cohort (125 against 124). A second look would spend
  the holdout and about $1.3.
- *Leiden grid, a free analysis of A0's probe run* (`leiden72` below): of A0's 123 NC bins from
  Leiden runs, resolution 1 supplies 82, 5 supplies 29, 10 supplies 9, 30 and 50 supply 3, and 70,
  90 and 110 none (90 supplies 2 MQ bins). The 79 NC bins from percentiles 50 and 80 nearly all
  have a near-copy among percentile-100 clusters (bp Jaccard median 0.99), which is why L loses
  only at the margin. **Arm R, written before its runs:** resolutions [1, 5, 10, 30, 50] (60 runs
  instead of 96), on A0's embedding (`features: file`), seeds 0 and 1. R joins the default if
  both seeds give NC ≥ 122 and Q ≥ 154.4 on the probe, and if on the cohort, with the pooled
  pass and the validation run's own embedding, NC is within 3 and Q within 1% of the validation
  run. Otherwise the grid stays.
- *Reclaims:* the first validation job (`20261221t190400z-e072-val`) was reclaimed after 55
  minutes, an hour after round 2's. The encoder stage now keeps finished trainings and
  per-epoch checkpoints in the stage cache, keyed by its inputs, and the job copies that cache
  to the bucket every 3 minutes, so a reclaim costs at most an epoch (a resumed training equals
  an uninterrupted one bit for bit; a test). The validation runs again as job
  `20261221t200708z-e072-val2`, with arm R after it.
- *Gold-standard suite deferred (decided 2026-12-21, before the validation results):* it is
  reported, not a gate (D051), and costs about $3.6 and a day. If the encoder is promoted, the
  suite runs once at the next milestone, after E073, so a single run reports both changes.
  Promotion here rests on the cohort and the Oral purity guard.

**Validation results** (job `20261221t200708z-e072-val2`, commit `a0e3d3f`, 5.2 hours):

| Run | Config | NC | MQ | Q | NC outside the probe | Binning (min) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| E071 `20261220T191635Z-ba79a2` | E071's encoder (experiment tool), pooled pass | 312 | 526 | 406.7 | 188 | |
| `20261221T201004Z-6375af` | A0 through the product, pooled pass (`e072-val`) | 307 | 534 | 412.9 | 189 | 59.2 + 12.8 markers |
| `20261222T001404Z-de4d4c` | the same embedding, arm R's grid (`e072-val-r`) | 309 | 534 | 411.3 | 190 | 41.3 (markers cached) |

- *Encoder time:* the eight trainings ran at once, two threads each, 97–98 minutes
  (5,802–5,880 s, 29,340–29,400 steps); the stage took 98.7 minutes. The speed target is not
  reached, as recorded after round 2.
- *Cohort rule:* the full-grid run misses the NC line by 2 (307 against 309); Q (412.9 against
  398.8) and the five samples outside the probe (189 against 185) pass. The loss against E071
  sits in the three probe samples (118 against 124); outside them the product gains 1, and MQ
  and Q are higher than E071's (+8 and +6.2).
- *Arm R:* both probe seeds pass (`20261221T233359Z-196243`: 124 NC, Q 154.5;
  `20261221T235538Z-9b27dd`: 122 NC, Q 155.7; line 122 and 154.4), and on the cohort it is
  within its tolerances (+2 NC, Q −0.4%). Leiden takes 21.1 minutes instead of 36.7, and the
  binning stages 30% less time. **R joins the default** by its own rule.
- *The config to promote* (`configs/e072-promote.yaml`: the encoder, the pooled pass and R's grid)
  gives 309 NC, Q 411.3 and 190 outside the probe: every cohort condition holds. Stated plainly:
  with the full grid the product port misses by 2, and the two grids differ by 2 on the same
  embedding, so the port sits at about 307–309 against E071's 312, within the run-to-run spread
  we see (R's two seeds differ by 2 on three samples).
- *Oral real failed to run:* its first sample's reads were streamed from the bucket, the stream
  broke after 59 s (`gcloud storage cat` and strobealign exited 1, "error: IO"), and the run had
  no split depth. No Oral result was seen. The job script now copies each sample's reads to disk
  before mapping.

**Oral, written before its run** (job `e072-oral`): `configs/e072-promote.yaml` through the
product on `cami2-oral-megahit` (its own halves mapped first), then the same embedding with the
full grid (`e071-enc1k-pool`, label `E072-oral-full`) to tell R's effect from the encoder's.
Rule as above: the promoted config's bp-weighted purity no more than 0.01 below the default's
0.8478 (`20261217T175137Z-4ff6a9`) and NC not below 66 (73 less 10%). E071's encoder gave 73 NC
at 0.8410 there (`20261220T183417Z-036002`). If the guard holds, the config is promoted; if
only the full grid holds it, the encoder is promoted without R; if neither, the encoder stays
out of the default and E073 starts from the purity loss.

**Oral results** (job `20261222t012729z-e072-oral`, commit `00a40b1`, 3.4 hours). The product's
depth equals the card's on all 1,247,322 contigs (largest difference 0.0). Real counts from
E066's `gains66.py` (`gains66-cami2-oral-megahit.json` here):

| Run | Config | NC | Real NC | MQ | Q | Purity | Won / lost NC vs default | Time (min) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `20261217T175137Z-4ff6a9` | the default (D046, v0's features) | 73 | 67 | 107 | 89.31 | 0.8478 | | 24.3 |
| `20261222T020917Z-1e4229` | `e072-promote` | 71 | 66 | 108 | 89.37 | 0.8476 | +2 / −4 | 121.1 encoder + 20.6 |
| `20261222T043136Z-d81931` | the same embedding, full grid | 70 | 65 | 110 | 89.37 | 0.8473 | +1 / −4 | 21.2 |

- **The guard holds:** purity −0.0002 (limit −0.01), NC 71 (limit 66). By the rule the config is
  promoted with R's grid. As in E071, the encoder neither gains nor loses on CAMI II's real
  assemblies (−2 NC, −1 real, MQ and Q level): its gain is on real people (E071).
- **R's grid is not the cause of the −2:** the full grid on the same embedding gives 70.
- **Time:** the ten trainings ran at once with one thread each (16 vCPUs: 16 // 10 = 1, so six
  sat idle), 95–121 minutes; v0's own stages took 20.6 minutes against the old default's 24.3.
  The whole run takes about six times the old default's time on Oral.

## Verdict and next

**Keep: the encoder is the default (D054)**, as `configs/default.yaml` = `e072-promote`: E071's
recipe through the product (`binner depth sample --halves`, `features: encoder`), the pooled
pass and arm R's Leiden grid. `configs/taxonomy.yaml` is rebased on it (a test keeps the two
equal apart from the split); the taxonomy mode on the encoder is not yet measured.

| Tier | Old default | New default | Rule |
| --- | ---: | ---: | --- |
| Real gut cohort (CheckM2) | 221 NC, Q 378.9 (E070) | **309 NC**, MQ 534, Q 411.3 | ≥ 309, Q ≥ 398.8: holds |
| Oral real (truth) | 73 NC, purity 0.8478 | 71 NC, purity 0.8476 | purity −0.01, NC ≥ 66: holds |
| Marine real (holdout, E071) | 90 NC | 88 NC, purity +0.002 | held in E071 |

- **Speed: not reached (*change*).** Every cheaper recipe lost NC: the encoder's quality follows
  the pairs it sees (A0's 60 M per sample), not the number of distinct negatives or steps
  alone. Training is 98 minutes on the cohort (8 samples, 16 vCPUs) and 121 on Oral (10). Two
  fixes are left: give every vCPU work (Oral left six idle), and see more pairs per step for the
  same compute with in-batch negatives (each batch's other contigs as negatives, as COMEBin
  does), which E073 tests as a recovery upgrade first.
- **What changed for users:** the default needs each sample's halves (`binner depth sample
  --halves` from the same SAM, `binner depth merge --halves`, `binner run --split-depth`); the
  README shows it. Without them `binner run` stops with a message. The gold-standard cards have
  no halves yet: the milestone run after E073 maps their reads first.
- **Training is resumable:** finished trainings and per-epoch checkpoints are cached by their
  inputs, and the VM job syncs the cache to the bucket, so a Spot reclaim costs one epoch.
- **Next (E073):** recovery-focused encoder upgrades on the three-sample probe, with its
  trainings cached: in-batch negatives, COMEBin-style views (`aug`), and whether more pairs
  still pay (A0's saturation). Then the gold-standard milestone, once, for E072 and E073.

**Cost:** about $4.4 of the $8 (probe round 1 $1.65, round 2 $0.4, reclaims about $0.25,
validation about $1.25, Oral about $0.85).
