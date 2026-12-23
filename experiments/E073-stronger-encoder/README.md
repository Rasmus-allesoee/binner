# E073 — A stronger, faster encoder: an ensemble of cheaper encoders

Status: done (2026-12-23); keep, recovery (D055) · Branch:
`exp/E073-stronger-encoder`
Datasets: `prjna820119-megahit-s3` (probe), `prjna820119-megahit` (decides NC),
`cami2-oral-megahit` (purity guard, D051)

## Question

The default's encoder (E071's recipe, D054) gives the real cohort 309 NC but trains for about
100 minutes, and every cheaper recipe lost NC (E072). The audit below adds a second fact: encoders
trained independently recover different genomes. Can an **ensemble of encoders**, each trained
more cheaply (in-batch contrastive training, as COMEBin), recover more genomes than one encoder,
at no more training time than today's?

## Research audit (2026-12-22, before choosing the design)

Published numbers are the authors' own unless stated; none is comparable with our run ids.

- **SCGBinner** (bioRxiv 10.64898/2026.09.07.749871, preprint; MIT, github.com/htaohan/SCGBinner,
  source read). COMEBin's training plus *marker-guided hard negatives*: contigs of one sample that
  carry the same single-copy family go into one batch as negatives of each other (`simclr.py`;
  only families on at least 128 contigs). **Correction to the first audit pass:** the paper is a
  *long-read* binner. Its abstract argues that long-read contigs carry more single-copy genes per
  contig, which is what makes the guidance work; its 38% gain is on a deep long-read soil
  metagenome. Short-read results were not found (bioRxiv refused automated reading twice).
  **Measured on our cohort** (`markers-779dd9…` from E072's cache, SemiBin2's 107 families): 6.7%
  of contigs of at least 1 kb carry a marker (30.5% of the bp); per sample a family sits on a
  median of 74 contigs, and only 2 of 856 sample-family groups reach SCGBinner's 128. Its
  mechanism would barely act on our short-read samples. E061 also found that purifying by markers
  alone makes clean-looking mixtures. Not an arm.
- **COMEBin** (Nat Commun 2024, 15:585; source read). In-batch NT-Xent on cosine similarity,
  temperature 0.07 when the assembly's N50 exceeds 10 kb and 0.15 otherwise, 6 views, 1,024
  contigs per batch, 200 epochs, AdamW (1e-3, weight decay 1e-4), cosine decay after epoch 10.
  Han et al. 2025 rank it first on real short-read multi-sample data (Human gut II: 1,187 NC
  against SemiBin2's 977, published). Our probe's N50 (contigs ≥ 1 kb) is 10–16 kb, at its
  switch.
- **Ensembles are where the published real-data gains are.** AVAMB (Commun Biol 2023) merges the
  bins of two autoencoders (VAMB and AAMB) and reports 29% more real NC genomes than VAMB alone,
  though AAMB alone is weaker than VAMB. MetaBinner (Genome Biol 2023) integrates k-means runs on
  different features and initialisations. Han et al. find bin refinement over several binners
  (MetaWRAP) gives the most MQ, NC and HQ MAGs. Our selection already does this over Leiden runs
  of *one* embedding; no binner we found ensembles independently trained encoders.
- **MAG-E** (bioRxiv 10.64898/2026.04.06.712906, preprint): on simulated gut short reads COMEBin
  has the best F-score and SemiBin2 the best precision; DAS Tool lowered performance below its
  input binners.
- **QuickBin** (Commun Biol 2026): CPU, marker-free, fast; reports COMEBin failing on 129 of 297
  samples. No head-to-head on human gut short reads found.
- **GenomeFace** (bioRxiv 10.1101/2024.02.07.579326): a composition network pretrained on 43,000
  genomes plus a coverage transformer; independent benchmarks find it fast and best on
  low-coverage and marine embeddings. Its weights need the owner's OK; it stays the fallback if
  our encoder stalls.
- **DeepMM** (bioRxiv 10.64898/2026.10.15.759294, abstract only): splits misassembled contigs
  before binning. E067 found chimera splitting worth at most 2 real genomes on Oral's real
  assembly. Not an arm.
- **CompleteBin, LLMBin** (pretrained DNA language models): need outside weights; no short-read
  ablation against 4-mers found. **TaxVAMB:** needs labels; taxonomy mode only.
- **No 2026 short-read binner clearly beats COMEBin and SemiBin2 on real data** (searched
  2026-12-22).

**Limits.** SCGBinner's and DeepMM's full texts and COMEBin's supplementary tables were not read
(bioRxiv refused automated access). Parts came through extracted summaries; the training details
of SCGBinner and COMEBin above were checked against their source code.

## Our own evidence (Mac, free, from runs already in the bucket)

**Where the default's near misses are** (cohort, `20261222T001404Z-de4d4c`, CheckM2): 309 NC and
225 MQ bins that are not NC.

| Completeness | Contamination < 5% | 5–10% |
| --- | ---: | ---: |
| > 90% | (NC) | 30 |
| 80–90% | 82 | 53 |
| 70–80% | 15 | 16 |
| 50–70% | 26 | 3 |

A further 34 bins are over 70% complete with at least 10% contamination. Both kinds of error are
common, so a mechanism that improves the representation as a whole is the better bet than one
that only cleans or only completes.

**Independently trained encoders recover different genomes** (`union73.py`, the probe's NC bins
matched across arms by shared contig bp, at least half of the smaller bin, same sample):

| Arms | NC each | NC genomes in the union |
| --- | --- | ---: |
| A0, the same embedding with arm R's grid | 125, 124 | 125 |
| A0's embedding, Leiden seeds 0 and 1 (R) | 124, 122 | 126 |
| A0 + E071's `aug` encoder | 125, 122 | 132 |
| A0 + SemiBin2's own model (`sbemb`, 2.5 kb floor) | 125, 116 | 137 |
| B + B seed 1 (each a quarter of A0's training) | 112, 116 | 125 |
| A0 + any one quarter-compute model | 125, 112–118 | 133–134 |
| A0, R, R seed 1, aug, sbemb, SemiBin2 | — | 141 |

Leiden seeds move 1–2 genomes; another training moves 7–12. Two quarter-compute models together
cover as many genomes as A0. A union overstates what selection can realise (bins near the 90%
line cross it by chance), so stage 1 below measures the realised gain.

## Design

**Ensemble members.** `encoder_members: K` trains K models per sample (seeds seed … seed+K−1;
member 0 is today's training, so its cache entries stay valid). The embedding is the K
members' outputs side by side.

**Two ways v0 uses an ensemble** (`ensemble: concat | pool`):
- *concat*: one kNN graph on all K x 100 columns (distances add across members), one Leiden grid.
- *pool*: one kNN graph and Leiden grid per member, every member's clusters in one candidate
  pool, then DAS Tool selection as today (the misfit tie-break uses all members' edges, each
  distance divided by its member's median). Leiden time grows K-fold.

**In-batch training** (`encoder_loss: ntxent`), after COMEBin within SemiBin2's model: the same
inputs and MLP; each training contig (≥ 2.5 kb) gives three views, the whole contig and its two
halves, each with its own 4-mers and depth; per epoch each contig contributes one random pair of
its views; the loss is NT-Xent on cosine similarity with temperature 0.1 over batches of 1,024
contigs (2,047 negatives per view); AdamW (1e-3, weight decay 1e-4), constant for 10 epochs,
then cosine decay to zero; the embedding is L2-normalised. With `encoder_augment`, one view of
each pair gets E071's `aug` (other samples' depth lowered, each column with probability 0.5 by
exp(−|N(0, 0.5)|); own-sample depth jittered by exp(N(0, 0.1))): the within-genome variation
E071 measured. Training work: an epoch is about 40,000 contig encodings per sample (A0 does 120
million). Timed on the Mac at D20's size (18,652 training contigs, 4 threads), a step takes about
180 ms, of which the batch similarity and loss take 80: per encoding, in-batch training costs
about 2.2 times A0's. So 200 epochs cost about 1/7 of A0's work, and 400 about 0.28.

## Plan and rule (written before any run)

All probe arms: `prjna820119-megahit-s3`, no pooled pass, R's Leiden grid, CheckM2 1.1.0 (v3
database), as E072. References: A0 125 NC, Q 156.0; R 124 / 122 with Leiden seeds 0 / 1. **Work**
is the sum of training CPU time over a run's trainings, relative to A0's.

**Stage 1 (no training; embeddings already in the bucket):** pool and concat of A0 + aug, of
B + B seed 1, and pool of B, B seed 1, C, C seed 1 (0.7 of A0's work).
- The ensemble is *realised* if A0 + aug gives at least 129 NC (A0 + 4, above the 2–3 seen
  between seeds) with Q at least 0.99 x 156.0, in either mode. The mode with more NC (ties: the
  higher Q, then concat for its time) is used in stage 2. If neither mode realises it, stage 2
  still trains the in-batch members, as a speed arm alone.

**Stage 2 (new trainings):** in-batch members, 200 epochs (seeds 0–3) and 400 epochs (seeds 0–3),
with `encoder_augment`; arms: members 0 and 1 of each recipe alone; 4 members of each recipe in
both modes; 2 members of the 400-epoch recipe in both modes (the same work as four 200-epoch
members); A0 + one 400-epoch member (pool, since the two kinds of embedding differ in scale).
Both modes run in one job rather than waiting for stage 1, which saves a second job. *Revised
before any run:* the first draft had 600 epochs, but the Mac timing above puts four 600-epoch
members at about 1.7 times A0's work, over the cap below.

**Choosing on the probe:**
- *Recovery candidate:* the arm with the most NC among those with work ≤ 1 (A0's) and Q ≥ 154.4
  (0.99 x A0), if it reaches at least 129 NC. It must reach at least 127 with a second set of
  seeds (seeds 4 onwards), run in the validation job before the cohort.
- *Speed candidate*, if no recovery candidate: the arm with the least work that reaches at least
  122 NC and Q ≥ 154.4 (E072's line), again with a second set of seeds.

**Validation (once; the cohort with the pooled pass, then Oral real):** reference 309 NC, MQ 534,
Q 411.3, 190 NC in the five samples outside the probe (`20261222T001404Z-de4d4c`); Oral 71 NC,
purity 0.8476 (`20261222T020917Z-1e4229`).
- **Keep, recovery:** cohort NC ≥ 315 (+6, twice the spread seen between ports and grids),
  Q ≥ 407.2 (0.99 x 411.3), outside the probe ≥ 190; or NC ≥ 306 with Q ≥ 415.4 (+1%) and MQ
  ≥ 534 (a quality gain without NC loss).
- **Keep, speed:** NC ≥ 306, Q ≥ 407.2, and the encoder's wall time on the cohort at most half
  of today's 98 minutes.
- **Time cap for any keep:** encoder plus binner wall time on the cohort no more than today's
  (98 + 41 = 139 minutes, 16 vCPUs).
- **Purity guard (D051), for any keep:** Oral real bp-weighted purity no more than 0.01 below
  0.8476, and NC no more than 10% below 71 (a larger fall means *change*).
- **Drop** if none holds; the default stays. A keep is promoted to `configs/default.yaml`, and
  `configs/taxonomy.yaml` is rebased on it.

**Budget:** the probe job (15 arms, both stages, about 7.5 hours) about $2; validation (second
seeds on the probe, the cohort, Oral) about $2. Within the $8.

**Probe job steps** (`vm-e073.sh`, in order): stage 1 (`mix` A0 + aug and B + B seed 1; pool and
concat of each), the two training runs (`e073-n200`, `e073-n400`: four members each, binned in
concat), the four single members, pool of each four, the 400-epoch pair in both modes, and A0 +
a 400-epoch member in pool.

## Measured so far (Mac, 4 threads, synthetic inputs; a rough timing, not a result)

| Training step | Contig encodings | ms per step |
| --- | ---: | ---: |
| Today's: 2,048 random pairs | 4,096 | 162 |
| In-batch: 1,024 contigs x 2 views | 2,048 | 133 |
| In-batch: 1,024 contigs x 3 views | 3,072 | 245 |

## Results

### First probe job (`20261222t142811z-e073-probe`, reclaimed after 8 of 15 arms)

Google reclaimed the Spot VM at 18:30 UTC, after 4 hours. **Work** is training CPU time
(seconds x threads) over A0's 44,804 (3 trainings x 5 threads, run `20261221T112422Z-7c0fe7`).
The in-batch members trained 12 at a time, one thread each.

| Arm (probe, no pooled pass) | Run id | NC | MQ | Q | Work |
| --- | --- | ---: | ---: | ---: | ---: |
| A0, today's encoder (E072) | `20261221T112422Z-7c0fe7` | 125 | 198 | 156.0 | 1 |
| A0 + aug, pool | `20261222T143117Z-1e9368` | 125 | 198 | 157.8 | about 2 |
| A0 + aug, concat | `20261222T145705Z-e078e8` | 124 | 200 | 157.0 | about 2 |
| B + B seed 1, pool | `20261222T151548Z-fb0748` | 118 | 194 | 151.6 | 0.5 |
| B + B seed 1, concat | `20261222T154140Z-24a9d8` | 115 | 189 | 148.2 | 0.5 |
| In-batch, 200 epochs, 4 members, concat | `20261222T160049Z-a64f63` | 126 | 202 | 159.9 | 0.35 |
| In-batch, 400 epochs, 4 members, concat | `20261222T164400Z-eb462d` | **130** | 198 | 157.0 | 0.71 |
| In-batch, 200 epochs, member 0 alone | `20261222T175013Z-228b83` | 128 | 201 | 158.6 | 0.085 |
| In-batch, 200 epochs, member 1 alone | `20261222T180902Z-ac707e` | 125 | 195 | 154.2 | 0.086 |

- **Stage 1: the ensemble is not realised.** A0 + aug gives 125 and 124 NC, not the 129 the rule
  asks; its union of 132 is not what selection picks. Pairing two quarter-compute trainings
  (B) loses 7–10 NC against A0.
- **Stage 2 so far:** the 400-epoch four-member arm is a recovery candidate (130 NC, Q 157.0,
  work 0.71). But one 200-epoch member alone reaches 128 and 125 at a twelfth of A0's work,
  and four of them together 126: the gain may come from the in-batch training, not from the
  ensemble. The 400-epoch members alone were lost to the reclaim, and they decide this.

### Revision after the first job (written before the second job)

The rule is unchanged. The remaining arms change as follows:
- **Run as planned:** the two 400-epoch members alone; the 400-epoch pair in both modes.
- **Dropped: four members in pool** (200 and 400 epochs). Pool builds one graph and Leiden grid
  per member, so it roughly quadruples Leiden; with four members' training on the cohort (32
  trainings on 16 vCPUs: about 45 and 90 minutes), both exceed the 139-minute time cap, so
  neither could be kept. Stage 1 already measured pool against concat (+1 and +3 NC).
- **Dropped: A0 + one 400-epoch member.** Its work (1.18) is over the cap of 1, so it cannot be a
  candidate, and stage 1 already showed that pairing A0 with another training is not realised.
- **Moved here from the validation job: the second set of seeds,** so that the cohort job runs
  only for a candidate that has passed it. Four 400-epoch members with seed 4 (members 4–7,
  Leiden seed 4) in concat, its member 0 alone, its first two members in concat; one 200-epoch
  member with seed 4 (the speed candidate's check). If the pair in pool mode is chosen, its
  second seed runs first in the validation job.
- **Tie-break, not covered before:** among arms with equal NC, the one with less work.

Second probe job steps: `checkm2db`; the 400-epoch members 0 and 1 alone; the 400-epoch pair
in concat and pool; `e073-n400-s4` (four members, seed 4) and from it member 0 alone and the
pair in concat (`e073-cat-s4`); `e073-n200-1s4`. About 3.5 hours, about $0.9.

### Second probe job (`20261222t184206z-e073-probe2`, all 13 steps, 3.5 hours)

| Arm (probe, no pooled pass) | Run id | NC | MQ | Q | Work |
| --- | --- | ---: | ---: | ---: | ---: |
| In-batch, 400 epochs, member 0 alone | `20261222T184510Z-262605` | 126 | 195 | 155.3 | 0.18 |
| In-batch, 400 epochs, member 1 alone | `20261222T190354Z-cf16ec` | 127 | 189 | 151.0 | 0.18 |
| In-batch, 400 epochs, members 0–1, concat | `20261222T192234Z-af7bdc` | 123 | 195 | 153.7 | 0.36 |
| In-batch, 400 epochs, members 0–1, pool | `20261222T194044Z-35db90` | **132** | 200 | 158.7 | 0.36 |
| *Second seeds:* 400 epochs, 4 members (seeds 4–7), concat | `20261222T200443Z-5d64e7` | 130 | 201 | 159.2 | 0.72 |
| 400 epochs, member seed 4 alone | `20261222T211216Z-6da30f` | 126 | 195 | 155.3 | 0.18 |
| 400 epochs, members seeds 4–5, concat | `20261222T213105Z-eccacd` | 129 | 194 | 156.1 | 0.36 |
| 200 epochs, member seed 4 alone (5 threads) | `20261222T214916Z-5441e0` | 127 | 197 | 156.7 | 0.13 |

- **One in-batch member is as good as A0 at a sixth to a twelfth of its work.** Six single
  members give 125–128 NC (A0 125); 400 epochs do not beat 200. Their Q varies more (151.0 to
  158.6, A0 156.0).
- **Concat of members is noisy** (pairs 123 and 129); four members give 130 with both seed sets.
- **Pool beats concat on the same embeddings in all three pairs measured** (+1, +3, +9 NC).
- **The rule's choice:** the recovery candidate is the 400-epoch pair in pool (132 NC, Q 158.7,
  work 0.36). Its second seed runs first in the validation job, as the revision above says. The
  speed candidate would be the single 200-epoch member (the least work with at least 122 NC and
  Q ≥ 154.4: 128, and 127 with seed 4).

### Revision before the validation job (written before it ran)

- **The pool pair's second seed is a gate inside the job:** members of seeds 4 and 5 in pool
  (`e073-pool-s4`, Leiden seed 4) must reach at least 127 NC, or the job skips the pair's cohort
  and Oral runs (`pass:` steps in `vm-e073.sh`).
- **No fallback to four members in concat.** If the pair fails its gate, the rule's next recovery
  candidate (130 and 130) is not validated: at the measured 0.34–0.4 s per step on one thread,
  its 32 cohort trainings take about 100 minutes, and with the binner's 41 about 143, over the
  139-minute cap, so it could not be kept.
- **The speed candidate runs in the same job, with a fixed precedence:** the recovery keep is
  judged first; the speed keep only if the recovery candidate is not kept or did not run. A
  separate job later would cost another day and about $0.6; here it costs about $0.4. Each
  candidate's Oral run happens only if its cohort NC is at least 306 (the least any keep allows).
- **Trainings start from scratch** (`E073_CACHE=cache-val`), so no probe training is reused and
  the encoder time is a whole training; markers come from E072's cache, as for the 41-minute
  reference. Encoder time is the run's `features` seconds; binner time is the rest.
- **Estimates:** the pool pair about 70 minutes of training (D30: 10,400 steps at about 0.4 s)
  and 59 of binning (a second kNN graph and Leiden grid, 15 minutes more), so about 130 of the
  139 allowed; the single member about 17 and 41.
- Configs: `e073-val-pool.yaml` and `e073-val-n200.yaml` are `configs/default.yaml` with each
  recipe's encoder keys and nothing else.

Validation job steps: `checkm2db`; `runf:e073-pool-s4:E073-n400x2-pool-s4:n400x2s4`; the gate;
the cohort with `e073-val-pool` and `e073-val-n200`; Oral with each, behind its cohort gate.
About 5.6 hours, about $1.4; E073 then totals about $3.3 of the $8.

### Revision while the validation job runs (written before any cohort result)

The owner asked that a run-time rule not block a promising upgrade by a small margin. The time
cap for a **recovery keep** becomes soft: encoder plus binner at most 139 minutes, or up to 10%
over (153 minutes), and then the overrun is reported beside the gain. The speed keep is
unchanged. With the margin, four members in concat (130 NC with both seed sets; about 143
minutes estimated) can be kept again, so if the pool pair fails its second-seed gate, a short
follow-up job validates it on the cohort and Oral (about $1).

### Validation job (`20261222t222645z-e073-val`, all steps, 5.8 hours, no reclaim)

The gate passed: the pool pair with seeds 4 and 5 gave 127 NC on the probe (MQ 197, Q 156.8,
`20261222T222951Z-125164`), exactly the 127 asked. Times are wall minutes on 16 vCPUs: the
encoder is the run's `features` time, the binner the rest (markers cached).

| Run (with the pooled pass) | Run id | NC | MQ | Q | Purity | Encoder + binner |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Cohort, today's default (A0, E072) | `20261222T001404Z-de4d4c` | 309 | 534 | 411.3 | | 98 + 41.6 = 139 |
| Cohort, **pool pair** | `20261222T225534Z-be5ab7` | **325** | 532 | 413.1 | | 65.2 + 57.6 = **122.8** |
| Cohort, single 200-epoch member | `20261223T012926Z-26ac39` | 321 | 522 | 406.5 | | 16.1 + 40.5 = 56.6 |
| Oral real, today's default | `20261222T020917Z-1e4229` | 71 | 108 | 89.4 | 0.8476 | 121.1 + 20.6 = 141.7 |
| Oral real, **pool pair** | `20261223T025721Z-3f1f0c` | **75** | 110 | 89.1 | 0.8447 | 29.8 + 25.5 = **55.3** |
| Oral real, single member | `20261223T035332Z-074da2` | 70 | 110 | 89.1 | 0.8431 | 7.9 + 16.6 = 24.5 |

The cohort split by sample (CheckM2 per bin, from each run's `metrics.json`). D10, D20 and D24
are the probe's samples, on which the arms were chosen; the other five are held out.

| Cohort run | Probe samples: NC / MQ / Q | Held-out five: NC / MQ / Q |
| --- | ---: | ---: |
| Today's default | 119 / 211 / 161.6 | 190 / 323 / 249.7 |
| Pool pair | 133 / 208 / 161.9 | 192 / 324 / 251.2 |
| Single 200-epoch member | 128 / 207 / 161.9 | 193 / 315 / 244.6 |

## Verdict: keep, recovery (D055)

**Every line of the rule holds for the pool pair:** cohort NC 325 ≥ 315, Q 413.1 ≥ 407.2, held
out 192 ≥ 190; 122.8 minutes ≤ 139, so the 10% margin was not needed; Oral real purity 0.8447 ≥
0.8376 and NC 75 ≥ 64. It is promoted to `configs/default.yaml`, and `configs/taxonomy.yaml`
is rebased on it. The speed keep is not judged (the recovery keep comes first); the single
member would have failed it anyway (Q 406.5 < 407.2).

**What the gain is, read candidly:**
- **The cohort's +16 NC overstates what new data will see.** Fourteen of the 16 come from the
  three probe samples. Their models were trained with the same seeds on the same contigs as the
  probe arms the rule chose, so the luck of that choice carries into the cohort. On the five
  held-out samples the gain is +2 NC, +1 MQ and +0.6% Q: no loss, but within the run-to-run
  spread. On the probe samples Q moves by +0.3 while NC rises by 14: bins crossed the 90% line
  rather than getting better overall.
- **What is solid is speed at no loss.** The cohort runs in 123 minutes instead of 139 (−12%)
  and Oral real in 55 instead of 142 (−61%; Oral's trainings are small and were limited by
  A0's ten single-thread trainings). Oral gains 4 NC and 2 MQ at 0.003 less purity.
- **One in-batch member alone is fast but loses quality.** Held out it gives +3 NC but MQ −8
  and Q −2.0%, and its Oral NC is 70. It is a possible fast mode (57 minutes on the cohort, 25
  on Oral) for users who accept that, not a preset now.
- **The rule was too weak on held-out samples.** It asked only for no loss outside the probe,
  and the validation reused the probe's seeds. A recovery keep should ask for its gain on
  samples that did not choose it, and validate with new seeds (lessons.md).

**Cost:** probe jobs about $1.9, validation about $1.4: E073 about $3.3 of its $8.

**Next:** the M3 milestone (STATE.md): the gold-standard suite on the encoder (each card needs
its halves' depth first), the taxonomy mode on the encoder, and the sealed test sets.
