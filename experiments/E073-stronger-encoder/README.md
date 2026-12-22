# E073 — A stronger, faster encoder: an ensemble of cheaper encoders

Status: open (2026-12-22); design and rule written before any run · Branch:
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

None yet.
