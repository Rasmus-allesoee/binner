# E074 — A contig-level cleaner: remove the contamination our markers miss

Status: done (2026-12-23) · Verdict: drop (D057): gate G1 failed · Branch: exp/E074-gene-content-quality (when it
touches `src/`) · Datasets: prjna820119-megahit (decides), prjna820119-megahit-s3 (probe),
cami2-oral-megahit (truth guard), cami2-marine-megahit (holdout, once)

## Why this experiment (D056)

The owner chose recovery upgrades before the M3 milestone, and a cleaner as E074's core (D056):
something that decides which contigs inside a complete bin belong to another genome, with
selection by a better quality estimate as the quick first half. The owner approved CheckM2's
code (GPL-3.0) in `src/binner` (2026-12-23) and up to $6 of Spot VM time.

## Question

Can a contig-level cleaner, with CheckM2-scored selection as its quick first half, turn the
default's contaminated near-complete bins into NC genomes on real data, with the gain confirmed
by truth on Oral real and shown on cohort samples that chose nothing, at a run time users
accept?

## Plan and rule (written 2026-12-23, before any run)

Datasets: the cohort `prjna820119-megahit` (CheckM2 decides); its probe samples D10, D20, D24
choose settings and the other five (D25, D3, D30, D7, D9) are held out; Oral real
`cami2-oral-megahit` (truth: design and guard). Marine real waits for the milestone (D056).
The default's saved runs are the starting point: cohort `20261222T225534Z-be5ab7` (325 NC,
held out 192), Oral real `20261223T025721Z-3f1f0c` (75 NC, purity 0.8447).

**Stage 0, shared ground** (one Spot job, about 1.5 hours, about $0.4). Genes on every contig
of at least 1 kb (pyrodigal, metagenomic mode) and DIAMOND with CheckM2's database and settings,
for the cohort and Oral real: per-contig KO counts and protein metadata. On the Mac,
`checkm2-counts`: CheckM2 1.1.0's own features (20 amino-acid counts, protein length and count,
19,999 KO counts, pathway, module and category completeness) summed from those per-contig
counts, scored by its own models (gradient-boosting completeness and contamination, the
convolutional completeness network ported to PyTorch, its model choice by cosine similarity).
*Fidelity check:* on the default's 755 cohort bins against CheckM2's own report, NC status agrees
for at least 95% of bins and the median absolute difference is at most 2 points of completeness
and 1 of contamination. If it fails, fix it, or score fewer sets with CheckM2 itself.

**Stage 1, offline reach** (Mac, free; truth only to score):
- (a) *Selection:* each final bin may be replaced by the pool candidate inside it (at least 95%
  of the candidate's bp in the bin) with the best completeness − 5 × contamination by
  `checkm2-counts`.
- (b) *Ceiling:* truth-perfect cleaning of Oral real's bins (contigs of genomes other than the
  bin's main one removed).
- (c) *Scorers* of foreign contigs, by their AUC against truth in Oral real's bins that hold
  more than 90% of a genome without being NC, and on held-out synthetic bins:
  - S-heur: embedding distance to the bin's centre, depth deviation, duplicated KOs;
  - S-learn: gradient boosting trained on synthetic contamination (contigs of the nearest
    other bins injected into bins `checkm2-counts` rates NC with under 2% contamination; 3–30%
    of the host's bp; two retraining rounds without the real contigs it flags);
  - S-set: a small set network (attention over the bin's contigs), only if S-learn's AUC on
    Oral real is below 0.95;
  - Deepurify v2.4.3, only if a timing on five bins says all contaminated bins fit in one VM
    hour.
- (d) *Policies* on selection's output: P-check removes the top-m contigs by score, m chosen by
  `checkm2-counts` (completeness − 5 × contamination, at least 1 point better, at most 30% of
  the bin's bp); P-thr removes contigs scored above a threshold set on synthetic bins for 90%
  precision, without asking CheckM2.
- Reported: NC, MQ, Q and the grid by `checkm2-counts` on the cohort (all and held out), NC, real
  NC (gains.py) and purity by truth on Oral real, and both scorers on Oral real.

**Gate G1, before any code enters `src/binner`:** the best selection-plus-cleaner reaches at
least +15 NC on the cohort by `checkm2-counts`, and on Oral real its NC gain by truth is at least
half its NC gain by `checkm2-counts`, with purity not lower. Otherwise stop, report, and
recommend the next candidate.

**Stage 2, build and validate** (only after G1; about $2):
- The winner in `src/binner` behind config keys that default to the old behaviour. Settings are
  fixed on the probe samples and Oral real before the validation.
- One cohort run and one Oral real run with encoder seeds no earlier run used, scored by
  CheckM2 itself (cohort) and truth (Oral real).
- **Keep and promote** if all hold: cohort NC ≥ 331 (+6); held-out NC ≥ 196 (+4 over 192); Q ≥
  413.1; MQ ≥ 527 (−1%); Oral real NC by truth ≥ 75 (a cleaner that gains by CheckM2 but not by
  truth is selecting by the evaluator) and purity ≥ 0.8347 (D051); cohort run time ≤ 160
  minutes (123 + 30%), with a 10% margin (176) for this recovery keep.
- **Drop** otherwise: the keys leave `src`, the branch is pushed and named here.

Budget: stage 0 about $0.4, a Deepurify timing at most $0.5, stage 2 about $2; at most $6.

## Diagnosis (Mac, free; `near74.py` on the default's cohort run `20261222T225534Z-be5ab7`)

The default's 755 cohort bins by CheckM2 cell, with the selection's own marker estimate
(SemiBin2's 107 families, DAS Tool's quality) for the bins it picked, and the share of each
bin's bp that recruitment added after selection (`near74-prjna820119-megahit.json`):

| CheckM2 cell | Bins | Picked by selection | Our markers: completeness, contamination (medians) | Our markers see < 5% | CheckM2 contamination (median) | Recruited bp (median) |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| > 90 / < 5 (NC) | 325 | 313 | 95.3, 1.9 | 295 | 1.3 | 0.1% |
| > 90 / 5–10 | 40 | 39 | 91.6, 3.7 | 31 | 6.8 | 0.6% |
| > 90 / ≥ 10 | 20 | 20 | 86.0, 7.0 | 9 | 16.6 | 0.9% |
| 70–90 / < 5 | 86 | 80 | 72.0, 1.9 | 76 | 2.7 | 0.5% |
| 70–90 / 5–10 | 55 | 54 | 68.7, 2.8 | 42 | 6.7 | 0.8% |
| 70–90 / ≥ 10 | 19 | 18 | 72.0, 3.7 | 13 | 12.9 | 1.3% |

Readings:
- **Contamination is now the largest class we lose that SemiBin2 does not.** 60 bins are over
  90% complete but too contaminated for NC; SemiBin2 has 36 such bins (`20261219T050542Z-4405ef`),
  the old taxonomy mode 17 (`20261219T063128Z-2b9be7`). The encoder fixed most of the
  incompleteness: 86 bins at 70–90% and < 5% against 164 for v0 (E070) and 140 for SemiBin2.
- **The selection cannot see it.** For 31 of the 39 bins at > 90% / 5–10% that it picked, our
  marker estimate says under 5% (median 3.7% against CheckM2's 6.8%). It sees about half of
  CheckM2's contamination in every cell. E067 and E070 found the cause on real assemblies: a
  genome's own marker set is only partly assembled, so a second genome adds markers without
  duplicating them.
- **It is not recruitment.** Recruitment adds about 1% of these bins' bp. The contamination
  is in the candidates the selection picked.
- **Upper bound:** cleaning the 40 bins at > 90% / 5–10% to under 5% without losing 90%
  completeness would give +40 NC (325 → 365). E070 found a clean NC candidate already in the
  pool for 12 of 29 contaminated misses (v0's pool, CheckM2-scored); the rest needed contigs
  removed. Binette, which selects and recombines bins by CheckM2's models, reports 367 NC
  against DAS Tool's 334 on CAMI II mouse gut (published, AMBER).

## Evidence carried in

- E070 `ops70.py` (Oral real, truth): recombining whole candidates reaches at most +6 NC, so a
  better estimator that only re-selects may be small on CAMI's 3.2%-error assembly; contig-level
  eviction is where the room was (perfect cleaning +31 NC, +14 real).
- E070 `ko70.py`: duplicated single-copy KOs touched only 15% of mixed bins' foreign bp on
  Oral real, likely inflated by assembly bubbles from CAMI II's noisy reads. The cohort's
  modern reads carry about five times less noise, so the signal may be stronger there.
- E067: with labels, an in-bin classifier separates foreign contigs at AUC 0.976; the
  information is present, the labels are the problem.
- Circularity: a binner that selects by CheckM2 looks better when CheckM2 scores it. Truth
  tiers (Oral real, marine real) must confirm that CheckM2-chosen bins are truly cleaner.
- Licence: CheckM2 is GPL-3.0. Importing its models into `src/binner` would bind our licence;
  running it as a separate program would not. The repository has no licence yet.

## Design direction (2026-12-23, before any run)

**Why the cleaner is the core.** E070 measured on Oral real with truth that choosing better
among whole candidates adds at most +6 NC, while perfect contig-level cleaning adds +31 (+14
real). Published refiners (Binette, MetaWRAP, DAS Tool) only recombine whole bins.

A cleaner has two parts: a *scorer* (how likely each contig in a bin is foreign) and a *policy*
(which to remove, and when to stop).

- **Scorers:**
  - *Heuristic:* distance to the bin's robust centre in the encoder embedding (both members),
    depth-profile deviation, duplicated single-copy KOs (CheckM2's annotation).
  - *Learned, self-supervised by synthetic contamination* (transferred from single-cell doublet
    detection and from anomaly detection's outlier exposure, below): take bins CheckM2 rates NC
    and clean, inject contigs from their nearest other bins, and learn to tell injected from
    own contigs. Features describe each contig relative to its bin: embedding distance and
    rank, the share of its kNN inside the bin, depth correlation with the bin's median profile,
    KO duplication, length, GC. Gradient boosting first; a small set network (attention over
    the bin's members) only if it wins on held-out bins. Labels are exact by construction, so
    no truth enters the product.
  - *Bin-level proportions* (learning from label proportions): CheckM2's contamination per bin
    as a weak target for a per-contig scorer; a fallback if synthetic labels transfer poorly.
  - *Taxonomy partitions* (the taxonomy mode only; taxa files exist): split a bin by genus or
    species label and score the parts, Deepurify's structure with our labels.
- **Policies:** greedy removal in score order, each step kept only if CheckM2's quality
  (completeness − 5 × contamination) improves, against a threshold on the scorer alone. The
  second avoids selecting by the evaluator.
- **External baseline:** Deepurify (below), on the same bins, if a timing on a few bins fits
  the budget.
- **Ceiling:** truth-perfect cleaning on Oral real, remeasured on the encoder default.
- **Order:** Oral real's truth first (each scorer's AUC for foreign contigs in mixed bins,
  real NC after cleaning, against the ceiling), because truth cannot be gamed; then the
  cohort with CheckM2.
- **Selection, the quick first half:** CheckM2's models score the saved pool's candidates
  (Binette's design: genes called and annotated once). E070 found a clean NC candidate in the
  pool for 12 of 29 contaminated misses.

## Research beyond binners (2026-12-23)

- **Doublet detection in single-cell RNA-seq (scDblFinder; Germain et al., F1000Research
  2021).** A droplet holding two cells is the analogue of a bin holding two genomes. scDblFinder
  makes artificial doublets from pairs of different clusters, puts real and artificial cells
  in one kNN graph, and trains gradient-boosted trees on neighbourhood features (the share of
  a cell's neighbours that are artificial). It retrains two or three times, each time dropping
  real cells it flagged from the training set. Transfer: synthetic contamination from pairs of
  neighbouring bins, kNN features, iterative retraining.
- **Outlier exposure and synthetic anomalies** (anomaly detection): a detector trained against
  generated outliers generalises to real ones when the generated ones are hard. Hence nearest
  bins, not random ones, as the source of injected contigs.
- **Learning from label proportions** (Dulac-Arnold et al. 2019; a label-noise reduction by
  Zhang, Wang and Scott, arXiv 2006.07330): train an instance classifier when only each bag's
  class proportion is known. A bin is a bag and CheckM2's contamination a noisy proportion.
- **Deepurify** (Zou et al., Nat Mach Intell 2024; bioRxiv 10.1101/2023.09.27.559668; MIT;
  v2.4.3): the closest published learned cleaner. A multimodal language model, pretrained on
  reference genomes, matches each contig to a taxonomic lineage; the bin is partitioned by
  lineage into a tree, and a depth-first search keeps the nodes CheckM rates best (the README
  lists CheckM2). Authors' numbers: on a 379-person faecal cohort it rescued 70% of highly
  contaminated MAGs (≥ 50% complete, ≥ 25% contaminated) to medium or high quality, against
  1.4% for MAGpurify and 0.7% for MDMcleaner; the abstract reports +28.5% high-quality MAGs on
  human faecal data. A GPU (≥ 6 GB) is recommended and 32 GB RAM; CPU runs are "significantly
  slower"; the weights come from a Google Drive link.
- **MAG_Tools (Edelab), MAGRE, MAGpurify, MDMcleaner:** rule-based contig removal by coverage,
  k-mer composition, GC and taxonomy; Deepurify reports beating MAGpurify and MDMcleaner.

## Results (2026-12-23)

Scripts run on the Mac with `pixi run -e ml python <script>` from this folder (lightgbm and h5py
are in the `ml` environment); each writes the JSON named. Offline counts by `checkm2-counts` are
estimates from the default's saved runs, not harness runs; every truth number on Oral real that
the verdict uses was also logged with `binbench eval` (run ids below).

**Stage 0** (job `20261223t160834z-e074-annot`, 36 minutes, about $0.2): cohort 436,587 contigs
(2.10 Gbp), 2,191,134 genes in 7 minutes, DIAMOND 926,197 hits in 17; Oral real 259,436 contigs,
1,081,693 genes, 467,414 hits, 10 minutes in all. Per-contig counts are in
`binner/runs/E074/annot/` (`annot74.py`, `vm-e074.sh`).

**Fidelity** (`fidelity74-cohort.json`): on 753 of the default's 755 cohort bins, `checkm2-counts`
agrees with CheckM2 on NC status for 98.1% (319 NC against 325); median absolute difference 0.6
points of completeness and 0.08 of contamination (90th percentiles 8.2 and 1.7; means −2.4 and
−0.5, the genes of contigs under 1 kb are missing); 753 bins scored in 6 seconds. **Passed.**

**What CheckM2's contamination is on Oral real** (`calls74-oral.json`, truth): the bins it rates
over 90% complete at 5–10% contamination (37) are really contaminated: truth purity 0.85 (median),
completeness 0.93, 4.9% of bp from other genomes and 6.0% unknown (ambiguous or chimeric); 8
are NC by truth. Sibling strains are under 1% of the foreign bp. The contamination is real.

**The truth ceiling** (`ceiling74-oral.json`): removing every contig of another known genome
from every bin gives 79 NC (+4), purity 0.902; removing unknown contigs too gives 93 (+18),
purity 0.975. Unknown contigs, not known foreign ones, hold most of the room on Oral real.

**Selection, the quick half** (`selection74-*.json`; candidates inside a bin, best
completeness − 5 × contamination):

| Site | By `checkm2-counts` | By truth (Oral real) |
| --- | --- | --- |
| Cohort | NC 319 → 330, MQ 533 → 552, Q 417 → 444; held out 191 → 194 | — |
| Oral real | NC 117 → 123 | NC 75 → 71, MQ 110 → 112, Q 89.1 → 89.7, purity 0.845 → 0.858 (`20261223T170556Z-6be0b0`) |

**Scorers** (`clean74-*-base.json`): on synthetic contamination the learned scorer reaches AUC
0.997 (Oral real) and 0.997 (cohort); it leans on depth correlation, which separates a
neighbouring cluster but not a real contaminant. Against truth in Oral real's mixed bins:
learned 0.770, heuristic 0.651. Synthetic label noise by truth was near zero, so the gap is in
what the synthetic contaminants look like, not in their labels.

**Policies:**

| Policy | Cohort by `checkm2-counts` (held out) | Oral real by `checkm2-counts` | Oral real by truth |
| --- | --- | --- | --- |
| Before | NC 319, MQ 533, Q 417 (191) | 117 | NC 75, purity 0.845 |
| Learned, CheckM2 picks how much | 314, 554, 459 (184) | 125 | 63, 0.866 (`20261223T170620Z-601328`) |
| Learned, threshold | 320, 533, 419 (191) | 122 | 75, 0.851 (`20261223T170608Z-a9518c`) |
| Heuristic, CheckM2 picks how much | 320, 553, 459 (188) | 123 | 60, 0.862 (`20261223T170632Z-77a84e`) |

**Where it is limited** (Oral real, truth):
- *The policy* (`diag74-oral.json`): with a perfect scorer (truth's flagged contigs first),
  letting `checkm2-counts` choose how many to remove gives 73 NC; with a guard on removed bp,
  75; removing exactly the flagged contigs, 93. CheckM2 cannot see where a bin becomes clean: it
  barely notices contigs without its genes, own or foreign.
- *The information* (`diag74b-oral.json`, `diag74c-oral.json`): trained on truth labels and
  cross-validated by bin, gradient boosting on lib74's features reaches AUC 0.746 (flagged) and
  0.781 (foreign against own); a set network (a transformer over each bin's contigs, with raw
  embeddings, depth profiles and single-copy KOs) 0.789 and 0.787. The best threshold gives 75
  and 76 NC. The contamination left in the encoder's bins looks like its host in depth,
  composition and gene content; no scorer on these inputs can remove it, so S-set's synthetic
  version and S-learn's label-proportion fallback were not run.
- *Labels as an independent check* (`genus74-*.json`, `species74-*.json`; the species runs
  keep the genus field names): of the 38 Mbp selection removes on Oral real, truth says 56% is
  the bin's own genome, 25% foreign, 19% unknown; Metabuli species labels say 62% own species,
  23% other, 16% none, so species labels track truth. On the cohort selection removes 69 Mbp:
  45% own species, 34% other species, 21% unlabelled. About half of what CheckM2-guided removal
  takes is the genome itself, on real data too.

**Deepurify was not run.** The truth stage failed first: removing known foreign contigs is worth
at most +4 NC on Oral real, and supervised models on our inputs reach +1. Deepurify splits bins
by reference lineage, the same information as our taxonomy mode's genus split, which the M3
milestone measures on the encoder.

## Verdict: drop (D057)

Gate G1 fails on both of its conditions: no cleaner reaches +15 NC on the cohort even by
`checkm2-counts` (−5 to +1), and selection's +11 there comes with −4 on Oral real by truth (the
gate asked for at least +3). Nothing enters `src/binner`. Branch `exp/E074-gene-content-quality`
holds the scripts; the note and scripts are merged to main.

**What it settles.**
- CheckM2-guided refinement (re-selection or contig removal) raises CheckM2's NC while lowering
  true NC: choosing with the evaluator is not a gain.
- The contamination in the encoder's near-complete bins is real (truth purity 0.85) but looks
  like its host to every feature we have, including a set network trained on truth. Removing it
  needs a new kind of evidence, not a better model on the same evidence.
- Synthetic contamination from neighbouring clusters teaches depth, which real contaminants
  share. Synthetic negatives must reproduce the real confusion to teach anything.

**What it leaves.** `checkm2-counts` reproduces CheckM2 from per-contig counts in seconds (98%
NC agreement), with the cohort's and Oral real's counts in the bucket. Future experiments can
score cohort binnings on the Mac instead of a 30-minute CheckM2 step on the VM; the harness
still decides with CheckM2 itself.

**Cost:** about $0.2 of the $6 (one 36-minute Spot job); the Mac did the rest.

**Next:** new evidence for look-alike contigs, tested with this experiment's yardsticks before
any build (D057): the assembly graph (contigs adjacent in each sample's MEGAHIT graph; GraphBin2
and UnitigBIN refine bins this way), and a pretrained composition model (GenomeFace, trained on
43,000 genomes; best embedding accuracy on CAMI II marine and plant in a 2025 benchmark).
