# E074 — A contig-level cleaner: remove the contamination our markers miss

Status: planned (2026-12-23) · Verdict: — · Branch: exp/E074-gene-content-quality (when it
touches `src/`) · Datasets: prjna820119-megahit (decides), prjna820119-megahit-s3 (probe),
cami2-oral-megahit (truth guard), cami2-marine-megahit (holdout, once)

## Why this experiment (D056)

The owner chose recovery upgrades before the M3 milestone, and a cleaner as E074's core (D056):
something that decides which contigs inside a complete bin belong to another genome, with
selection by a better quality estimate as the quick first half. This note's first sections are
the diagnosis and the design direction; the question, the rule and the arms' details are written
by the session that runs it, before any run.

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
