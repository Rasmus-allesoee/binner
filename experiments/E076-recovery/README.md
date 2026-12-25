# E076 — The next recovery upgrade, chosen by its evidence-limited ceiling

Status: done (2026-12-25): keep T-rec in the taxonomy mode (D060); fragment views modify · Branch: `exp/E076-recovery` (merged)
Datasets: `prjna820119-megahit` (the real cohort; decides NC, CheckM2), `cami2-oral-megahit`
(truth; purity guard, D051); marine real untouched (milestone)

## Question

The default (D055) gives the real cohort 325 NC and Oral real 75. E074 and E075 closed the
cleaning routes: no evidence repairs the near-complete but contaminated bins. Which upgrade can
recover genomes the default now gets poorly or not at all, judged by what a model could reach
with the evidence the mechanism would actually see (D059), and can we build it?

## Where genomes are lost now (diagnosis, before the bar)

**Oral real, truth** (`losses67.py` on the default's bins, run `20261223T025721Z-3f1f0c`):
405 genomes have a copy of at least 200 kb, but only 117 have a copy holding 90% of the
genome's length; 288 are lost at **assembly** (CAMI II's reads differ from their genomes at
3.2%, E066). Of the 117, the default gets 71 as real NC (75 NC in all). Perfect versions of one
mechanism on top of the default: recruiting the copy's unbinned contigs ≥ 1 kb 74 real (79 NC),
≥ 500 bp 80 (92), cleaning 80 (99), merging 71 (75), all three 109 (194). Oral real cannot show
a completion gain: its room for recruitment is +3 to +9 real genomes.

**The cohort, CheckM2** (`where76.py`, the default's run `20261222T225534Z-be5ab7`; a bin's
genome approximated by its bp-majority Metabuli species, its size by bp / completeness):

| Class (CheckM2) | Bins | Median completeness | Est. missing | Own-species unbinned ≥ 1 kb | 500–999 bp | In other bins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NC | 325 | 98.7 | 36 kb | 70 kb | 16 kb | 10 kb |
| > 90%, 5–10% ("dirty") | 40 | 94.8 | 134 kb | 107 kb | 33 kb | 15 kb |
| 70–90%, < 5% ("incomplete") | 86 | 85.6 | 444 kb | 148 kb | 73 kb | 36 kb |
| other MQ | 81 | 79.0 | 611 kb | 172 kb | 119 kb | 35 kb |

- The incomplete bins have about twice the own-species unbinned DNA of NC bins (whose 70 kb is
  the floor: other strains, plasmids, label noise): **completion** is a real route on the
  cohort. For 58% of them, the own-species unbinned DNA of at least 500 bp is at least half the
  estimated missing part. About two thirds of the missing part is not in labelled contigs
  ≥ 500 bp (below 500 bp, unlabelled, or never assembled).
- 59 of the 86 incomplete bins have an NC bin of the same species in another sample.
- **The room, species labels as the oracle** (`room76.py`; contigs ≥ 1 kb only, since those
  below carry no gene annotation): each non-NC bin takes the unbinned contigs of its species.

| Oracle (cohort, `checkm2-counts`) | NC | MQ | Q | Held out: NC | MQ | Q |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| The default | 319 | 533 | 417.3 | 191 | 325 | 254.4 |
| + own-species unbinned contigs | **343** | 551 | 427.1 | **207** | 337 | 259.8 |
| + also from bins below MQ | 343 | 557 | 430.2 | 207 | 341 | 262.1 |
| + also from other non-NC bins | 352 | 563 | 436.1 | 213 | 344 | 266.0 |
| + own-genus unbinned contigs | 330 | 512 | 399.3 | 197 | 314 | 243.6 |

**Why the default leaves these contigs out.** The recruiter (E062/E063, `recruit: learned`)
was built and tuned on CAMI II before the encoder: a softmax regression on 4-mers and depth,
accepted only if the likelihood recruiter agrees and the contig's depth is typical of the bin
under a negative-binomial model. It never sees the encoder's embedding. E070/E071 showed that
real genomes vary in depth along their length across people, which is exactly what such depth
gates reject and what the encoder learned to tolerate.

## Research audit (2026-12-24)

- **Completion refiners.** GraphBin2, BinSPreader and UGMAGrefiner (2023) propagate bins along
  the assembly graph; E075 measured MEGAHIT's graph as weak on real assemblies (joins cross
  genomes about half the time). Most binners discard short contigs; these refiners target them.
- **Across samples.** MAGmax (Yazhini and Söding, Bioinformatics 2025) merges and reassembles
  the bins of one genome cluster across samples, taking sequence from low-completeness,
  high-purity bins, and reports more and better dereplicated MAGs than dRep (its output is one
  MAG per cluster, not per-sample bins). The cohort's own NC bins are references that no
  database holds.
- **Reassembly.** MetaflowX (NAR 2025) reports about +5.6% completeness and −53% contamination
  from bin reassembly; Pangaea and BASALT (Nat Commun 2024) reassemble too. It needs reads and
  an assembler per bin, so its ceiling cannot be measured on the Mac.
- **Beyond binners.** Assigning unlabelled points to known clusters with a "none of them"
  option is open-set recognition with positive-unlabelled data (OpenCon assigns by prototypes
  in a contrastive space; PU learning treats the bins as positives, the rest as unlabelled);
  single-cell label transfer (Seurat anchors, scANVI) moves labels between batches through
  mutual nearest neighbours, the cohort's samples being batches that share species.

## Shortlist

| Candidate | Stage it targets | Room (where measured) |
| --- | --- | --- |
| **R-emb:** an embedding-aware recruiter | completion: unbinned contigs near their genome in the encoder's space | cohort oracle +24 NC (+16 held out) |
| **R-xs:** a cross-sample homology recruiter (contigs aligned to the same species' NC bin in another sample) | completion, new evidence | the same room, for the 59 of 86 incomplete bins with a reference |
| **T-rec:** label recruitment in the taxonomy mode (Metabuli's own labels, opt-in) | completion | the oracle row is this mechanism (+24) |
| **Pool+:** more diverse encoders in the pool | clustering and selection | union +9 to +16 on the probe; realized +2 held out (E073) |
| **Reasm:** reassembling near-miss bins from their reads | assembly | not measurable on the Mac |

## The bar (written 2026-12-24, before any ceiling check)

**Evidence-limited ceiling**, per candidate: a model fitted on labels, using only the evidence
the mechanism would see, applied to the default's bins.
- *Cohort* (`checkm2-counts`): the model is trained on other samples' Metabuli species labels
  (folds by sample), so each sample is scored by a model that never saw its labels; labels are
  targets only, never inputs (except T-rec, whose input is Metabuli's real output). Contigs
  without a label are predicted like the rest, so no missing-label leak (E075).
- *Oral real* (truth): the same model fitted on truth, folds by sample.

**A candidate clears the bar if** its ceiling reaches, on the cohort, NC ≥ 329 (+10) and on
the five held-out samples ≥ 197 (+6), MQ and Q not lower; at least 85% of the added bp that
carries a genus label carries the bin's majority genus; and on Oral real truth NC ≥ 75 with
bp-weighted purity ≥ 0.8397 (−0.005). The run-to-run spread is 2–3 NC, and a truth-free
version realises only part of a ceiling, so +10 leaves room for realising half.

**Then, before any VM time, a truth-free gate on the Mac:** the built mechanism (no labels)
on the same bins must reach NC ≥ 325 (+6) and held out ≥ 195 (+4) by `checkm2-counts`, the
85% own-genus line, and Oral real truth NC ≥ 75 and purity ≥ 0.8397. If no candidate clears
the bar, try the next idea on the shortlist (diagnose, change, re-test) before stopping.

The VM rule for the build comes after the gate, before its runs.

## Iteration log (each change written before its run)

1. **Ceilings** (`rec76.py`): R-emb and R-xs on the cohort and Oral real (results below).
2. **Truth-free R-emb, homology labels** (`xs76.py`, `real76.py`): labels from alignment to the
   cohort's own NC bins (references chosen by our 107-marker estimate).
3. **Redundancy veto** (`self76.py`): reject a contig covered >= 20% by the bin's own contigs.
4. **Truth-free R-emb, periphery labels** (`per76.py`): hidden outer members and hidden whole bins.
5. **T-rec** (`trec76.py`): the taxonomy mode's own Metabuli species labels.
6. **Own-sample depth gate** (written 2026-12-24 before its run): the wrong additions on Oral
   real are other strains of the bin's species; E071 found a real genome's own-sample depth
   stable along its length. A contig may join a bin only if its own-sample log depth deviates
   from the bin's median by no more than the 95th percentile of the bin's own members'
   deviations (per bin, no labels, threshold fixed here). Applied to T-rec and to iteration 2.

7. **Short-fragment views for the encoder** (`enc76.py`, written before its run): the
   diagnosis below (the missing contigs are short, and short contigs have the poorest
   neighbourhoods) points at the representation. Probe on one sample first: the kNN (20)
   same-species share by length band, the default's views against added 1-2.5 kb fragment
   views (same seed and epochs); the binning probe on the VM follows only if the 1-2.5 kb
   shares rise by at least 0.03 with the >= 2.5 kb shares not lower by more than 0.01.

8. **T-rec with a split-depth chimera filter** (`chim76.py`, written 2026-12-25 after the
   fragment-view VM verdict, before its run). Iteration 5-6's T-rec missed only Oral real's
   purity line, and 10% of its added bp is chimeric contigs (truth: aligned to two genomes).
   A chimera's halves come from different genomes, so their read counts disagree beyond
   Poisson noise in the samples where those genomes' abundances differ; the product already
   measures each contig's two halves per sample (`binner depth`, E072). Statistic, fixed here:
   per sample j, counts c = half depth x half length / 150, Anscombe A(c) = 2 sqrt(c + 3/8),
   D = mean over samples with c1 + c2 >= 4 of (A(c1) - A(c2))^2 / 2 (about 1 for an unbroken
   contig with Poisson counts). A contig is flagged if D exceeds the 99th percentile of D
   among the run's binned contigs of at least 1 kb (truth-free, per run); contigs with no
   informative sample pass. The flag removes T-rec candidates only. Arms: T-rec (rank0,
   nodup) + veto + depth gate (iteration 6's best) with and without the filter; scored as
   before against the same Mac gate (cohort >= 325, held out >= 195, own genus >= 85%; Oral
   real NC >= 75, purity >= 0.8397). Also reported: the flag's AUC for chimeric against
   correct additions on Oral real (truth), and how much correct bp it removes.
9. **T-rec with a neighbourhood-majority gate** (`chim76.py`, written 2026-12-25 after
   iteration 8 failed and after a diagnostic on Oral real's T-rec candidates by truth, which
   showed the encoder's kNN neighbourhood separates other genomes from correct additions while
   nothing tried separates chimeric ones). The gate, fixed here and not tuned: a candidate
   joins only if the bin holds at least half of its binned 20 nearest neighbours (the
   canonical majority, as in label propagation). Arm: T-rec rank0 + veto + depth gate + this
   gate, against the same Mac gate. Shown but not eligible for the decision, because its
   threshold was read off the Oral real diagnostic: kNN share >= 0.2 of all 20 neighbours.

## Results on the Mac (no cloud cost)

### Iteration 1: ceilings (`rec76.py`; cohort `checkm2-counts`, Oral real truth)

Each unbinned contig of at least 1 kb against its 3 nearest bins by the embedding; a
gradient-boosting model fitted on labels (cohort: Metabuli species, out of fold by sample;
Oral: truth). Best thresholds shown; full sweeps in `rec76-*.json`.

| Arm | Cohort NC | Held out | MQ | Q | Own genus | Oral NC | Oral purity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| The default | 319 | 191 | 533 | 417.3 | | 75 | 0.8447 |
| Label oracle, 3 nearest bins, all bins | 325 | 195 | 552 | 425.9 | 1.00 | 78 | 0.8496 |
| Label oracle, 3 nearest, only CheckM2-non-NC bins | 340 | 204 | 552 | 428.1 | 1.00 | | |
| R-emb (t 0.5 cohort; 0.8 Oral) | **329** | **200** | 555 | 429.3 | 0.89 | 75 | 0.8431 |
| R-emb, only CheckM2-non-NC bins (t 0.5) | 334 | 203 | 555 | 429.4 | | | |
| R-emb without depth (t 0.6) | 326 | 196 | 554 | 429.3 | 0.93 | 75 | 0.8414 |
| R-xs, + homology to other samples' NC bins (t 0.8) | 324 | 196 | 554 | 429.0 | 0.98 | | |

- R-emb clears the bar's cohort lines at t 0.5 and Oral real's at t >= 0.8, not at one
  threshold: a marginal pass. The candidate set holds the room (340 of the 343 oracle); the
  losses come from adding same-species DNA to bins that are already complete.
- The model uses the embedding's neighbourhood (kNN share 0.40 of the gain, Leiden stability
  0.20, distance 0.12); depth adds little. Simple rules on those two features gain +3 to +5.

### Iterations 2-6: truth-free versions (Mac gate: cohort >= 325 and held out >= 195, own genus >= 85%, Oral real NC >= 75 and purity >= 0.8397)

| Version | Cohort NC | Held out | MQ | Q | Own genus | Oral NC | Oral purity | Oral bp precision |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Homology labels (t 0.9, nodup) | 325 | 196 | 561 | 432.5 | 0.91 | 68 | 0.8233 | 0.46 |
| + cleaned labels, veto, depth gate (t 0.8) | 328 | 199 | 558 | 431.5 | 0.87 | 72 | 0.8301 | 0.52 |
| Periphery labels (calibrated t 0.32 / t 0.9) | | | | | | 63 / 73 | 0.823 / 0.840 | 0.32 / 0.47 |
| T-rec: Metabuli species, nearest bin, nodup | 332 | 198 | 556 | 432.1 | 1.00 | 76 | 0.8381 | 0.63 |
| T-rec + redundancy veto | 334 | 199 | 556 | 432.5 | 1.00 | 76 | 0.8388 | 0.65 |
| T-rec + veto + depth gate | 333 | 199 | 557 | 432.8 | 1.00 | 76 | 0.8396 | 0.66 |

- **No default-mode version passes.** Labels from homology to the cohort's own NC bins are
  species-level (81% agree with Metabuli's species on the cohort, 55-58% with truth on Oral
  real), so the recruiter learns "same species" and on Oral real, where sister strains share
  samples, adds the wrong strain (bp precision 0.46-0.52; NC 68-72). Labels from the bins' own
  hidden periphery do worse on real unbinned contigs (precision 0.32-0.47) than their
  calibration promises (recall 0.86 at 2% false accepts): a bin's members do not look like
  the contigs left outside it (E068's lesson).
- **T-rec, for the taxonomy mode, misses the Oral real line by 0.0001** (0.8396 against
  0.8397) while giving the cohort +14 NC (+8 held out), MQ +24, Q +15.4. Its wrong additions
  on Oral real (truth): other strains of the species 16% of the bp, chimeric contigs 10%,
  strain-shared contigs 5%, other species 2%. The bar is kept as written.
- The redundancy veto removes little (few wrong additions overlap the bin's own contigs), and
  the depth gate moves purity by +0.0008: CAMI II's sister strains differ in sequence more than
  in abundance.

### Where the missing contigs are (cohort, the label oracle's additions)

| Contig length | Share of the oracle's added bp | Share of all bp binned | kNN same-species share |
| --- | ---: | ---: | ---: |
| 1-1.5 kb | 0.245 | 0.39 | 0.553 |
| 1.5-2.5 kb | 0.274 | 0.48 | 0.653 |
| 2.5-5 kb | 0.226 | 0.63 | 0.717 |
| 5-10 kb | 0.125 | 0.75 | 0.789 |
| >= 10 kb | 0.130 | 0.90 | 0.877 |

Short contigs are half of what is missing, and the encoder (trained on contigs >= 2.5 kb,
views >= 1.25 kb) places them worst.

### Iteration 7: short-fragment views (`enc76.py`, Mac; one member, 200 epochs, seed 0, no pooled pass)

kNN (20) same-species share by contig length, the default's views → with fragment views:

| Sample | 1-1.5 kb | 1.5-2.5 kb | 2.5-5 kb | 5-10 kb | >= 10 kb |
| --- | --- | --- | --- | --- | --- |
| D20 | 0.491 → 0.548 | 0.584 → 0.642 | 0.661 → 0.718 | 0.754 → 0.781 | 0.883 → 0.885 |
| D10 | 0.547 → 0.600 | 0.653 → 0.695 | 0.730 → 0.761 | 0.809 → 0.821 | 0.886 → 0.885 |
| D24 | 0.538 → 0.582 | 0.662 → 0.699 | 0.753 → 0.783 | 0.816 → 0.827 | 0.871 → 0.874 |

The proxy criterion (1-2.5 kb +0.03, longer not lower by 0.01) holds in every sample. Binned
by v0 (`binner run`, `configs/e076-file.yaml`; graph, Leiden grid, selection, recruitment),
scored by `checkm2-counts` (`score76.py`):

| Probe (D10, D20, D24) | NC | MQ | Q | D10 | D20 | D24 |
| --- | ---: | ---: | ---: | --- | --- | --- |
| The default's views | 127 | 201 | 159.5 | 40 / 66 / 50.3 | 44 / 67 / 55.1 | 43 / 68 / 54.1 |
| + fragment views | **132** | **209** | **163.2** | 42 / 68 / 50.5 | 46 / 70 / 56.8 | 44 / 71 / 56.0 |

Every sample gains NC, MQ and Q; binner time is unchanged (Leiden 32 minutes on the Mac).
E073's single in-batch members ranged 125-128 NC on the probe across seeds.

**Second seed** (seed 1 for the encoder and Leiden, both arms; run while the VM job ran,
after the VM rule was written; the rule is unchanged):

| Probe, seed 1 | NC | MQ | Q | D10 | D20 | D24 |
| --- | ---: | ---: | ---: | --- | --- | --- |
| The default's views | 128 | 200 | 160.6 | 40 / 61 / 48.2 | 47 / 71 / 57.9 | 41 / 68 / 54.5 |
| + fragment views | 126 | **210** | **164.7** | 38 / 67 / 50.7 | 46 / 72 / 58.6 | 42 / 71 / 55.4 |

Over two seeds the NC gain is within the seed spread (+5, then -2; mean +1.5), while MQ
(+8, +10) and Q (+3.7, +4.0, about +2.4%) rise with both seeds and in all six sample runs
(MQ +1 to +6, Q +0.1 to +2.5 per sample). So the probe supports a quality gain, not a
recovery gain: the VM's recovery line (+6 NC) is unlikely, and its quality line depends on
NC not falling by chance.

## The VM rule (written 2026-12-24, before any VM run)

**Build:** `encoder_fragments` in `binner.encoder` (default 0 keeps today's training and its
cache keys): each training contig gets that many fixed fragment views (1-2.5 kb, at most half
the contig), depth re-sampled at the fragment's length each epoch; pairs are a long view and a
half or fragment. The candidate is `configs/default.yaml` + `encoder_fragments: 4`.

**Runs** (`vm-e076.sh`, C3D Spot, one job; new seeds: `seed: 8`, members 8 and 9, Leiden 8,
which no earlier run used): the default and the candidate, paired, on the cohort (with the
pooled pass; CheckM2), then on Oral real (truth) if the candidate's cohort NC is not lower.

**Keep (promote to `configs/default.yaml`, rebase `configs/taxonomy.yaml`)** if, against the
paired default run:
- *recovery:* cohort NC +6 or more, the five held-out samples (D25, D3, D30, D7, D9; never
  used to design or choose this arm) +3 or more, Q not lower, MQ not lower by more than 5; or
- *quality:* cohort NC not lower, held-out NC not lower, and MQ +10 or more or Q +1% or more;
- and the purity guard (D051): Oral real bp-weighted purity no more than 0.01 below the paired
  default's, NC no more than 10% below;
- and encoder plus binner wall time on the cohort at most 10% over the paired default's.

**Drop** otherwise; **modify** if NC is not lower but no keep line is met (report and stop).
Budget: about 6.5 VM-hours, about $1.6 (cap: `--max-hours 10`, about $2.4).

### Fragment views on the VM: modify (job `20261224t204301z-e076-val`, about $1.75)

| Run (seed 8) | Run id | NC | Held out | MQ | Q | Purity | Binner min |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cohort, the default | `20261224T204607Z-f07d36` | 323 | 196 | 534 | 413.6 | | 123.4 |
| Cohort, + fragment views | `20261224T232119Z-df8f67` | 325 | 197 | 540 | 415.5 | | 121.5 |
| Oral real, the default | `20261225T015454Z-2bf3f5` | 70 | | 111 | 90.78 | 0.8452 | 55.7 |
| Oral real, + fragment views | `20261225T025122Z-69dc1e` | 76 | | 111 | 90.90 | 0.8432 | 54.1 |

Against the rule: NC +2 and held out +1 (recovery needs +6 and +3); MQ +6 and Q +0.5% (quality
needs MQ +10 or Q +1%); purity −0.002 and time −2% pass. NC is not lower, so the verdict is
**modify**: not promoted. With the two Mac probes (NC +5, −2; MQ +8, +10; Q +2.3%, +2.5%) the
views give a small, consistent quality gain (MQ +6 to +10, assigned fraction +1.2 points on
the cohort) and no reliable NC gain. `encoder_fragments` stays in `src/` at 0 (off).

### Iterations 8-9: T-rec's wrong additions (`chim76.py`; Mac)

| T-rec arm (taxonomy mode) | Cohort NC | Held out | MQ | Q | Oral NC | Oral purity | Precision bp |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| The default (no T-rec) | 319 | 191 | 533 | 417.3 | 75 | 0.8447 | |
| Iteration 6: KO nodup + veto + depth | 333 | 199 | 557 | 432.8 | 76 | 0.8396 | 0.660 |
| 8: + split-depth chimera filter | 331 | 199 | 557 | 432.7 | 76 | 0.8397 | 0.662 |
| **9: + neighbourhood majority** | **328** | **197** | **559** | **432.9** | 75 | **0.8407** | 0.680 |
| 9 without the veto | 327 | 197 | 560 | 433.2 | 75 | 0.8404 | 0.674 |
| 9 with our 107 markers as nodup, no veto | 322 | 196 | 557 | 430.4 | 75 | 0.8402 | 0.675 |
| **9 with our markers + veto (the product)** | **326** | **198** | **556** | **430.3** | **75** | **0.8405** | 0.682 |
| kNN share >= 0.2 (not eligible) | 326 | 196 | 553 | 429.7 | 75 | 0.8412 | 0.696 |

- **Iteration 8 fails.** The split-depth statistic separates chimeric from correct additions
  at AUC 0.55 (0.62 among all binned contigs): it removes 4% of the chimeric bp and 1.5% of the
  right bp. Its purity meets the line by 0.0000004, which is the arm of iteration 6 within
  rounding, so I count it as a fail and do not take it further.
- **Iteration 9 passes the Mac gate** (cohort 328 >= 325, held out 197 >= 195, own genus 1.00,
  Oral real 75 >= 75 at purity 0.8407 >= 0.8397). The diagnostic behind it, on Oral real's
  T-rec candidates by truth: other genomes are 21% of the added bp and the encoder's
  neighbourhood keeps 93% of the right bp and 79% of the other genomes' at the majority rule;
  no feature we have separates the chimeric additions (all AUC <= 0.59).
- **The product** (`binner.taxrecruit`, `taxonomy_recruit: true`) cannot use CheckM2's KEGG
  annotation, so its duplicate test uses our 107 markers. Without the veto that loses 5 NC
  (322 < 325); with the veto (minimap2, now in the default environment) it passes: cohort 326
  (+7), held out 198 (+7), MQ +23, Q +13.0 (+3.1%); Oral real 75 at purity 0.8405 (−0.0042).
  `prod76.py` runs the product code on the same bins and reproduces this arm exactly (same
  NC, MQ, Q and purity to every digit) in 42 s (Oral) and 110 s (cohort) on the Mac.
- The default stays unchanged: T-rec needs the taxa file, so it is a taxonomy-mode upgrade.

## The VM rule for T-rec (written 2026-12-25, before its runs)

**Runs** (`vm-e076.sh`, C3D Spot, one job): `configs/e076-taxrec-s8.yaml`
(`configs/taxonomy.yaml` + seed 8 + `taxonomy_recruit: true`; its encoder trainings are the
cached seed-8 ones of the fragment job) on the cohort (CheckM2) and Oral real (truth). The
paired arm of each is the same run's bins without T-rec's additions (`taxonomy-recruits.tsv`),
scored by `binbench eval`: these are exactly the taxonomy mode's bins, because T-rec runs last
and only adds. The cohort card now lists its taxa file (E070's Metabuli + GTDB R226 labels).

**Keep (promote: `taxonomy_recruit: true` in `configs/taxonomy.yaml`; the default unchanged)**
if, against the paired arm:
- *recovery:* cohort NC +6 or more, held out (D25, D3, D30, D7, D9) +3 or more, Q not lower,
  MQ not lower by more than 5; or
- *quality:* cohort NC not lower, held out not lower, and MQ +10 or more or Q +1% or more;
- and the purity guard (D051): Oral real purity no more than 0.01 below the paired arm's, NC
  no more than 10% below;
- and the T-rec stage at most 10% of the run's binner time.

**Drop** otherwise; **modify** if NC is not lower but no keep line is met. Also reported, not
part of the rule: the taxonomy mode against the default with the same seeds (cohort 323, Oral
70; the first measure of the taxonomy mode on the encoder). Budget: about 2.5 VM-hours if the
trainings are reused, 4.5 if not (cap 6 hours, about $1.5).

**First job failed (`20261225t041703z-e076-trec`, about $0.35).** Both runs crashed after the
T-rec stage had returned, when the run statistics summed the binned bp: the pooled pass's
length map holds only the contigs it joined, and a recruit it never touched had no length
(`KeyError`). The end-to-end test allowed zero recruits, so it never reached that line. Fixed
in `d6337eb` with a test that forces such a recruit; relaunched unchanged otherwise, Oral real
first, as job `20261225t055217z-e076-trec2`. The rule above is unchanged.

### T-rec on the VM: keep (job `20261225t055217z-e076-trec2`, 2.5 VM-hours, about $0.6)

Seed 8 throughout; the paired arm is the same run's bins without T-rec's additions, which are
exactly the taxonomy mode's bins. The default's runs are the fragment job's reference arm.

| Run | Run id | NC | Held out | MQ | Q | Purity | Assigned | Binner min |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cohort, the default | `20261224T204607Z-f07d36` | 323 | 196 | 534 | 413.57 | | 0.616 | 123.4 |
| Cohort, taxonomy mode (paired arm) | `20261225T082213Z-d7d071` | 322 | 200 | 548 | 432.06 | | 0.594 | |
| Cohort, taxonomy mode + T-rec | `20261225T062408Z-09960c` | **334** | **203** | **568** | **443.14** | | 0.621 | 60.1 * |
| Oral real, the default | `20261225T015454Z-2bf3f5` | 70 | | 111 | 90.78 | 0.8452 | 0.624 | 55.7 |
| Oral real, taxonomy mode (paired arm) | `20261225T062347Z-64f067` | 75 | | 114 | 95.26 | 0.8519 | 0.616 | |
| Oral real, taxonomy mode + T-rec | `20261225T055529Z-8767b8` | **79** | | **117** | **97.12** | 0.8475 | 0.634 | 27.5 * |

\* The encoder trainings were reused from the fragment job's cache, so these binner times
leave training out; the T-rec stage took 1.4 minutes on the cohort (30,503 contigs, 72.9 Mbp
added to 712 pieces; label 26 s, alignment 48 s) and 0.6 minutes on Oral real (10,100 contigs,
24.2 Mbp).

Cohort NC per sample (the default / taxonomy mode / + T-rec): D10 40/37/43, D20 44/45/47,
D24 43/40/41, D25 53/56/55, D3 35/36/36, D30 46/48/50, D7 26/24/25, D9 36/36/37.

**The rule, against the paired arm:**
- *Recovery line:* cohort NC +12 (needs +6), held out +3 (needs +3; D25 −1, D30 +2, D7 +1,
  D9 +1), Q +11.1 (+2.6%, not lower), MQ +20. **Met.**
- *Purity guard:* Oral real purity −0.0044 (allowed −0.01), NC +4 (79 against 75). **Met.**
- *Time:* the stage is 2.4% of the cached run's binner time and about 1% of a run that trains
  its encoder (limit 10%). **Met.**

**Verdict: keep.** `taxonomy_recruit: true` joins `configs/taxonomy.yaml` (D060); the default
does not change, because T-rec needs the Metabuli + GTDB taxa file.

**Reported, not part of the rule: the taxonomy mode on the encoder** (the first measure since
D055). The genus split alone no longer gains NC on the cohort (322 against the default's 323;
on the old default it gave +21), but it raises held out (+4), MQ (+14) and Q (+4.5%), and
Oral real gains +5 NC at higher purity. With T-rec the mode is +11 NC on the cohort (held out
+7, MQ +34, Q +7.2%) and +9 on Oral real (purity 0.8475 against 0.8452). SemiBin2 has 265 on
the cohort (E070).

**What this does not show.** One seed pair per site; the held-out gain sits exactly on its line
(+3), while the whole cohort's +12 is four times the seed spread. The VM gave more than the Mac
(+12 against +7, on different seeds and bins). Not yet run: the gold-standard suite and marine
real (the milestone runs the taxonomy mode there). The label oracle's room on the cohort was
+24 (`checkm2-counts`); T-rec takes about half by CheckM2.

**E076's cost:** about $2.7 of the $8 approved, in three C3D Spot jobs (the fragment job
$1.75, the failed T-rec job $0.35, the T-rec job about $0.6); everything else ran on the Mac.
