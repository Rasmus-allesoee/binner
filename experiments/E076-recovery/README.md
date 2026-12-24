# E076 — The next recovery upgrade, chosen by its evidence-limited ceiling

Status: running (2026-12-24) · Branch: `exp/E076-recovery`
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

## Results

(running)
