# E065 — Bins for fragmented genomes from short contigs

Status: running (2026-12-12) · Verdict: —
Branch: `exp/E065-short-contig-bins` if a winner touches `src/` · Datasets: `cami2-gastrointestinal`, `cami2-oral` (design), `cami2-marine` (holdout), `cami2-skin` (reported apart)

## Question

E064 put fragmented genomes first among v0's losses. On the four dev sites
1,096 missed genomes need contigs under 500 bp to reach 90% completeness
(GI 36, Oral 346, Skin 170, marine 544), and 148 more are reachable only
from 500 bp (15, 66, 20, 47). Most have no bin, so recruitment cannot reach
them. E065 asks:

1. **Is there a signal?** Do depth and composition separate genomes in
   contigs of 150–499 bp, 500–999 bp and 1–2.5 kb, and could a perfect use
   of that signal make these genomes NC?
2. **Are these genomes real targets?** A gold-standard assembly keeps every
   read-covered fragment, and the harness sizes a genome by its *assembled*
   bp in the sample (AMBER's rule). A genome at 1x coverage is then a full
   target, though a third of it was never sequenced.
3. **If there is a signal, which truth-free mechanism turns it into bins?**

## Research (2026-12-12, before the rule)

- **CompleteBin** (v4 preprint of 2026-10-21, and the code at v1.2.3.6,
  read again for short contigs):
  - *Its evidence is against a 2.5 kb floor, not a 1 kb one.* "Bin-short"
    (≥ 850 bp) recovers 170 marine genomes at MQ or better that
    "bin-long" (> 2,500 bp) does not. v0 already bins from 1 kb and
    recruits from 500 bp.
  - *It never bins below 768 bp.* The CLI refuses it: its views are
    sub-sequences of at least 768 bp. `auto_min_contig_length` raises the
    floor to 1 kb when contigs are long. Nothing in it addresses the
    sub-500 bp class.
  - *Its completeness ceiling resembles ours.* It reports 89% of the NC
    upper bound on marine's gold-standard assemblies with multi-sample
    depth. v0 recovers 89% of marine's genomes reachable from 1 kb. The
    protocols differ (it sums per-sample counts), so this is only a rough
    comparison.
  - *Graph details worth knowing:* it keeps one-sided kNN edges at a
    discount (alpha 0.1, 0.5, 1.0), always keeps each contig's nearest
    edge (minimum degree 1), and varies k (10, 50, 100).
- **QuickBin** is the only binner that touches contigs under 500 bp, and
  only to add them to finished bins, with cutoffs that tighten as contigs
  shorten.
- **Scimm and Phymm** (Kelley and Salzberg 2010; Brady and Salzberg 2009)
  classified and clustered 400–1,000 bp *reads* with interpolated Markov
  models of 8-mers and longer. Binners dropped them for tetranucleotide
  vectors, because a pairwise distance cannot use sparse long k-mers. A
  genome *model* can: a bin of 1 Mb estimates thousands of parameters well.
  v0's recruiter compares contigs with genome models, so it could use them.
- **Overlaps between per-sample assemblies.** A low-coverage genome breaks
  at different random places in each sample, so another sample's contig can
  bridge a gap by exact overlap. MAGmax (2025) uses this at bin level, by
  reassembling merged bins; COCACOLA co-aligns contigs to references. No
  binner I found links contigs across per-sample assemblies before
  clustering.

## What existing files already show (truth; before the rule)

Read from the truth and `sam` depth tables before writing the rule, so the
rule is written with this knowledge. No binning run was made.
- *Real coverage of each genome copy:* with mean depth d over a copy's
  contigs in its own sample (the per-assembly EM column), Lander and
  Waterman give the true coverage c from d = c / (1 − e^−c), and the
  covered share of the real genome 1 − e^−c. This is an estimate; marine's
  reference genomes check it below.
- *The sub-500 bp class is mostly not real.* Best copy per genome:

  | Class | Site | Genomes | Median coverage | ≥ 90% of the genome assembled |
  | --- | --- | ---: | ---: | ---: |
  | Needs contigs < 500 bp | GI | 36 | 1.5x | 8 |
  | Needs contigs < 500 bp | Oral | 346 | 1.3x | 64 |
  | Reachable from 500 bp | GI | 16 | 3.5x | 12 |
  | Reachable from 500 bp | Oral | 74 | 3.1x | 60 |

  (Counts here are over all genomes, before asking what v0 recovers.)
- *Cross-sample bridging has little to work with on the human sites.* Most
  of these genomes are in one sample. Only 2 (GI) and 25 (Oral) have their
  best copy under 3x and reach 3x when their copies are summed.

## Plan

### Step 1: diagnosis (truth, in this folder only)

1. **Real coverage**, per copy and class, on all four sites, checked on
   marine against its reference genomes' lengths and the mapping positions.
2. **kNN same-genome share** in v0's features (10 plain and 10 EM depth
   columns, 4-mers), per sample, for contigs of 150–499 bp, 500–999 bp,
   1–2.5 kb and longer, when the graph's floor is 150 bp, 500 bp or 1 kb,
   by coverage band.
3. **The genome-model oracle.** Every genome copy gets a perfect model from
   its own contigs (truth labels, five folds, so no contig is scored by a
   model that saw it): mean depth per column, and composition as Markov
   chains of order 3 to 7 with back-off. Every contig goes to the sample's
   most likely model. Its NC, scored by the harness, bounds what *any*
   method can do with these features, because no truth-free method has
   better models than these.
4. **Perfect overlap linking** (marine, positions): how much longer would
   the pieces be if contigs of all ten samples were merged where they
   overlap?

### Step 2: truth-free arms, only where step 1 shows a signal

- **G500.** v0's graph, pool and selection from 500 bp instead of 1 kb.
- **Residual pass.** A second graph and Leiden grid over the contigs that
  no bin explains, whose clusters join the pool before selection.
- **Longer k-mers in the genome models** of the recruiter (Scimm's idea).
- **Recruitment below 500 bp.**
- **Overlap linking**, only if marine's ceiling shows it matters.
- **A learned fragment encoder** only where the genome-model oracle works
  but raw-feature neighbours do not. If perfect models of these inputs
  fail, an encoder of the same inputs cannot help (E059).

### Decision rule (written 2026-12-12, before any binning run)

Against the default (D043): 595 NC on the suite (GI 188
`20261210T191952Z-a74ca6`, Oral 244 `20261210T211926Z-53f5b3`, marine 163
`20261211T174612Z-54f10c`), purity 0.9815, 0.9570 and 0.9767. Arms are
designed on GI and Oral. Marine is scored once, with the frozen choice.

- **Gate per length band.** Truth-free arms for a band are built only if the
  genome-model oracle from that band's floor makes at least **10** more
  genomes NC on GI and Oral together than from the next floor up.
- **Keep:** the frozen choice gains **≥ 10 NC** on the suite, loses at most 2
  on any suite site, lowers no site's bp-weighted purity by more than 0.01,
  and does not lower the count of *real* NC genomes (below). Skin, reported
  apart, must not lose more than 3.
- **Change:** +3 to +9, or ≥ 10 that fails another condition.
- **Drop:** +2 or less.
- **Real NC genomes** is a second count beside the headline: NC genomes
  whose recovered copy holds at least 90% of the whole genome, by the
  estimate above. Every gain is reported with it. A keep that came only from
  genomes that were never fully sequenced would be a benchmark gain, and the
  verdict would say so.

### Cost

At most $10 of Spot time (approved): diagnosis on the C3D VM about $1, arms
on Oral about $2, and end-to-end runs on the suite and Skin about $4. GI-sized
steps run on the Mac.
