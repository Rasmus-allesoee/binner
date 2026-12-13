# E065 — Bins for fragmented genomes from short contigs

Status: done (2026-12-13) · Verdict: **keep** (D045)
Branch: `exp/E065-short-contig-bins`, merged into `main` · Datasets: `cami2-gastrointestinal`, `cami2-oral` (design), `cami2-marine` (holdout), `cami2-skin` (reported apart)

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
- *Real coverage of each genome copy.* A gold-standard assembly cuts a genome
  where its coverage ends, so a copy's mean contig length gives its coverage
  (Lander and Waterman: F(e^a − 1)/a for fragments of F = 270 bp at fragment
  coverage a), and 1 − e^−a is the share of the real genome that was
  sequenced at all. Marine's reference genomes check this below.
  - *Correction (2026-12-12, before any binning run).* The note's first
    version used the depth of the copy's contigs instead and counted 8 (GI)
    and 64 (Oral) genomes of the sub-500 bp class as 90% covered. That was
    wrong: near-identical strains share their reads, which inflates their
    depth. Contig lengths do not depend on mapping.
- *No genome that needs contigs under 500 bp was ever nearly complete.* Best
  copy per genome, all genomes of the class (recovered or not):

  | Class | Site | Genomes | Median coverage | Median share sequenced | ≥ 90% sequenced |
  | --- | --- | ---: | ---: | ---: | ---: |
  | Needs contigs < 500 bp | GI | 36 | 1.3x | 68% | **0** |
  | | Oral | 346 | 1.3x | 68% | **0** |
  | | Skin | 170 | 1.2x | 65% | **0** |
  | Reachable from 500 bp | GI | 16 | 3.2x | 94% | 15 |
  | | Oral | 74 | 2.9x | 93% | 73 |
  | | Skin | 21 | 2.9x | 92% | 20 |

  This is close to a mathematical identity. A genome's contigs ≥ 500 bp hold
  90% of its assembled bp from about 2.8x, where 92% of it is covered. Below
  that, the assembly misses too much of the genome for any real MAG to be
  near-complete.
- *Cross-sample bridging has little to work with on the human sites.* Most
  of these genomes are in one sample (the median is one copy). By the first,
  depth-based estimate, only 2 (GI) and 25 (Oral) have their best copy under
  3x and reach 3x when their copies are summed.

## Plan

### Step 1: diagnosis (truth, in this folder only)

1. **Real coverage**, per copy and class, on all four sites, checked on
   marine against its reference genomes' lengths and the mapping positions.
2. **The neighbour oracle.** In v0's features (10 plain and 10 EM depth
   columns, 4-mers), the share of each contig's 10 nearest neighbours in its
   sample that come from the same genome, for graph floors of 150 bp, 500 bp
   and 1 kb, by length and real coverage. Then each contig takes the
   majority *true* label of its nearest neighbours. This bounds graph
   clustering.
3. **The genome-model oracle.** Every genome copy gets a perfect model from
   its own contigs (truth labels, five folds, so no contig is scored by a
   model that saw it): mean depth per column, and composition as Markov
   chains of order 3 to 7 with back-off. Every contig goes to the sample's
   most likely model. This bounds genome models (EM, k-means, recruiters).
   - In both oracles, contigs ≥ 5 kb get their true genome, and the bins
     are scored like the harness's. The gate below uses the better oracle.
   - *Added after a first look at GI:* the neighbour oracle. The note first
     called the genome-model oracle an upper bound for any method. It is
     not: neighbours were purer (0.86) than the models' assignments (0.80)
     at 500–999 bp. Strains share reads locus by locus, so one genome's
     contigs do not share one depth profile.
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
- **A learned fragment encoder** only where an oracle works
  but raw-feature neighbours do not. If perfect models of these inputs
  fail, an encoder of the same inputs cannot help (E059).

### Decision rule (written 2026-12-12, before any binning run)

Against the default (D043): 595 NC on the suite (GI 188
`20261210T191952Z-a74ca6`, Oral 244 `20261210T211926Z-53f5b3`, marine 163
`20261211T174612Z-54f10c`), purity 0.9815, 0.9570 and 0.9767. Arms are
designed on GI and Oral. Marine is scored once, with the frozen choice.

- **Gate per length band.** Truth-free arms for a band are built only if the
  better of the two oracles from that band's floor makes at least **10** more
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

## Results

### Marine's positions: the coverage estimate, and perfect overlap linking

`diagnose_marine.py`, job `20261212t180947z-e065-link`, from CAMI's mapping
files (truth).
- *The estimate from contig lengths holds.* Over 4,894 copies of at least
  50 kb it agrees with the reference on which side of 90% a copy lies for
  99.0% of them, and it errs low (median −10 points of the covered share).
- *Real targets per class* (best copy per genome; here all genomes count):

  | Class | Genomes | Median coverage, best sample | Median share sequenced | ≥ 90% sequenced |
  | --- | ---: | ---: | ---: | ---: |
  | Reachable from 1 kb | 172 | 7.8x | 100% | 172 |
  | Reachable from 500 bp | 59 | 3.0x | 93% | 59 |
  | Needs contigs < 500 bp | 544 | 1.1x | 62% | 9 |
  | Under 200 kb (mostly plasmids) | 201 | 9.9x | 98% | 194 |

- *Perfect linking changes the class.* If the contigs of all ten samples are
  merged wherever two overlap by 31 bp or more on the same reference, 18.1 M
  contigs become 1.8 M pieces. Counting each contig with its piece's length:

  | A copy's bp counts if its ... is at least | Contig | Linked piece |
  | --- | ---: | ---: |
  | 500 bp | 231 genomes reachable | **522** |
  | 1 kb | 172 | **417** |
  | 2.5 kb | 137 | **318** |

  v0 recovers 163. So most of marine's "fragmented" genomes are not
  hopeless: each sample holds a different, random part of them, and the ten
  assemblies together hold nearly all of it.

### The oracles on GI and Oral: how much signal one sample's features hold

`separability.py`, job `20261212t180501z-e065-diag`
(`separability-<site>.json`; tables with `report.py`). Contigs ≥ 5 kb get
their true genome in both oracles.

Same-genome share of the 10 nearest neighbours in v0's features:

| Contig length | GI | Oral |
| --- | ---: | ---: |
| 150–299 bp | 0.54 | **0.17** |
| 300–499 bp | 0.79 | 0.37 |
| 500–999 bp | 0.86 | 0.54 |
| 1–2.5 kb | 0.87 | 0.69 |
| 2.5–5 kb | 0.88 | 0.80 |

The shares do not depend on the graph's floor: adding shorter contigs does
not dilute the neighbours of longer ones (Oral's 1–2.5 kb: 0.69 at every
floor).

NC genomes if every contig took the best label the true labels allow:

| Contigs from | GI, neighbour votes | Oral, neighbour votes | GI, genome models | Oral, genome models |
| --- | ---: | ---: | ---: | ---: |
| 1 kb | 208 | 302 | 202 | 268 |
| 500 bp | 216 | 314 | 205 | 275 |
| 150 bp | 226 (216 real) | 326 (319 real) | 209 (207 real) | 282 (276 real) |

- *The gate opens for 500–999 bp:* +20 NC over the two sites, all of them
  real genomes.
- *It opens for 150–499 bp only on paper:* +22 NC, of which 5 are real. Of
  Oral's 346 genomes that need such contigs, perfect labels on every
  neighbour would make 6 NC.
- *A genome's contigs do not share one depth profile.* Neighbour votes beat
  perfect genome models on both sites and at every length (Oral's
  500–999 bp: 0.61 against 0.55), because strains share reads locus by
  locus.
- *Longer k-mers do not help.* Markov chains of order 5 (6-mers) beat
  4-mers only under 500 bp (Oral's 150–299 bp: 0.24 against 0.20), and
  order 7 loses everywhere. Scimm's idea is dropped, for the recruiter too.
- *No learned encoder.* The plan asked for one only where an oracle works
  and raw neighbours do not. Under 500 bp neither works on Oral, and E059
  showed that an encoder of these inputs adds nothing new to them.

So inside one sample the fragmented class is out of reach. What is missing is
not a better use of depth and composition but another source of evidence.

### The linker

`linker/` (Rust prototype) and `src/binner/link.py` (numba, the product
form; the same pieces on simulated assemblies, checked against brute
force in `tests/test_link.py`). It finds exact overlaps of at least 31 bp
between contigs of different samples and links two contigs only where the
overlap is unambiguous: all contigs that reach beyond an end must agree, and
no two of them (nor the contig itself) may come from one sample.

| | GI | Oral |
| --- | ---: | ---: |
| Contigs → pieces | 520,419 → 305,771 | 2,964,257 → 2,365,937 |
| Links within one genome | 95.5% | 92.4% |
| bp purity of pieces of several contigs | 0.970 | 0.976 |
| Layout conflicts | 0 | 2 |
| Seconds (16 vCPUs, reading included) | 18 | 57 |

- *Wrong links are strains,* and the overlap's length says little about
  them: Oral's links are 83% right at 31–49 bp and 95% from 500 bp. The
  minimum stays 31 bp.
- *Completing existing bins through pieces does not pay.* On GI, unbinned
  contigs that share a piece with a bin's contigs of another sample join
  their own sample's counterpart bin with 61% precision, and even the right
  ones alone give +1 NC. Pieces are for new bins.

### Truth-free arms on GI and Oral

Every arm adds to or replaces the default's logged bins (GI 188, Oral 244).
Won and lost are genomes. Runs: `results/runs.jsonl`, labels `E065-*`;
breakdowns: `gains.py`.

| Arm | Label | GI | Oral | Won / lost (GI; Oral) | Purity (GI, Oral) |
| --- | --- | ---: | ---: | --- | --- |
| Default (D043) | `E063-learned` | 188 | 244 | | 0.9815, 0.9570 |
| Gap filling, every piece ≥ 1 kb in the pooled graph | `E065-pooled` | 190 | 250 | 2/0; 6/0 | 0.9808, 0.9569 |
| Gap filling, linked pieces only | `E065-multi` | 189 | 248 | 1/0; 4/0 | 0.9813, 0.9567 |
| Gap filling, single contigs from 2.5 kb | `E065-single2500` | 189 | 250 | 1/0; 6/0 | 0.9807, 0.9514 |
| Gap filling, single contigs from 5 kb | `E065-single5000` | | 248 | 4/0 | 0.9537 |
| The virtual co-assembly alone (2.5 kb) | `E065-alone2500` | 170 | 211 | Oral 11/44 | 0.9882, 0.9764 |
| **Joined by marker quality (2.5 kb)** | offline | **190** | **253** | 2/0; 9/0 | 0.9813, 0.9526 |
| Residual pass, no links, from 500 bp | `E065-residual` | 188 | not run | 0/0 | 0.9803 |
| G500: graph, pool and selection from 500 bp | `E065-g500` | 191 | 239 | 7/4; 2/7 | 0.9802, 0.9527 |

- *The links make the gain, not the second pass.* The residual pass gives
  v0 the same second chance on the contigs it left unbinned, per sample and
  from 500 bp, but without links: 0 on GI.
- *What a pooled bin looks like.* Most of Oral's 27 gap-filling bins hold one
  genome in two to five samples at 0.8–2.6x each, 90–99% complete and
  98–100% pure in every one of them (for example 0.99/1.00 in three samples
  at 1.0, 1.3 and 1.4x).
- *The virtual co-assembly alone beats SemiBin2* on both sites (170 against
  153, 211 against 156), with one graph of 129,144 nodes on Oral where the
  per-sample graphs hold 542,000 contigs. It loses Oral's strains (44
  genomes), whose links are ambiguous, and wins 11 the default misses.
- *Joining beats filling gaps.* Per sample, a pooled version of a genome is
  added where the sample's own graph found nothing. It replaces the bins it
  overlaps if its marker quality (completeness − 5 x contamination) and its
  size are at least theirs. NC copies rise from 383 to 402 (GI) and from 565
  to 650 (Oral), and no genome is lost on either site.
  - 18 settings of the rule give 250–253 on Oral. The plain one is best on
    both sites.
  - Completing a kept bin with the pooled version's unbinned contigs loses
    3 (GI) and 4 (Oral) genomes, and keeping a replaced bin's leftovers
    changes nothing. Both are left out.
- *Single contigs fill the graph.* A piece of one contig carries nothing from
  other samples. Letting them in only from 2.5 kb keeps all of Oral's gain
  with a fifth of the nodes (10 minutes instead of 57).
- *An EM over all pieces* (instead of averaging the per-assembly EM columns)
  was started and stopped: about 8 minutes per Oral sample on one thread,
  and it needs the read classes beside the depth table.
- *G500 does not hold up.* It gains 3 on GI (193 joined with the pooled pass),
  but loses 5 on Oral, so −2 over the design sites, at three to four times
  the default's graph time. Oral's result came in after the freeze below. On
  contigs ≥ 2 kb alone it gains on Oral (278 against 264), so the loss
  comes with the short contigs; why was not examined.

### The frozen choice (2026-12-12, before marine was scored)

`configs/e065.yaml` at commit `b1dd0b2`: the default with the pooled pass
(`pooled: joint`, overlaps from 31 bp, single contigs from 2.5 kb), and v0's
graph floor unchanged at 1 kb.
- *Why not G500:* its Oral run was still in its last sample after 2 h 20 min,
  where the whole default takes about 40 minutes on that VM. Marine has 4.4 M
  contigs ≥ 500 bp and would need 9–10 hours. The choice was made on that cost,
  without Oral's result. G500 stays a measured candidate.
- *Marine's pooled pass had run by then, unscored* (job
  `20261212t211047z-e065-marine`), to check that it scales: 18,057,427
  contigs linked into 6,054,276 pieces, a graph of 359,632 nodes, 343 pooled
  bins, 3.5 Gbp of unbinned contigs added, 67 minutes on 16 vCPUs.

### Marine, the holdout, scored once

Run `20261212T225012Z-6bb3a7` (label `E065-joint`), the frozen choice's
pooled pass on the default's logged bins.

| | Default (D043) | With the pooled pass | SemiBin2 (E064) |
| --- | ---: | ---: | ---: |
| NC, all contigs | 163 | **299** | 122 |
| NC, ≥ 2 kb | 199 | **254** | 139 |
| MQ | 198 | 356 | 173 |
| bp-weighted purity | 0.9767 | **0.9858** | 0.9615 |
| Assigned fraction | 0.3228 | 0.6693 | |
| NC genome copies | 683 | 2,104 | |
| NC genomes with a copy 90% sequenced in one sample | 163 | 189 | |
| NC genomes whole across their recovered copies | 163 | 289 | |

- *136 genomes won, none lost.* 110 of them need contigs under 500 bp in
  every sample, and 26 are reachable only from 500 bp.
- *Most are whole only across samples.* 26 of the 136 have a copy that is 90%
  sequenced on its own; 126 are 90% sequenced when their recovered copies
  are put together. So the pass turns E064's "not real" class into real
  genomes by pooling, which no single-sample bin could.
- *Truth-free evidence agrees.* By single-copy markers alone, 215 of the 343
  pooled bins are at least 90% complete and at most 5% contaminated, and 17
  exceed 5% contamination. Most pooled bins hold five to nine samples.

### How far this can be trusted: contigs are not perfect in real data

CAMI's gold-standard contigs have no errors, all ten marine samples hold the
same strains, and a contig exists wherever one read pair landed. That is the
best case for exact overlaps. `error_test.py` simulates one 1 Mb genome in
eight samples (no benchmark data): the piece length that half of the contigs'
bp sits in, before and after linking.

| Coverage per sample | Fragments a contig needs | Errors per kb | Contigs | Linked pieces |
| --- | ---: | ---: | ---: | ---: |
| 0.7–2x | 1 (gold standard) | 0 | 635 bp | 316 kb |
| 0.7–2x | 1 | 0.1 | 716 bp | 8.0 kb |
| 0.7–2x | 1 | 1 | 849 bp | 1.0 kb |
| 2–5x | 2 (a real assembler) | 0 | 1.3 kb | 1.0 Mb |
| 2–5x | 2 | 0.1 | 1.0 kb | 8.4 kb |
| 2–5x | 2 | 1 | 1.4 kb | 1.6 kb |

- One wrong base in 10 kb still leaves pieces long enough to bin. One in 1 kb
  (a typical distance between two samples' strains of one species, or poor
  low-coverage contigs) leaves almost nothing, because one mismatch breaks
  an exact overlap and makes an end ambiguous.
- A real assembler also makes no contigs at 1x. The genomes that can gain on
  real data sit at about 2–5x per sample.

So marine's +136 is an upper estimate of what the pass gives on real
assemblies. Error-tolerant linking, tested on real assemblies, is the next
experiment.

### End to end: the frozen config as one logged run per site

`binbench run` with `configs/e065.yaml` (digest `134eadaa230b`) from commits
`840f2a8` and, for marine, `282c85d` (the same `src/`), clean, label
`E065-joint-e2e`. The numbers above came from the
pooled pass applied to the default's logged bins; these runs start from the
contigs and the depth table.

| | GI | Oral | Marine | Skin (apart) |
| --- | ---: | ---: | ---: | ---: |
| Run | `20261212T225611Z-73ae0d` | `20261212T231000Z-b726e0` | `20261212T232303Z-f2291a` | `20261213T000508Z-547525` |
| NC, default (D043) | 188 | 244 | 163 | 217 |
| NC, offline | 190 | 253 | 299 | not run |
| **NC, end to end** | **190** | **253** | **299** | **219** |
| Won / lost | 2 / 0 | 9 / 0 | 136 / 0 | 2 / 0 |
| NC at ≥ 2 kb (default) | 196 (196) | 269 (264) | 254 (199) | 236 (234) |
| MQ (default) | 211 (207) | 307 (294) | 356 (198) | 273 (268) |
| bp-weighted purity (default) | 0.9813 (0.9815) | 0.9526 (0.9570) | 0.9858 (0.9767) | 0.9575 (0.9613) |
| Assigned fraction (default) | 0.898 (0.856) | 0.608 (0.533) | 0.669 (0.323) | 0.653 (0.616) |
| NC genome copies (default) | 402 (383) | 650 (565) | 2,104 (683) | 408 (395) |
| *Real* NC, one copy 90% sequenced (default) | 189 (188) | 249 (244) | 189 (163) | 218 (217) |
| *Real* NC, across the recovered copies | 190 | 251 | 289 | 218 |
| Minutes: per-sample part + pooled pass | 8 + 5 | 35 + 18 | 132 + 73 | 24 + 19 |

- *Every count equals its offline number:* NC, NC at ≥ 2 kb, MQ, copies, and
  genomes won and lost. Purity and the assigned fraction agree to four
  decimals on GI and Oral.
- *Marine differed in one detail, and the product is right.* Its assigned
  fraction is 0.6695 against 0.6693 offline. Candidates, selection,
  recruits and pooled bins are the same files. Only the join differs: 500
  versions replaced a sample's own bins against 395.
  - The cause was the offline tool. It read the bins' marker quality from
    `selection.tsv`, which prints two decimals, so 106 of 107 markers became
    99.07 instead of 99.0654, and a pooled bin of the same quality lost the
    tie. All 105 extra replacements are such ties.
  - The rule says "at least", so the product follows it. `pass_src.py` now
    restores the exact values.
- *The pass adds half to four fifths of the run time* (marine on
  c3d-highmem-16, the others on c2d-highmem-16, 16 threads each). GI's and Oral's marker searches came from the cache. Skin's
  pieces were new, and their search took 4.5 of its 19 minutes.

## Verdict

**Keep (D045).** `configs/default.yaml` now equals `configs/e065.yaml`.

| Rule | Needed | Measured |
| --- | --- | --- |
| Suite NC | ≥ +10 | **+147** (595 → 742) |
| Largest loss on a suite site | at most 2 | none (+2, +9, +136) |
| Purity | no site down by more than 0.01 | −0.0002, −0.0044, +0.0091 |
| *Real* NC on the suite | not lower | 627 against 595 |
| Skin, apart | at most 3 lost | +2, purity −0.0038 |

What we learned:
1. **Short contigs were the symptom.** Genomes that need contigs under 500 bp
   were never 90% sequenced in one sample (0 of 552 on the human sites, 9 of
   marine's 544). Perfect labels on every neighbour inside a sample would add
   22 NC on GI and Oral, 5 of them real. No graph, encoder or recruiter that
   works within a sample can change that.
2. **The other samples hold the missing evidence.** Coverage breaks a genome
   at different random places in each sample, so contigs of several samples
   bridge each other's gaps. Exact overlaps show it without any depth or
   composition.
3. **The gain is marine's.** 136 of the 147 come from the site with many
   shallow genomes shared by its ten samples. The human sites, where most
   such genomes are in one sample, gain 2, 9 and 2.
4. **It is a best case.** 32 of the 147 are real by the strict count (one
   copy 90% sequenced) and 135 are whole across their recovered copies, but
   CAMI's contigs have no errors and exist from 1x. One wrong base per 10 kb
   cuts linked pieces from 316 kb to 8 kb in simulation.

5. **Marine was a holdout for the settings, not for the idea.** The oracle for
   perfect linking used marine's truth before any arm was built, and it is why
   linking was tried. The settings were chosen on GI and Oral, and marine was
   scored once. E066's real assemblies are the cleaner test.

**Next: E066,** the virtual co-assembly on real assemblies. MEGAHIT contigs
from the mirrored reads, the disagreements between samples measured first,
then an error-tolerant linker, against SemiBin2 and a real co-assembly.

## Errors and costs

**Errors, none of which reached a logged result:**
- *The first coverage estimate was wrong.* It used contig depth, which
  near-identical strains inflate. Contig lengths replaced it before any
  binning run (the correction is in the text above).
- *I called the genome-model oracle an upper bound.* Neighbour votes beat it,
  so that oracle was added, and the gate uses the better one.
- *An all-against-all neighbour search overloaded the owner's Mac.* It moved
  to the VM, in blocks that fit the cache.
- *The first pooled passes failed,* because v0 was not given its marker
  folder.
- *G500 crashed* on bin members of exactly 500 bp in the learned recruiter. Fixed in `learned.py`, with a test.
- *`pass_src.py` lost exact quality ties to rounding* (above). It changed no
  genome count, only 0.02% of marine's assigned bp.
- *`gains.py` first counted a pooled bin as one genome copy.* It now splits
  pooled bins by sample, and agrees with the harness.

**Costs, Spot list prices (estimated from the jobs' run times):**

| Jobs | Machine | Hours | Cost |
| --- | --- | ---: | ---: |
| Oracles (`e065-diag`) | c3d-highmem-16 | 1.1 | $0.27 |
| Marine's positions (`e065-link`) | e2-highmem-4 | 0.1 | $0.01 |
| Pooled arms, with a failed start and the stopped EM variant (2 × `e065-pool`, `e065-multi`, `e065-single`) | c2d-highmem-16 | 2.6 | $1.24 |
| G500 and the residual pass (2 × `e065-g500`) | c3d-highmem-16 | 4.0 | $0.97 |
| Marine's pooled pass (`e065-marine`) | c2d-highmem-16 | 1.1 | $0.54 |
| Marine's score; GI, Oral and Skin end to end (`e065-final`) | c2d-highmem-16 | 2.0 | $0.95 |
| Marine end to end (`e065-marine-e2e`) | c3d-highmem-16 | 3.6 | $0.86 |
| **Total** | | | **about $5** with disks |

That is under the approved $10. Every job stopped its VM itself or was
stopped by hand once its needed step was done.
