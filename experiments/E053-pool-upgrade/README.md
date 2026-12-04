# E053 — v0's pool upgrade: tolerant marker cannot-links and cluster-and-split candidates

Status: done (2026-12-04) · Verdict: keep tolerant cannot-links (t4 added beside the strict groups, now the default); drop cluster-and-split
Branch: exp/E053-pool-upgrade (if code moves to `src/`) · Datasets: `cami2-oral`, `cami2-gastrointestinal`, `cami2-skin` (multi-split), the three MAM targets

## Question

M3 opens with E051's two pool targets (plan.md, D031). Both are about
grouping, which E052 showed is where v0 is only level with SemiBin2 on
unseen sites.

1. **Do marker cannot-links that tolerate a few duplicated families
   recover the long-contig genomes E050's strict groups refuse?** On the
   multi-split dev sites, 70 of the 100 lost long-contig genome–sample pairs
   have long contigs that share a marker family. Real genomes carry a few
   duplicated "single-copy" markers, so the strict rule (no shared family
   between two groups) blocks them.
2. **Are cluster-and-split (CS) candidates worth their runtime?** DAS Tool
   on the union of E051's SC and CS pools gains 14 genomes offline (557
   against 543). But CS costs far more than SC on the largest site: on
   Oral, SC took 30 minutes on n2-standard-32, while CS's graph over all
   ten samples took 15.5 minutes to build and its Leiden grid 87 (9
   workers, limited by memory). The owner asked whether the gain justifies
   that time; this note decides it with a rule written before measuring.

## Plan

Written before any measurement (2026-12-04).

**A. Tolerant long-contig groups.** E050's groups join long contigs
(≥ 100 kb) by single linkage along same-sample kNN edges, in order of
increasing distance, and refuse a join when the two groups share any
marker family. The tolerant rule allows a join if the merged group has
at most `t` marker families present on two or more of its contigs,
counted over the whole group, so tolerance cannot pile up join after
join. Variants, fixed now:
- `t` = 1, 2 and 4 (absolute; NC allows contamination below 5%, about 5
  of 107 families);
- relative: at most 5% of the merged group's families, and at least 1.

Each variant is tried two ways: its groups *replace* the strict groups,
or they are *added* to the pool beside them, so that selection chooses.
A wrong tolerant join changes every later union of that group, but
adding keeps the strict groups' cleaner versions in the pool.

**B. CS candidates under a runtime budget.** The CS pool of E051's runs
joins the SC pool, either whole or as one of two sub-grids fixed now,
which cut CS's Leiden time:
- all 96 runs;
- the 32 runs at the 100th edge percentile;
- 8 runs: 100th percentile, bandwidth 1.0, every resolution.

CS's graph (15.5 minutes on Oral) is needed by every version.

**How it is measured** (`offline.py`, truth only here, on dev data only).
- For each multi-split dev site, from E051's logged SC and CS runs: the
  features are rebuilt as the pipeline builds them, then each sample's
  kNN graph and the long-contig groups.
  - *Reproduction check:* the strict rule must give exactly the run's
    `G.*` candidates.
  - *Selection check:* offline DAS Tool on the run's own pool must give
    exactly the run's bins (E051's check).
- Then DAS Tool per sample on each variant's pool, scored by the harness's
  evaluator: distinct NC on all contigs, at ≥ 2 kb, fragment-required,
  genome–sample pairs.
- Diagnostics: how many of the lost long-contig pairs a variant brings
  into the pool, and how many it gets selected.

**Decision rule** (written before measuring).
- *A, tolerant groups:* keep the variant with the most summed NC on all
  contigs over the three sites, if it gains at least 5 genomes over the
  strict groups (about 1%). It must also lose no more than 2 on any site,
  not lower fragment-required NC, and not lower NC at ≥ 2 kb by more than
  1%. Ties go to *added* and to the smaller tolerance.
- *B, CS candidates:* adopt a CS pool, on top of the chosen A, only if
  both hold:
  1. it gains at least 1% NC (6 genomes) summed over the three sites,
     losing no more than 2 on any site;
  2. it adds at most 50% to v0's runtime on Oral, the largest dev site:
     at most 15 minutes on n2-standard-32. The cost is estimated from
     E051's logged stage times: CS graph plus CS Leiden for the runs kept,
     with the workers CS's memory allows.
  
  If no CS version passes both, cluster-and-split is deleted from
  `src/binner` (E051's verdict: kept only for a combined pool).
- *Then:* the chosen change goes into `src/binner` behind a config key
  whose default keeps D030's behaviour.
  - On the Mac, the MAM targets must lose no genome.
  - One Spot VM job on the three multi-split dev sites confirms the
    offline NC end to end and measures the runtime.
  - It becomes the default by AGENTS.md's rule: it wins NC on the dev
    suite overall and loses no large amount anywhere.

**Cost.** The offline work runs on the Mac. Oral's and Gastrointestinal's
depth tables (350 MB) come from the bucket, for a few cents. The VM job
runs SC only: about 1.3 VM-hours with setup (E051: Oral 30, Skin 21,
Gastrointestinal 10 minutes, plus scoring), about $1.5.

## Results

**Reproduction.** On all three sites the rebuilt strict groups are exactly
the runs' `G.*` candidates, and offline DAS Tool on each run's pool gives
exactly its bins (E051's SC runs: Oral `20261203T161907Z-62548f`,
Gastrointestinal `20261203T144742Z-d165f6`, Skin `20261203T151254Z-9bbd47`).

**A. Tolerant groups** (`offline.py`, `offline-<site>.json`). Distinct NC
genomes on all contigs, with sums over the three sites:

| Pool | GI | Skin | Oral | Sum | ≥ 2 kb | Fragment-required | Pairs | MQ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| strict (E051's runs) | 161 | 186 | 196 | 543 | 611 | 367 | 1,079 | 712 |
| t1, replace | 163 | 192 | 202 | 557 | 625 | 385 | 1,108 | 719 |
| t1, added | 164 | 192 | 202 | 558 | 626 | 386 | 1,110 | 719 |
| t2, replace | 162 | 195 | 202 | 559 | 627 | 388 | 1,118 | 720 |
| t2, added | 163 | 194 | 202 | 559 | 627 | 388 | 1,120 | 719 |
| t4, replace | 166 | 195 | 202 | 563 | 630 | 393 | 1,127 | 720 |
| **t4, added** | **168** | **194** | **202** | **564** | **631** | **393** | **1,131** | **720** |
| 5%, replace | 166 | 193 | 202 | 561 | 628 | 389 | 1,125 | 722 |
| 5%, added | 168 | 193 | 202 | 563 | 630 | 392 | 1,130 | 721 |

- Every variant gains on every site, and the gain grows with the
  tolerance: t4 brings 65 new NC genome–sample pairs into the pool (t1 38,
  t2 51), and selection takes 53 of them.
- *Added* beats *replace* by keeping what the strict groups had: t4-added
  loses 1 of the strict pool's selected pairs, t4-replace 6.
- Oral gains 6 genomes with every tolerance; the differences between
  tolerances are on Gastrointestinal (GI), where E051 found most blocked
  pairs (43 of 70).
- Cost: t4 makes 1,176, 830 and 618 groups beside the strict 1,096, 795
  and 592 (GI, Skin, Oral): about 2,600 more candidates over three sites,
  each a few hundred kb of long contigs. The groups take seconds to build;
  selection on the larger pool is timed in the VM job.

By the rule, **t4-added is chosen**: +21 NC (564 against 543, +3.9%), no
site loses, fragment-required +26 (393 against 367), +20 at ≥ 2 kb.

**E051's lost long-contig pairs** (`lostpairs.py`, `lostpairs-<site>.json`).
The script reproduces E051's count of genome–sample pairs whose long contigs
no candidate gathers (21, 51 and 28 on Oral, GI and Skin), and of those whose
long contigs share a marker family (13, 43, 14). With t4's groups:

| | Oral | GI | Skin | Sum |
| --- | ---: | ---: | ---: | ---: |
| lost long-contig pairs (E051) | 21 | 51 | 28 | 100 |
| of which long contigs share a family | 13 | 43 | 14 | 70 |
| NC in some t4 group | 10 | 34 | 14 | 58 |
| … of the 70 that shared a family | 10 | 33 | 13 | 56 |
| selected (t4-added) | 9 | 27 | 13 | 49 |
| still lost: long contigs not kNN neighbours | 6 | 5 | 9 | 20 |
| still lost: neighbours and within the tolerance, but joined to another genome first | 5 | 12 | 4 | 21 |
| still lost: more than 4 duplicated families | 0 | 0 | 1 | 1 |

So the tolerance does what it was meant to do: 56 of the 70 blocked pairs
come back, and only one copy has more than 4 duplicated families. The 42
pairs still lost split evenly between a representation limit (the copy's
long contigs are not kNN neighbours) and single linkage's greed (a contig
joins another genome's group first, which then refuses the rest).

**B. CS candidates on top of t4-added** (`offline.py SITE --groups
t4-added`; CS pools from E051's CS runs: Oral `20261203T171304Z-8af6c6`,
GI `20261203T150413Z-638eea`, Skin `20261203T155032Z-3515f7`):

| Pool | GI | Skin | Oral | Sum | ≥ 2 kb | Fragment-required | Pairs | MQ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| t4-added | 168 | 194 | 202 | 564 | 631 | 393 | 1,131 | 720 |
| + CS, all 96 runs | 167 | 197 | 203 | 567 | 634 | 400 | 1,145 | 727 |
| + CS, 32 runs (100th percentile) | 167 | 198 | 203 | 568 | 634 | 401 | 1,145 | 724 |
| + CS, 8 runs (100th, bandwidth 1) | 169 | 196 | 203 | 568 | 631 | 400 | 1,144 | 722 |

On the strict pool, CS added 14 (E051: 557 against 543). On top of the
tolerant groups it adds 3–4: the tolerant groups recover much of what CS
recovered.

CS's cost, from E051's logged stage times on n2-standard-32 (minutes; CS
reuses SC's marker cache and features, so its own cost is its graph and
Leiden grid):

| Site | SC run, total | CS graph | CS Leiden, 96 runs (workers) | CS added to SC |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal | 10.5 | 1.5 | 4.5 (29) | +6 (+57%) |
| Skin | 20.9 | 5.2 | 19.5 (15) | +25 (+118%) |
| Oral | 29.8 | 15.5 | 86.7 (9) | +102 (+343%) |

On Oral, memory allows 9 Leiden workers on CS's graph of 46 million edges
(32 on SC's per-sample graphs). The 8-run sub-grid needs one round of
workers, about 11–15 minutes, and the 32-run grid four rounds; with the
graph that is +27 to +31 and about +57 minutes. CS's graph alone (15.5
minutes) is over the 15-minute budget.

**MAM targets on the Mac** (`configs/e053.yaml`, commit `57f3e35`, label
`E053-mam`; against E051's `E051-mam-check` runs of the default):

| Target | Default (E051) | E053 | Run id |
| --- | ---: | ---: | --- |
| Oral s6 | 57 / 58 | 57 / 58 | `20261204T130213Z-4ba9f1` |
| Gastrointestinal s0 | 28 / 37 | 29 / 38 | `20261204T130303Z-3fe28e` |
| Skin s1 | 28 / 36 | 28 / 36 | `20261204T130830Z-a975c0` |
| Sum | 113 / 131 | 114 / 132 | |

NC on all contigs / at ≥ 2 kb. No target loses a genome; fragment-required
NC is 66 against 65 (GI 15 against 14), purity unchanged. The GI and Skin runs are marked dirty: I
was editing `docs/lessons.md` and `docs/plan.md` while they ran; no code
differed from the commit.

**The VM job** `20261204t130040z-e053` (commit `57f3e35`, Spot
n2-standard-32, `configs/e053.yaml`, label `E053`) ran from 13:02 to 13:45
UTC, 43 minutes, with no preemption. All three runs exited 0; the VM
stopped itself and the job disk was deleted. Against E051's runs of the
default (same protocol; NC on all contigs / at ≥ 2 kb):

| Site | Default (E051) | E053 | Fragment-required | Pairs | MQ | Purity | Assigned | Run id |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Gastrointestinal | 161 / 171 | 168 / 177 | 114 (105) | 324 (296) | 201 (196) | 98.3% (98.2%) | 81.3% (78.6%) | `20261204T130250Z-6a80b3` |
| Skin | 186 / 212 | 194 / 220 | 129 (119) | 350 (337) | 258 (255) | 95.8% (95.7%) | 57.9% (57.2%) | `20261204T130828Z-765515` |
| Oral | 196 / 228 | 202 / 234 | 150 (143) | 457 (446) | 261 (261) | 96.1% (96.1%) | 46.5% (46.2%) | `20261204T132329Z-b9b5db` |
| Sum | 543 / 611 | **564 / 631** | 393 (367) | 1,131 (1,079) | 720 (712) | | | |

Default values in brackets.
- **The VM runs give exactly the offline numbers** on every site and
  metric: the offline evaluation was faithful.
- *Runtime:* without the marker search (E051's tables were reused, as the
  plan said), the runs took 5.2, 14.3 and 20.9 minutes against the
  default's 5.4, 15.4 and 22.8; selection 2.5 minutes against 2.7 in all.
  The extra groups cost nothing measurable; the stage differences are
  machine noise. The main process's peak memory stayed below the
  default runs' (which also ran the marker search).
- The pools hold 1,176, 830 and 618 more candidates (2,272, 1,625 and
  1,210 groups in all), against 270,000–790,000 per site.

## Verdict and next

**Keep tolerant groups; drop cluster-and-split.** `configs/e053.yaml`
(long-contig groups at tolerances 0 and 4) becomes `configs/default.yaml`
(D032).
- *Rule A:* t4-added gains 21 NC (564 against 543, +3.9%), loses on no site,
  raises fragment-required NC (393 against 367) and NC at ≥ 2 kb (631
  against 611). The VM job confirms it end to end at no runtime cost.
- *Rule B:* fails on both counts. On top of the tolerant groups CS adds 3–4
  NC (the rule asks for 6), and on Oral even its 8-run sub-grid adds about
  27–31 minutes against a 15-minute budget (all 96 runs: +102 against
  SC's 30). Cluster-and-split is deleted from `src/binner` (commit
  `57f3e35`); `offline.py`'s CS step needs the commit before it,
  `279525a`.
- *Promotion (AGENTS.md):* wins NC on the dev suite overall (multi-split
  564 against 543, MAM targets 114 against 113) and loses on no dev
  dataset.

**For the owner's question** (does CS's gain justify its runtime): no. With
the tolerant groups in the pool, CS would buy 3–4 genomes (under 1%) for
3.4× v0's runtime on the largest site.

**What remains of the long-contig losses:** 42 pairs; 20 whose long
contigs are not kNN neighbours, and 21 that single linkage joins into
another genome's group first. An order-free grouping (for example
marker-constrained agglomeration that compares whole groups, or a matching
over candidate unions) could reach the second half; the first half needs a
better representation, the same target as composition twins.

**Next:** M3's targets 3–4 (plan.md): the taxonomy headroom diagnostic,
or twins and short contigs. The headroom diagnostic is cheap, dev-only and
decides whether a reference database is worth its cost, so it goes first.

**Cost.** Offline work on the Mac (about 2 hours of runs). The VM job: 43
minutes on Spot n2-standard-32 with a 50 GB pd-balanced disk, about $0.8
with the VM's start and stop.
