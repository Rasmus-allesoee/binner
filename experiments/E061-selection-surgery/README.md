# E061 — Recover the genomes v0's pool already holds: selection and candidate surgery

Status: running · Verdict: —
Branch: `exp/E061-selection-surgery` · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

## Question

v0 loses genomes that its candidate pool already holds. Under D037's working
depth (580 NC), 375 reachable genomes are missed (E060's
`next_targets.py`), and 143 of them are already more than 90% together in
some candidate:
- **"in pool, not selected"** (33): an NC candidate exists, but DAS Tool's
  selection takes another;
- **"contaminated"** (110): the best candidate is mixed with a genome of
  different composition.

The baselines point the same way. SemiBin2 recovers 37 of v0's misses,
VAMB 23 and MetaBAT2 24. Almost all of these lie in the two classes above,
or are long- or mid-contig genomes. None is short-contig, and only one is a
twin.

D022 (2026-11-28) decided that "the ceiling of selection is the pool, not
the score", on E045's pools. On v0's multi-split pools, selection takes
94.6% of the genomes its pool holds as NC candidates, and the other
binners recover half of the rest.

**Question:** can truth-free selection and candidate surgery recover these
genomes, and how many NC do they add on the dev suite? This works on the
binning tool itself, as the owner asked after E060.

## Research (2026-12-09)

- **SemiBin2 2.6.1's reclustering** (read in its source,
  `SemiBin/cluster.py`, `recluster_bins`).
  - *Method:* for each bin of at least 200 kb, the median copy count of
    its single-copy marker families estimates how many genomes it holds,
    k. Bins with k > 1 are split by length-weighted k-means, seeded with
    the contigs that carry a family at that count, in its embedding plus
    the mean depth.
  - *Effect on our dev sites* (E047's logged runs before and after
    reclustering): +60 NC on GI (93 → 153), +46 on Oral (110 → 156), +80
    on Skin (62 → 142).
- **CompleteBin** (bioRxiv 2025):
  - 42 Leiden clusterings with cannot-links between contigs that share a
    marker;
  - bins over 10% contamination are re-clustered;
  - at 5–10%, short contigs with redundant markers are dropped;
  - the best clusterings are kept and dereplicated.
- **QuickBin** (Commun. Biol. 2026): *purification* removes contigs that
  no longer fit their bin (leave-one-out), *residue* recruits contigs of
  200 bp–2.5 kb, and *fusion* merges bins. It uses no markers.
- **Binette** (JOSS 2024): hybrid bins (intersections, differences and
  unions of overlapping bins), scored with CheckM2. E045 found it no better
  than DAS Tool on E032's pools (D022).
- **itBins** (bioRxiv 2026): rule-based refinement by GC, coverage and
  taxonomy; it also uses marker genes to estimate how much of a sample was
  binned.
- **Single-copy genes guide newer binners.** SCGBinner (bioRxiv 2026, long
  reads) uses them in contrastive learning, then a Leiden ensemble.
  DCVBin (Brief. Bioinform. 2026) sets k-means' k from them.
- **Benchmarks.**
  - MAG-E (bioRxiv 2026): merging several binners' bins lowered
    performance in its gut simulation, and CheckM2 overestimates
    completeness and underestimates contamination.
  - A Nature Communications benchmark (2026): integrating the top three
    binners recovered over 30% more HQ genomes, and CAMI is less complex
    than real gut data.
- **Selection is greedy everywhere.** DAS Tool, metaWRAP, Binette and
  MAGScoT all choose bins greedily. No binner we found solves selection as
  a global optimisation. E051's `ceilings` already solves the
  truth-assisted version as an integer program (HiGHS through scipy) in
  seconds.

## Plan

**Baseline:** the working depth's logged runs on the three dev sites when
step 1 starts. These are E060's `sam` runs if Skin holds in E060's job 4
(D039), and D037's runs otherwise. All work is offline, on the Mac, on the
logged pools. Replaying selection on a run's pool reproduces its bins
(E050); this is checked again first.

**Step 1: diagnosis** (truth only in this folder).
- *Selection ceiling:* E051's `ceilings` (the most distinct genomes from
  disjoint, whole NC candidates) against DAS Tool's replay.
- *Each "in pool, not selected" genome:*
  - which selected bin took its NC candidate's contigs;
  - both candidates' marker quality (completeness, contamination, DAS Tool
    score) and their truth quality;
  - the reason: a contaminated superset scored higher, another genome's
    bin took part of it, it fell below the threshold, or another reason.
- *Each "contaminated" genome:*
  - the best candidate's partner: its bp share, its contigs' lengths, and
    the marker families it duplicates;
  - the candidate's marker contamination;
  - oracle splits: does a two-way split seeded by markers, in v0's
    features, in TNF only or in depth only, leave an NC part?
- *Surgery ceiling:* add every candidate's truth-cleaned version (its
  majority genome's contigs) to the pool, then run DAS Tool.

**Step 2: truth-free variants.** Each is measured offline on all three
sites: NC on all contigs, NC at ≥ 2 kb, pairs, MQ, purity, and genomes
gained and lost by class.
- *Selection.*
  - S1, NC first: DAS Tool, but candidates whose marker estimates meet the
    NC thresholds (completeness ≥ 90%, contamination ≤ 5%) rank before all
    others.
  - S2, global: per sample, an integer program picks the disjoint set of
    marker-estimated NC candidates with the most members, with ties broken
    by DAS Tool score. DAS Tool then fills in from the trimmed rest.
  - S3, NC first by size (*added 2026-12-09 after step 1's Gastrointestinal
    diagnosis, before any variant was measured*): as S1, but the
    marker-estimated NC candidates rank by size (bp), larger first, then by
    DAS Tool score. The diagnosis showed why. All 28 of GI's "in pool,
    not selected" copies lost to another version of the same copy. In
    about 20 of them, a smaller version won by about 0.01 of score: for
    example, a genome's longest contig against the contig plus a second
    long contig, which adds one duplicated family. Four lost the other
    way: a larger version won an exact tie by size (E050's tie-break) and
    carried another genome's marker-free contigs. S3 bets that the first
    case is more common, and the purity condition of the rule guards the
    second.
- *Surgery,* added as extra candidates beside the pool:
  - C1, SemiBin2's rule: k from the median family count, then
    length-weighted k-means seeded by that family's contigs, in three
    spaces: v0's features, TNF only and depth only (three candidate sets);
  - C2, marker-driven recursive Leiden: for each candidate with duplicated
    families, Leiden on its induced kNN subgraph at rising resolution,
    until no part duplicates more than E053's tolerance of 4 families; the
    parts are added;
  - C3, purification:
    - first, drop the contigs carrying duplicated markers that lie
      farthest from the candidate's bp-weighted centre, until marker
      contamination is ≤ 5%;
    - then drop marker-free contigs beyond the candidate's own
      99th-percentile distance (QuickBin's leave-one-out idea);
    - *made precise before measuring (2026-12-09):* distances are in v0's
      features, to the bp-weighted centre of the contigs that remain. The
      99th percentile is taken over the remaining contigs that carry a
      family present once, the candidate's trusted core. Each step yields
      a candidate added beside the original;
  - C4, CompleteBin's rule: in candidates with 5–10% contamination, drop
    contigs under 2.5 kb that carry a duplicated family.
- *Combinations* of the winners (selection × surgery).
- *CheckM2* (as Binette uses it) needs its database, a download. It is put
  to the owner only if step 1 shows that marker estimates misrank the lost
  candidates.

**Decision rule** (offline, then end to end):
- *Keep:* the best variant meets all four conditions:
  - it gains at least 2% of the baseline's three-site NC (+12 for 580,
    rounded to the nearest NC);
  - it loses no more than 3 NC on any site;
  - it gains on at least two sites;
  - it lowers no site's bp-weighted purity by more than 0.005.

  Then it goes into `src/binner` behind a config key whose default keeps
  the old behaviour. Logged end-to-end runs on the three sites must
  reproduce the offline NC within 3 per site, and the config is promoted
  by AGENTS.md's rule.
- *Change:* +1 to +11, or a gain with a loss of 4 or more NC on one site.
- *Drop:* 0 or less.
- The variants' thresholds (90 and 5, the tolerance, the k rule) are fixed
  here and not tuned on the dev results. Every variant measured is
  reported.

**Cost.** The offline work runs on the Mac, at no cloud cost. End to end:
Gastrointestinal on the Mac; Oral and Skin in one Spot job of about 1.5
hours, about $1.40, capped at 3 hours.

## Results

## Verdict and next

## Errors and costs
