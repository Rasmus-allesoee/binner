# E061 — Recover the genomes v0's pool already holds: selection and candidate surgery

Status: done · Verdict: change (best: C1 in TNF + S4, +7 NC over three sites; nothing enters `src`)
Branch: `exp/E061-selection-surgery`, merged (experiment files only; nothing in `src`) · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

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
  - *Added 2026-12-09, after GI's and Oral's S1–S3 and C1–C4 results and
    `compare.py` on GI's S2, before any of them was measured:*
    - **The finding behind them.** S2 changed 14 GI genomes against DAS
      Tool, and in every one the two versions had identical marker counts:
      an exact score tie, which only marker-free contigs decide. DAS Tool's
      size rule (E050) chose right in 10, where the extra contigs were the
      genome's own. It chose wrong in 4, where they were another genome's.
      S2 chose among such ties arbitrarily. Its score tie-break (1e-3 ×
      score in the objective) was smaller than HiGHS's default relative
      gap of 1e-4, so it was never enforced.
    - **S2b, S2 as registered:** an exact three-stage solve: the most
      estimated-NC candidates, then the largest total DAS Tool score, then
      DAS Tool's own tie-break (the largest total size). S2's first run is
      kept and reported as it ran.
    - **Misfit,** a truth-free measure of how well a candidate's boundary
      fits v0's kNN graph. The graph is the pipeline's (k = 100, every
      edge, weight exp(−d / the sample's median d), the Leiden grid's
      bandwidth 1).
      - A member misfits when less than half of its edge weight stays in
        the candidate.
      - An outsider misfits when more than half of its edge weight goes into
        the candidate.
      - Misfit is the bp of both, over the candidate's bp.

      A version that misses its genome's own contigs has misfit outsiders. A
      version that carries another genome's contigs has misfit members.
    - **S4:** DAS Tool, but exact score ties go to the lower misfit, then
      to the larger size, then to N50.
    - **S5:** S2b with the lowest total misfit as its third stage.
    - **Fixed in advance:** the half-weight rule and the graph. They are
      not tuned. Skin was not looked at when designing them, so it serves
      as a holdout.
    - **S2 as first run does not count toward keep.** *Added 2026-12-09,
      after S2b, S4 and S5 on GI and S2b on Oral, before any Skin
      variant.* S2's first run picks among exact ties by whatever HiGHS
      returns, so its choices are an accident of the solver, not a rule.
      S2b is the registered design. S2's numbers stay reported as they ran.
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
- *Skin skips C2 and C3* (added 2026-12-09, before any Skin variant). C2
  added nothing on GI and Oral with any selector, and it takes half an
  hour per site. C3 failed the purity condition on both sites, by 0.04
  and 0.17. S2b, S4 and S5 run on the pool, C1 (three spaces) and C4.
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

All numbers are offline replays on the logged pools of E060's `sam` runs,
the working depth since Skin held (D039): GI `20261208T160347Z-6e755e`,
Oral `20261208T220303Z-915f6f`, Skin `20261209T031447Z-1bf778`. Each
replay of DAS Tool reproduces its run's bins exactly. Scoring uses the
harness's evaluator (`diagnose-sam-<site>.json`,
`variants-sam-<site>.json`).

### Step 1: diagnosis

| | GI | Oral | Skin |
| --- | ---: | ---: | ---: |
| baseline NC (`sam`) | 175 | 225 | 203 |
| selection ceiling (disjoint whole NC candidates) | 185 | 237 | 210 |
| DAS Tool with every candidate also cleaned by truth | 186 | 264 | 244 |
| selection ceiling of that cleaned pool | 193 | 271 | 257 |
| "in pool, not selected" pairs (genomes NC in no sample) | 28 (10) | 19 (13) | 15 (11) |
| … the winner is the same copy, incomplete / contaminated | 22 / 6 | 8 / 11 | 7 / 8 |
| "contaminated" pairs (genomes NC in no sample) | 9 (9) | 30 (24) | 64 (64) |
| … partner of the same species | 0 | 10 | 1 |
| … C1 leaves an NC part (v0 / TNF / depth) | 1 / 1 / 0 | 2 / 2 / 0 | 2 / 2 / 0 |

(Skin's column was added after its run; `diagnose-sam-cami2-skin.json`.)

- **Selection loses versions of the same copy, never other genomes.**
  Every "in pool, not selected" copy lost to another version of itself.
  On GI the usual winner is a smaller version with a slightly better
  marker score: a genome's longest contig beats the contig plus a second
  long contig that brings one duplicated family. On Oral the winner is
  more often a larger version carrying another genome's marker-free
  contigs.
- **Contaminated candidates are large mixtures, and markers see them.**
  The partner holds a median 39% (GI) or 21% (Oral) of the best candidate:
  hundreds of contigs, several kb long. Markers put every one of them
  above 5% contamination. SemiBin2's split rarely separates them.
- **Cleaning is the large headroom on Oral and Skin.** Perfectly cleaned
  candidates would give +39 (Oral) and +41 (Skin) NC with DAS Tool as it
  is, against +11 on GI. Perfect selection of the current pool would give
  +10, +12 and +7.
- **Skin's contaminated candidates mix species, not strains** (1 of 64
  partners is the same species). Most are blobs in sample S19, the richest
  (241 genomes): 36–51 Mb, 7,000–17,600 contigs, 10–20 genomes. The
  finest Leiden resolutions keep them together.

### Step 2: variants on Gastrointestinal

| Pool | Selector | NC | NC pairs | MQ | purity | gained / lost |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| pool | DAS Tool (baseline) | 175 | 342 | 206 | 0.9825 | |
| pool | S1 | 175 | 341 | 206 | 0.9825 | 0 / 0 |
| pool | S2 | 175 | 336 | 206 | 0.9835 | 3 / 3 |
| pool | S3 | 177 | 355 | 205 | 0.9810 | 4 / 2 |
| C1 v0 | S3 | 178 | 356 | 206 | 0.9823 | 5 / 2 |
| C1 TNF | S3 | 177 | 355 | 206 | 0.9818 | 5 / 3 |
| C1 depth | S3 | 177 | 355 | 205 | 0.9818 | 4 / 2 |
| C1 v0 | DAS Tool | 174 | 341 | 206 | 0.9829 | 1 / 2 |
| C3 | DAS Tool | 169 | 335 | 197 | **0.9430** | 1 / 7 |
| C3 | S3 | 164 | 342 | 191 | **0.9370** | 5 / 16 |
| C4 | S3 | 176 | 354 | 205 | 0.9795 | 4 / 3 |

(Every pool × selector is in the JSON.)
- **S3 is the only selector that gains** (+2 NC, +13 pairs, purity
  −0.0015). S1 changes nothing, and S2 trades 3 genomes for 3.
- **C3 fails, and it shows the blind spot.** Its first step strips a
  mixture's duplicated-marker contigs until the markers look clean, but
  the second genome's marker-free contigs stay. Selection takes these
  clean-looking mixtures, and purity falls by 4 points.
- **C1 and C4 add at most one genome beyond S3.**
- **C2 adds nothing** (175 with DAS Tool, the same as the pool with every
  selector). The parts of Leiden on a candidate's subgraph are already in
  the pool, because the global grid has run the same resolutions on the
  same graph.

### Step 2: variants on Oral

| Pool | Selector | NC | NC pairs | MQ | purity | gained / lost |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| pool | DAS Tool (baseline) | 225 | 521 | 294 | 0.9588 | |
| pool | S1 | 225 | 522 | 294 | 0.9588 | 0 / 0 |
| pool | S2 | 229 | 523 | 294 | 0.9598 | 4 / 0 |
| pool | S3 | 221 | 511 | 291 | 0.9553 | 2 / 6 |
| C1 v0 | DAS Tool | 228 | 524 | 298 | 0.9574 | 4 / 1 |
| C1 v0 | S2 | **232** | 526 | 298 | 0.9584 | 8 / 1 |
| C1 TNF | S2 | 230 | 524 | 295 | 0.9593 | 6 / 1 |
| C1 depth | S2 | 231 | 525 | 296 | 0.9580 | 6 / 0 |
| C1 v0 | S3 | 222 | 512 | 293 | 0.9531 | 6 / 9 |
| C2 | DAS Tool | 225 | 521 | 294 | 0.9585 | 0 / 0 |
| C3 | DAS Tool | 217 | 509 | 256 | **0.7880** | 0 / 8 |
| C4 | S2 | 229 | 520 | 293 | 0.9547 | 5 / 1 |

- **S3 reverses on Oral** (−4). Oral's larger versions more often carry
  another genome's marker-free contigs, as step 1 showed.
- **S2 gains 4, and C1 adds 3 more** (C1 v0 + S2: +7, purity −0.0004).
  Every C1 space helps a little; v0's features help most.
- **C2 adds nothing again, and C3 collapses purity** (0.788).

### Step 2: the registered tie-breaks (S2b, S4, S5) and Skin, the holdout

S2b, S4 and S5 were registered after the tables above and before any of
them ran; Skin's variants ran after all three were registered (C2 and C3
skipped, as registered).

| Pool | Selector | GI | Oral | Skin | Three sites | purity change (GI, Oral, Skin) |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| pool | DAS Tool (baseline) | 175 | 225 | 203 | 603 | |
| pool | S1 | 175 | 225 | 200 | −3 | 0, 0, −0.0002 |
| pool | S2 (first run, not eligible) | 175 | 229 | 198 | −1 | +0.0010, +0.0010, +0.0003 |
| pool | S2b | 175 | 226 | 199 | −3 | +0.0003, +0.0003, −0.0001 |
| pool | S3 | 177 | 221 | 198 | −7 | −0.0015, −0.0035, −0.0020 |
| pool | **S4** | 176 | 226 | 206 | **+5** | +0.0003, +0.0011, +0.0014 |
| pool | S5 | 176 | 227 | 200 | 0 | +0.0006, +0.0007, +0.0003 |
| C1 TNF | DAS Tool | 175 | 226 | 204 | +2 | +0.0004, −0.0003, +0.0014 |
| C1 TNF | **S4** | 175 | 227 | 208 | **+7** | +0.0008, +0.0007, +0.0028 |
| C1 TNF | S5 | 177 | 228 | 203 | +5 | +0.0011, +0.0002, +0.0017 |
| C1 v0 | S4 | 174 | 229 | 205 | +5 | +0.0008, −0.0003, −0.0034 |
| C1 v0 | S5 | 177 | 230 | 200 | +4 | +0.0016, −0.0009, −0.0043 |
| C1 v0 | S2 (not eligible) | 176 | 232 | 199 | +4 | +0.0020, −0.0004, −0.0042 |
| C1 depth | S4 | 176 | 228 | 205 | +6 | +0.0012, −0.0006, **−0.0097** |
| C4 | S4 | 176 | 225 | 206 | +4 | −0.0011, −0.0040, **−0.0051** |

(NC on all contigs; every pool × selector on every site is in
`variants-sam-<site>.json`, 35 per site.)

- **S4 is the only selector that gains on every site** (+1, +1, +3), and
  it raises purity on all three. With C1's split in TNF, it reaches +7
  (0, +2, +5; NC pairs +9, NC at ≥ 2 kb +8, MQ +5).
- **The misfit tie-break works where the foreign contigs are another
  species.** On Skin, all four genomes S4 gains are exact marker ties
  where the lower-misfit version is the cleaner one in truth (truth
  contamination 10% → 0.8%, 6.5% → 3.1%, 1.3% → 0.8%, 6.0% → 4.4%;
  `compare.py`). On GI, where the foreign contigs are mostly strains, it
  caught 1 of the 4 such ties. There the graph agrees with the version
  Leiden built, so its judgement is circular.
- **Ranking marker-estimated NC candidates first loses on Skin.** S1,
  S2b, S3 and S5 lose 3–5 there. All three of S1's losses are the same
  error. A version at 97.2% completeness and 5.6% contamination (truth:
  clean) falls just outside the estimated-NC box, and a worse version
  just inside it wins (92.5 / 4.7; truth: 84% complete). Marker estimates
  are too noisy near the box edges to threshold, and DAS Tool's continuous
  score ranks these better.
- **S2's first-run gain was luck.** On Oral, its arbitrary tie choices
  favoured smaller versions, which happen to be cleaner there (+4). S2b
  makes the same choices by rule and gains 1. On Skin, S2 loses 5.
- **C1 helps only in TNF.** In v0's features and in depth it costs Skin
  purity (−0.003 to −0.010) and loses GI genomes.

### Can v0's features separate the contaminated candidates at all?

`separability.py` runs three oracles on the "contaminated" pairs (Oral 30, Skin 64). Each
is given every contig's true label and asks whether a split could leave an
NC part:
- `knn`: a leave-one-out vote of the 10 nearest contigs;
- `anchors`: only the marker contigs keep their labels, and the rest take
  the vote of their 10 nearest marker contigs;
- `linear`: an in-sample logistic regression, which is optimistic.

| Space | Oral knn | anchors | linear | Skin knn | anchors | linear |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| v0 (TNF + depth) | 8 | 3 | 17 | 6 | 3 | 16 |
| TNF only | 3 | 2 | 5 | 5 | 3 | 12 |
| depth only | 7 | 2 | 11 | 5 | 1 | 1 |

(NC parts out of Oral's 30 and Skin's 64 pairs;
`separability-sam-<site>.json`.)

- **Even with true labels, local structure in v0's features separates only
  about a quarter of Oral's mixtures and a tenth of Skin's.** C1 reaches 2
  on each. None of Skin's 25 blobs over 5,000 contigs separates.
- **Most are large blobs** of 2,000–9,800 contigs holding 5–14 genomes, or
  strain mixtures whose second strain has short contigs. On Oral, TNF
  alone cannot separate the blobs and depth carries almost all the signal.
  On Skin, where the partners are other species, TNF carries more than
  depth, but its short contigs (median 2.7 kb) give it little to work
  with.
- **So cleaning is bounded by the representation, not by the split
  algorithm.** A better split could add a few genomes at most. The
  surgery ceiling's +39 needs features that tell these genomes apart.

### Side check: do read pairs link contigs here?

*Not in the plan; added 2026-12-09 to choose the next step.* Read pairs
are evidence that neither markers nor v0's features use. Two contigs
joined by pairs lie next to each other in one genome. E060's per-sample
tie classes already hold them: a pair class with one placement whose
mates lie on two contigs of the same assembly. `links.py` counts them on
Gastrointestinal's ten samples (`links-cami2-gastrointestinal.json`):

- **Links are almost absent.** 1,600–7,300 of each sample's 16.7 million
  pairs (0.01–0.04%) join two contigs, and only 2–72 eligible contigs
  per sample have a link of three or more pairs.
- **Most links join different genomes.** Among linked contigs of at least
  1 kb, a typical 15% of pairs lie in one genome (8–71% by sample, and
  0–27% for links of three or more pairs).
- **This fits how CAMISIM builds the gold-standard assembly.** Its
  contigs are the stretches of each genome that the reads cover, so a
  contig ends where coverage stops. With 2 × 150 bp reads on fragments of
  270 bp mean (`docs/benchmarks.md`), the two reads cover almost the whole
  fragment. A pair spanning such a gap would have covered it, so pairs
  rarely link neighbouring contigs. The few links are mostly repeats shared
  between genomes.
- **Read-pair links are no lever on these benchmarks.** They may be on
  real assemblies, whose contigs break at repeats and branches.

## Verdict and next

**Change.** The best variant, C1 in TNF plus S4, gains +7 NC over the
three dev sites against the `sam` baseline's 603 (GI 0, Oral +2, Skin
+5). That is below the +12 needed for keep. No site loses, and purity
rises on every site. S4 alone gives +5, gaining on all three sites.
Nothing enters `src/binner` now.

What E061 settles:
- **Selection is nearly at its truth-free limit.** Perfect selection of
  the current pools would add +29 (GI +10, Oral +12, Skin +7). What
  selection still loses are exact ties between versions of one genome,
  which markers cannot rank. The kNN graph ranks them only where the
  foreign contigs are another species (S4), because the graph built those
  versions. Ranking marker-estimated NC candidates first, by a greedy order
  or a global integer program, loses on Skin: marker estimates are too
  noisy at the NC thresholds. D022 stands, refined: the score is not the
  lever, and the pool is limited by the features.
- **Cleaning has a large headroom that the features cannot reach.**
  Truth-cleaned candidates would add +91 with DAS Tool as it is (GI +11,
  Oral +39, Skin +41). But even with true labels, local structure in v0's
  features separates only 8 of Oral's 30 and 6 of Skin's 64 contaminated
  mixtures. No split algorithm can do better than that.
  - SemiBin2's split adds at most 2 genomes per site.
  - Recursive Leiden adds nothing beyond the global grid.
  - Marker-only purification removes the markers that reveal a mixture
    and keeps the marker-free contigs, so purity collapses.
- **Skin's mixtures are species blobs.** They sit in its richest sample
  (S19, 241 genomes): 36–51 Mb, up to 20 genomes, with 2.7 kb median
  contigs. TNF and depth cannot tell them apart at that length. A
  reference can: the taxonomy mode already gives Skin 232 NC against 198
  (E055).
- **Read-pair links carry no signal on CAMI's gold-standard assemblies**
  (0.01–0.04% of pairs, mostly across genomes). They are no lever on these
  benchmarks.

**What changes now.**
- Nothing in `src` or the default config.
- S4 is kept as a measured candidate, not a promotion. It is small, it
  gains on every site, it raises purity, and it held on the holdout site.
  It costs one kNN-graph pass over the tied candidates. If a later change
  to selection or bins enters `src`, S4 (with C1 in TNF) can join it, and
  the combination is measured end to end. No end-to-end runs were made,
  so the planned $1.40 was not spent.

**Next (recommended): E062, completing bins with short contigs
(recruitment) under the `sam` depth.**
- **The headroom is the largest measured.** Under the `sam` depth, v0
  misses 352 reachable genomes on the three sites. "Short-contig" is the
  largest class (137 genomes), then contaminated (93), twin (62) and "in
  pool, not selected" (34). E059 measured perfect recruitment of v0's
  unbinned contigs at +69 NC (≥ 1 kb) and +100 (≥ 500 bp).
- **Why it failed before, and why to retry now.** E059's nearest-centre
  recruiter failed: 9–42% of recruited bp were right, mostly because the
  nearest bin was a strain. The `sam` depth has since lowered strain
  neighbours on Oral (E060), which was D038's first condition for
  returning to this.
- **The design should be a likelihood test, not a distance.** Each bin is
  a genome model:
  - expected reads per sample, proportional to the contig's length and
    the bin's abundance (Poisson or negative binomial);
  - the bin's 4-mer composition, a multinomial estimated from megabases of
    sequence.

  A short contig joins a bin only if that bin explains it much better than
  every other bin and better than an "unbinned genome" background, with
  calibrated rejection. Short contigs carry few reads and few k-mers. A
  likelihood weighs that evidence by its amount, where a z-scored
  distance treats a 1 kb contig like a 100 kb one.
- **First, offline:** re-measure the recruitment ceiling and the old
  recruiter's precision under `sam`. Then test the likelihood recruiter on
  the logged bins. It needs no cloud time until a winner is checked end
  to end.

## Errors and costs

- **Cost:** no cloud time. Everything ran offline on the Mac, and the
  planned end-to-end check (about $1.40) was not needed. Skin's `sam`
  table (44 MB) was downloaded from the bucket.
- **S2's tie-break was never enforced.** Its objective added 1e-3 ×
  score to each candidate's count, below HiGHS's default relative gap
  (1e-4) on objectives of about 30. `compare.py` found it, and S2b solves
  in exact stages. S2's first run stays reported. Its Oral gain is not
  counted toward keep, as the note recorded before Skin ran.
- **`--only` needed full variant names at first.** GI's first C2 run
  matched nothing and only printed the baseline. `--only` now also takes
  pool names, and C2 was run again.
- **A running process keeps the module version it imported.** An early GI
  variants run lacked C2 because C2 was added while it ran; C2 ran
  separately.
- **Truth stays in this folder.** The variants see no truth; `diagnose.py`,
  `separability.py`, `compare.py` and `links.py` use it to explain, on dev
  sites only.
