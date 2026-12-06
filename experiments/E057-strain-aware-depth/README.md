# E057 — Strain-aware depth for composition twins

Status: running · Verdict: —
Branch: none until a depth variant wins (it would change how depth is made) · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

## Question

Can a depth that resists cross-mapping separate the composition twins v0
misses, and how many NC genomes would that add to v0's reference-free
headline?

Why now (M3 target 3, the owner's next upgrade after taxonomy):
- **Twins are the largest class of reachable misses.** D032 misses 167 twin
  pairs: GI 19, Oral 106, Skin 42 (E054–E056 loss classes). The taxonomy
  mode recovered 1 of them.
- **They are strains of one species.** E054 found that 160 of the 167 mix
  two genomes of one species. With the current depth, the two copies'
  centres are a median 0.8–1.2 times the missed copy's own spread apart
  (GI, Skin, Oral). For random pairs of different species the ratio is
  42–271.
- **The suspected cause is cross-mapping.** CAMI simulated each genome's
  abundance per sample, so the twins' profiles need not be alike.

**How our depth is made** (read in strobealign 0.20.0's source,
`src/modes/abundance.rs`):
- Each sample's reads are mapped once to the concatenation of all ten
  samples' assemblies (`--aemb`).
- `--aemb` does no base-level alignment. It scores seed chains, and a read
  (or pair) counts 1/n toward each of the n locations tied for the best
  chain score.
- So a read from a stretch that two strains share exactly is split evenly
  between them, whatever their abundances. Strain p's abundance then leaks
  into strain q's depth, and the two profiles converge.
- In a concatenated multi-split reference, every genome assembled in
  several samples has several identical copies. Its reads are split over
  those copies too.
  - **So "unique placements only" (MAPQ) cannot work on this reference:**
    it would discard most reads of any genome assembled in two or more
    samples.
  - Unique placements make sense only against one sample's assembly
    (MAM-style). But there, reads of strains assembled only in other
    samples have no better place to go than a relative's contigs.
  - The reference changes depth a lot. Contig `S6C0` gets 12.4× from sample
    8's reads against sample 6's assembly alone, but 2.9× against the
    concatenation. Over the ten samples the ratio between the two runs from
    0.6 to 7, so it is not just the even split over copies.
- **The principled fix is abundance-aware reassignment.** Split tied reads
  in proportion to each location's abundance, estimated from the reads that
  are not tied (EM), as Mora does for reference strains and salmon/kallisto
  do for transcripts. Identical copies of one genome then share evenly, as
  now. Two strains share by their own abundances.

## Plan

Written before any truth file was downloaded or any run (2026-12-05).

### Step 2: the ceiling (Mac)

**Truth source.** CAMI's store holds CAMISIM's input abundances: for each
site, `short_read/abundance<N>.tsv` for every sample (about 20–27 KB each),
`genome_to_id.tsv` (105–149 KB) and `config.ini` (3 KB). That is about
1 MB for the three dev sites, downloaded only with the owner's approval.

Larger sources were found but are not needed for the ceiling:
- `reads/reads_mapping.tsv.gz`, the read-to-genome truth: about 300 MB per
  sample, 9 GB for the three dev sites;
- the source genomes: 3.2–4.3 GB per site;
- per-genome BAMs: about 3.6 GB per sample.

CAMISIM draws reads in proportion to abundance × genome size, so a genome's
expected coverage in sample k is proportional to its abundance there.

**Diagnostics.** On the 167 missed twin pairs of E054's
`twins-<site>.json` (D032's runs; p is the missed copy, q the genome mixed
with it in the same sample). Truth is used here only.
- **D1, true separation** (the ceiling):
  - *Truth:* each genome's true coverage profile is t_g = C_k · a_g,k, where
    a is its abundance in sample k. C_k is calibrated per depth column: the
    median of measured mean depth over abundance, across genome copies whose
    species has no other genome in the site.
  - *Ratio:* r_true = ‖φ(t_p) − φ(t_q)‖ / σ_p. Here φ is v0's depth
    transform (log1p, z-scored with the measured columns' mean and SD), and
    σ_p is p's measured spread, as in `twins.py`.
  - *Comparison:* r_true is compared with the measured ratio r_meas for the
    same pairs.
- **D2, where the measured depth goes wrong.** For each genome copy, the
  measured profile is compared with its true profile (shape: log, centred
  over samples), for twins against all other copies.
  - *Attraction:* the share of missed twins whose measured centre lies
    nearer the partner's true centre than their own.
  - *Leaked depth:* where p's true abundance is near zero, how much it
    measures, and from which relative: an assembled one (a tie, which EM
    can fix) or one assembled nowhere (which only an identity filter can
    fix).
- **D3, how identical the twins are.** The share of p's distinct 31-mers
  also found in q, from the two copies' contigs in that sample. A read from
  a stretch identical in both carries no strain information. This bounds
  what any read-based depth can recover.
  - *D3b* (added on 2026-12-05 after Gastrointestinal's first output, before
    Oral's and Skin's; it does not change any rule): the share of p's contig
    bp in contigs with at least 31 k-mers missing from q, about one
    differing site. Only there can EM tell the strains apart.
- **D4, free variants of today's depth** (no mapping):
  - *MAM:* each site's MAM target depth (all samples mapped to one sample's
    assembly; Oral S6, GI S0, Skin S1) for the twin pairs in those samples;
  - *Shape:* the concatenated depth with each contig's log profile centred
    over samples (its level dropped).

  Each gets the same ratio as D1.

**Ceiling rule** (decides whether step 3 runs). Call a pair separable at
r ≥ 2; E054 found 96–99% of random different-species pairs above 2, and
0–27% of missed twins with today's depth.
- **Real:** at least 56 of the 167 pairs (one third) have r_true ≥ 2, and
  at least twice as many as have r_meas ≥ 2. Step 3 runs.
- **Not real:** fewer than 56. The twins' true abundances are too alike for
  any depth to separate them. Step 3 does not run, and twins need
  sequence-level signals (read pairs, SNV profiles).

D2–D4 do not change this rule. They choose which depth variants step 3
builds.

### Step 3: strain-aware depth (one Spot VM job, if the ceiling is real)

**Candidate depths.** The diagnosis picks which of these are built. Each
one is defined now:
- **EM:** strobealign 0.20.0 `--aemb`, patched so that each read pair
  writes the set of contigs tied for its best placement (salmon-style
  equivalence classes) instead of adding 1/n to each. A per-sample EM then
  splits each class's bases by the contigs' abundances. This is the same
  mapper and the same placements as today; only the split of tied reads
  changes, which makes it a clean causal test. The patch is about 40 lines
  of Rust, built in the job with conda-forge's toolchain.
- **Identity-filtered:** full alignments (strobealign SAM output), counting
  only alignments of at least 99.5% identity. This removes reads from
  relatives assembled nowhere. It is built only if D2 finds such leaks.
- **Oracle:** the truth-calibrated coverage of D1, kept at each contig's
  measured deviation from its copy's mean. It is the upper bound and is
  never a candidate.
- *Not built:* MAPQ-unique placements on the concatenation (see above).

**Measured** for each depth:
- the twin ratio over the 167 pairs;
- E044's kNN diagnostic (same-genome share of each contig's 10 nearest
  neighbours, all contigs ≥ 1 kb) as the no-harm check on everything else;
- v0's NC on all three sites.

v0 is rerun with the new depth in place of the old (*replace*), and with
both side by side (*beside*: 20 depth columns, the same block weight).
Each run rebuilds the features, kNN graphs, Leiden grids, pools and
selection, scored by the harness's evaluator. A winner then gets logged
`binbench run` confirmations.

**Decision rule.** H3 is the NC gain on all contigs, summed over the three
dev sites, over D032's reference-free 564, for the best real depth variant
(replace or beside; the oracle never counts).
- **Keep:** H3 ≥ 11 (2%), and no site loses more than 3 NC.
  - The depth goes into the harness's preparation as a dataset input.
  - v0's default changes only by AGENTS.md's promotion rule, with logged
    runs.
  - The baselines keep their own recommended depth. The note reports that
    our depth step differs, as SemiBin2's split depth does.
- **Change:** 1 ≤ H3 < 11, or a site loses 4 or more.
- **Drop:** H3 ≤ 0. The depth is not the lever: twins need sequence-level
  signals.

*Secondary* (reported, never decisive): NC at ≥ 2 kb, MQ, purity, assigned
bp, twin pairs recovered, runtime, and the oracle's NC.

**Cost** (Spot n2-standard-32 at $0.93/hour; timings from the MAM
preparation, 32 threads):
- Mapping: `--aemb` against each site's concatenation took 94–263 s per
  read set, so 30 read sets take about 1.5 hours with the reads copied from
  the bucket's mirror. The EM itself takes minutes.
- Identity-filtered, if built: full alignments took 245–328 s per Oral read
  set, about 2.5 hours for 30.
- v0 reruns: about 40 minutes per depth variant for three sites (E053).
  The oracle, EM replace and EM beside take about 2 hours.
- **Total:** about 4–6 hours, $4–6, capped at 7 hours. The exact estimate
  comes after step 2, when the variants are chosen (see Results: about 4.3
  hours, $4.20).

## Results

### Step 2: the ceiling is real (Mac, `ceiling.py`, `ceiling-<site>.json`)

**Truth files** (downloaded 2026-12-05 with the owner's approval; MD5 equal to
the store's; `data/cami2-taxonomy/abundance/`, ignored by Git): each dev
site's ten `abundance<N>.tsv`, `genome_to_id.tsv` and `config.ini`, 36 files,
1.0 MB. CAMISIM's `config.ini`:
- the abundances come from supplied distribution files (`mode=differential`);
- reads are ART (`mbarc` profile), 5 Gbp per sample, 270 ± 27 bp fragments.

**What the abundances are.** Mostly whole counts from 16S OTUs:
- 1.0 is the commonest value (586 of Oral's 1,788 positive values);
- where one OTU holds several strains, its count is split between them in
  fixed proportions, so such strains have proportional profiles;
- every genome with an abundance in a sample is in that sample's assembly.
  The positive values equal the genome–sample pairs: 543, 1,788 and 970.

**Calibration.** Measured copy depth against C_k × abundance, over copies of
species with one genome: median |log2 error| 0.57 (GI), 0.59 (Oral), 0.77
(Skin); 62–75% within 2×. Coverage follows abundance, with copy-level noise.

| Missed twin pairs | GI | Oral | Skin | Total |
| --- | ---: | ---: | ---: | ---: |
| pairs | 19 | 106 | 42 | 167 |
| separable, today's depth (r ≥ 2) | 1 | 30 | 7 | 38 |
| **separable, true abundances (r ≥ 2)** | **12** | **71** | **17** | **100** |
| r ≥ 1: today's depth / true abundances | 8 / 15 | 57 / 95 | 19 / 25 | 84 / 135 |
| median r: today's depth / true abundances | 0.90 / 6.11 | 1.19 / 3.47 | 0.86 / 1.61 | |
| true profiles identical / proportional | 0 / 3 | 1 / 4 | 10 / 24 | 11 / 31 |

**Ceiling rule:** 100 ≥ 56, and 100 ≥ 2 × 38. **Real: step 3 runs.**

**Where the measured depth goes wrong (D2):**

| | GI | Oral | Skin |
| --- | ---: | ---: | ---: |
| twins nearer the partner's true centre than their own | 11 of 19 | 49 of 106 | 13 of 42 |
| control: random pairs of different species | 13 of 192 | 28 of 186 | 30 of 171 |
| where p is absent and q present: p's depth as a share of q's true coverage (median) | 57% | 65% | 32% |
| control: random pairs | 0.1% | 8% | 2% |

So a missed twin's contigs carry about half of their partner's coverage
in samples where the twin itself is absent: cross-mapping. Since every
genome present is assembled, none of it comes from relatives assembled
nowhere. **An identity filter would not help, and is not built.**

**How identical the twins are (D3):**

| | GI | Oral | Skin |
| --- | ---: | ---: | ---: |
| share of p's 31-mers also in q (median; quartiles) | 99.5% (97.5–99.9) | 82% (67–96) | 78% (63–89) |
| share of p's contig bp with at least one difference from q (median; quartiles) | 96% (52–99) | 98% (88–100) | 99.6% (93–100) |

Most of each twin's length lies in contigs with some difference from its
partner, so reads there can tell the strains apart. This is where EM can
work. Gastrointestinal's twins are the most identical.

**Free variants of today's depth (D4) do not help:**
- *MAM target depth:* r ≥ 2 for 0 of 2, 4 of 11 and 0 of 8 pairs in the
  target samples. All samples' reads mapped to one assembly cross-map
  onto relatives instead.
- *Shape* (each contig's log profile centred): 42 pairs at r ≥ 2,
  against 38 with today's depth.

**A first check of the oracle in v0's features** (`depth_diagnostics.py` on
the Mac, Gastrointestinal; `depth-diagnostics-mac-cami2-gastrointestinal.json`):
- the oracle depth separates 17 of 19 twin pairs (today's depth: 1);
- the kNN same-genome share (k = 10, v0's features) rises from 0.846 to
  0.926 over all contigs, and from 0.60 to 0.79 for the twins' copies.

So correct depth would help clustering broadly, not only for twins.

### Step 3: the job (chosen from the diagnosis)

- **Depths:**
  - *EM* (`strobealign-em.patch`): replacing the card's depth, and beside
    it;
  - *the oracle* (`oracle.py`), as the upper bound.
- **Not built:**
  - the identity filter (no relatives assembled nowhere);
  - MAPQ-unique placements (the concatenation's copies).
- **The patch, tested on the Mac:**
  - On a synthetic pair of contigs one SNP apart, with reads from one of
    them, the plain split gives 96 and 84; EM gives 180.0 and 0.002, the
    truth (180 and 0).
  - On 400,000 read pairs of Gastrointestinal sample 0 against its own
    assembly, the plain column equals official strobealign 0.20.0's
    `--aemb` exactly, and EM conserves the mapped bases.
  - EM converges in 796 iterations (cap 1,000), moves 24.5% of contigs by
    more than 0.1 in log(1 + depth), and takes 3 s.
- **Cost** (Spot n2-standard-32 at $0.93/hour, 300 GB pd-balanced):
  - mapping with EM: 30 read sets, two at a time with 16 threads, streamed
    from the bucket, about 1.5 hours;
  - depth tables and diagnostics: about 50 minutes;
  - v0 runs (EM, EM beside, oracle; three sites each): about 2 hours.
  - **Total: about 4.3 hours, $4.20; capped at 6 hours ($5.80).**

### Step 3 results: EM depth loses; the oracle wins

**The job** (`20261205t175938z-e057`, commit `d6a4dd5`, Spot n2-standard-32,
300 GB pd-balanced, no preemption). It ran 3 h 44 min, about $3.60 of
credits; two failed launches before it cost about $0.10 (see Errors).
- *Mapping with EM:* 14 min (GI), 33 min (Skin) and 33 min (Oral) for ten
  read sets each, two at a time with 16 threads. Each sample wrote 0.39–0.66
  million equivalence classes (GI), 1.3–1.8 million (Skin) or 1.9–3.2
  million (Oral).
- *EM:* it reached its cap of 1,000 iterations in all 30 samples, in 10–175 s
  each, so it had not fully converged.
- *Checks:* at every site the plain column reproduces the card's depth table
  (at most 6 values per sample differ in the last printed digit). EM moves
  16–31% of contigs by more than 0.1 in log(1 + depth).
- *v0 runs:* 5–26 min each. Diagnostics failed on the VM: E051's
  `latest()` found no E053 run in the VM's run log. They were rerun on the
  Mac (`depth-diagnostics-mac-<site>.json`).

**NC** (all contigs, the harness's evaluator; D032 = the E053 runs):

| Depth | GI | Skin | Oral | Sum | H3 |
| --- | ---: | ---: | ---: | ---: | ---: |
| D032 (card depth) | 168 | 194 | 202 | 564 | |
| EM, replacing | 159 | 162 | 158 | 479 | **−85** |
| EM, beside the card's | 170 | 186 | 188 | 544 | **−20** |
| oracle (upper bound) | 182 | 194 | 229 | 605 | +41 |

Run ids: EM `20261205T192741Z-0f2be0`, `20261205T193416Z-27d6c0`,
`20261205T195016Z-a16e6e`; beside `20261205T201659Z-3571b2`,
`20261205T202310Z-70f129`, `20261205T203838Z-1d95e7`; oracle
`20261205T210255Z-f7f0f1`, `20261205T210849Z-2f457c`,
`20261205T212339Z-95d6a5` (GI, Skin, Oral).

*Secondary* (sums over the three sites; `results.py`, `results-<site>.json`):

| Depth | NC ≥ 2 kb | MQ | NC genome–sample pairs | twin pairs gained | pairs lost | purity (GI / Skin / Oral) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| D032 | 631 | 720 | 1,131 | | | 0.983 / 0.958 / 0.961 |
| EM, replacing | 513 | 621 | 868 | 3 | 290 | 0.961 / 0.934 / 0.938 |
| EM, beside | 609 | 718 | 1,074 | 4 | 91 | 0.976 / 0.954 / 0.952 |
| oracle | 661 | 754 | 1,291 | 71 | 51 | 0.986 / 0.969 / 0.973 |

The oracle gains 13, 11 and 47 twin pairs, 71 of the 167. It also gains
other classes: Skin gains 32 short-contig pairs and Oral 22 contaminated
pairs. Skin's 47 extra pairs add no NC genome, because each of those genomes
was already near-complete in another sample.

**Diagnostics** (missed twin pairs at r ≥ 2 / median r; kNN same-genome
share, all contigs / twin copies):

| Depth | GI (19 pairs) | Skin (42) | Oral (106) |
| --- | --- | --- | --- |
| card | 1 / 0.90; 0.846 / 0.602 | 7 / 0.86; 0.608 / 0.459 | 30 / 1.19; 0.650 / 0.607 |
| EM | GI_EM | 4 / 0.81; 0.523 / 0.388 | 8 / 0.69; 0.457 / 0.359 |
| card + EM | GI_PEM | 4 / 0.89; 0.611 / 0.477 | 8 / 0.88; 0.632 / 0.556 |
| oracle | 17 / 8.86; 0.926 / 0.785 | 26 / 2.78; 0.689 / 0.437 | 87 / 3.74; 0.799 / 0.894 |

EM makes everything worse at once: fewer twin pairs separate, and every
contig's neighbours are less often from its own genome. Beside the card's
columns, it dilutes rather than adds. EM fails as a depth estimator, not
only as a twin resolver.

### Why EM failed (diagnosis after the runs; GI, `assembly_em.py`, `assembly-em-cami2-gastrointestinal.json`)

The job saved each sample's equivalence classes (`<bucket>/binner/runs/E057/<site>/aemb/`).
`assembly_em.py` reads them back for Gastrointestinal. It checks that the
1/n split of the classes reproduces the plain column, which it does in all
ten samples.

**Most mapped bases are tied between assemblies.**
- Only 8–19% of a sample's mapped bases have a single best placement
  (S3: 46%).
- 49–91% are tied across sample assemblies: the concatenation holds a copy
  of each genome in every assembly that assembled it.
- In 26–57% of the bases, some assembly holds more than one of the tied
  placements. Those are the ties that strain EM is meant to resolve.

**EM moves each contig by a factor set by its copies elsewhere.** Ratio of
EM to plain depth (summed over samples), on contigs ≥ 1 kb of a known
genome, by the share of the contig's bases tied across assemblies:

| Cross-assembly share | twin genomes: median ratio (contigs) | other genomes |
| --- | --- | --- |
| < 0.25 | 1.00 (2,424) | 1.00 (27,324) |
| 0.25–0.50 | 2.19 (377) | 1.42 (6,330) |
| 0.50–0.75 | 2.26 (1,266) | 1.25 (14,519) |
| ≥ 0.75 | 0.89 (4,461) | 0.72 (98,015) |

Contigs sharing part of their reads win those reads from shorter or more
fragmented copies; contigs sharing nearly all of them lose to longer copies.
The factor varies from contig to contig within a genome. A genome–sample
target's bp-weighted spread in the depth block (z-scored log1p, median of
313 targets with ≥ 5 contigs) is:
- 0.58 with EM;
- 0.22 with the card's depth;
- 0.17 with the oracle.

So EM scatters each genome's contigs, which is the loss in every table above.

This is EM's maximum-likelihood answer on a redundant reference. Copies
of one sequence cannot be told apart, so the likelihood favours giving
shared reads to whichever copy explains them over the least length.
Salmon, kallisto and Mora all assume distinct targets (transcripts or
reference genomes). A multi-split concatenation of ten assemblies violates
that assumption. The Mac test, one sample mapped against its own assembly,
had no such copies and so could not show it.

PERASSEMBLY

## Verdict and next
