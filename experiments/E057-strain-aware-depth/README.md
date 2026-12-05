# E057 — Strain-aware depth for composition twins

Status: planned · Verdict: —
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
  comes after step 2, when the variants are chosen.

## Results

## Verdict and next
