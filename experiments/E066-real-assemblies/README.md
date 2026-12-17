# E066 — The virtual co-assembly on real assemblies

Status: done (2026-12-17) · Verdict: **keep** (D046)
Branch: `exp/E066-real-assemblies` · Datasets: new `cami2-oral-megahit` (design) and
`cami2-marine-megahit` (holdout); the gold-standard suite (`cami2-gastrointestinal`,
`cami2-oral`, `cami2-marine`) as a regression check

## Question

E065's pooled pass (D045) took the suite from 595 to 742 NC, 136 of the 147 on
marine. It merges the contigs of all samples along *exact, unambiguous*
overlaps. CAMI's gold-standard contigs are the best case for that:
- they have no errors, so one genome's contigs from two samples agree base for
  base;
- a contig exists wherever one read pair landed, so a genome at 1x still leaves
  contigs to link.

In E065's simulation one wrong base per 10 kb cut linked pieces from 316 kb to
8 kb, and one per kb removed almost all of them. E066 asks:

1. **What does a real assembler's output look like across samples?** How often do
   contigs of one genome from two samples disagree, and how: substitutions,
   indels, ends, chimeras? How many genomes would perfect, exact and tolerant
   linking make reachable?
2. **What does D045's pass give on real assemblies?** No linking (D043), exact
   linking (D045), and, if the diagnosis shows room, an error-tolerant linker.
3. **How does it compare with the standard alternatives?** SemiBin2 on the same
   per-sample assemblies, and a real co-assembly of the pooled reads.

## Research (2026-12-15, before the rule)

- **PlasMAAG** (Rasmussen lab, bioRxiv 2025.02.26.640269) is the nearest
  precedent. It assembles each sample alone (metaSPAdes) and links contigs of
  different samples by alignment: BLAST hits of at least 98% identity over at
  least 500 bp, between contigs of at least 2 kb. The links do not merge
  contigs. Together with the assembly graphs they form a graph whose node2vec
  embedding is a contrastive signal for VAMB's VAE. Its CAMI II tests use
  *re-assembled* human toy datasets, as E066 does. (Thresholds from a page
  summary; check them against the paper before relying on them.)
- **Merging assemblies** is old: MeGAMerge (2014) and SqueezeMeta's "merged"
  mode combine per-sample contigs by overlap consensus. Their known risks are
  carried-over errors and duplicated sequence. MetaHipMer's authors report that
  merged separate assemblies have far more errors than a true co-assembly. None
  of them bins.
- **Co-assembly against per-sample assembly.** Yazhini et al. (Brief.
  Bioinform. 2025, three CAMI II datasets) find co-assembly with multi-sample
  depth best for low-coverage data and per-sample assembly with multi-sample
  depth best for high coverage. Co-assembly reaches low-abundance genomes but
  merges strains and makes inter-sample chimeras.
- **Expected error level.** In the CAMI II assessment (Meyer et al. 2022),
  HipMer made the fewest mismatches on marine, 67 per 100 kb against the
  references, and MEGAHIT had the highest contiguity. These counts include strain
  collapse, but they put one difference per 1–2 kb within reach. That is the
  regime where E065's exact linker fails in simulation.

## Plan

### Data: real assemblies of two sites (Spot VM)

- **Sites.** Marine, where E065's gain was, and Oral rather than GI, because
  strains are the main risk of tolerant linking: Oral's missed twins share 82%
  of their 31-mers, GI's 99.5% (E057, E060).
- **Assembly.** MEGAHIT 1.2.9, default settings (`meta` preset), per sample from
  the mirrored reads (`binner/reads/<site>/S*.fq.gz`, interleaved 2 × 150 bp).
  Contigs renamed `S<n>C<m>` and concatenated, as the gold-standard sites are.
- **Labels (truth, outside `src/binner`).** Each contig is aligned with minimap2
  to the gold-standard contigs *of its own sample*, which carry CAMI's genome
  ids. A contig gets a genome if alignments of that genome cover at least 90% of
  it and no other genome covers it about as well. It is *unknown* if it is
  chimeric (two genomes over separate parts) or ambiguous (two genomes over the
  same part with nearly the same identity), or if too little of it aligns.
  Unknown bp count against a bin's purity, as on every site.
- **Genome sizes** for NC come from the labelled assembly (AMBER's rule, as on
  the gold-standard sites). **Real counts** use each genome's length: marine's
  from its reference positions (CAMI's mapping files, E065); Oral's from the
  Lander–Waterman estimate on its gold-standard contigs (E065's `common65`,
  which errs low on the covered share, so long).
- **Depth.** D039's `sam` route for every sample against the concatenation,
  as the default uses.
- **Cards.** `cami2-oral-megahit` and `cami2-marine-megahit`: a new kind of dev
  card, simulated reads with a real assembly and truth by alignment.
- **Timing first.** One sample of each site through MEGAHIT, labelling and
  mapping, before the rest is sized.

### Step 1: diagnosis (truth)

- *Disagreements.* Contigs of different samples aligned to each other (minimap2,
  base-level). For overlapping pairs of one genome: identity, substitutions and
  indels per kb, the bp at each end that do not align, and the share of exact
  overlaps. The same for pairs of different genomes (strains) and chimeric
  contigs.
- *Reachable genomes* (E065's definition: at least 90% of a copy's assembled bp
  in pieces of at least 1 kb, copies of at least 200 kb) under:
  - no linking;
  - exact linking (`binner.link`);
  - *oracle linking*: every detected overlap between contigs of one genome, none
    between genomes (the best any linker using these overlaps can do);
  - on marine also *perfect positional linking* (E065's definition on the
    reference positions).

### Step 2: an error-tolerant linker, only if the oracle shows room

**Gate:** oracle linking makes at least 10 more genomes reachable than exact
linking on the two real-assembly sites together. Otherwise no tolerant linker
is built, and E066 reports D045 on real assemblies.

Design, to be fixed by the diagnosis:
- *Seeds* along each contig's ends, not only its last 31-mer, so an error near
  the end does not hide the overlap.
- *Verification* by banded alignment over the overlap, accepting a mismatch rate
  up to ε, with a small allowance for unreliable bases at contig ends.
- *Ambiguity* as in E065, but two contigs reaching over an end disagree only
  when they differ by more than ε. Two contigs of one sample over one end, or
  one of the contig's own sample, still make it ambiguous: that is the strain
  test.
- *ε calibrated per run, truth-free,* from the divergence distribution of the
  run's own overlaps. Same-genome overlaps should sit near the assembler's error
  rate and strain overlaps above it.
- Numba if fast enough, as `binner.link` is; Rust if not.

### Step 3: comparisons

On both real-assembly sites, logged runs:
- D043 (`pooled: off`), D045 (exact linking), the tolerant linker;
- SemiBin2, multi-sample, with split-contig depth (E047's protocol);
- a **co-assembly** of each site's pooled reads (MEGAHIT), binned by v0 with
  the ten samples' depth. It is scored as one assembly, so its NC counts genomes
  once, as the distinct-genome count does on the multi-split sites. The fair
  comparison between assemblies is the *real* count. If the budget allows only
  one co-assembly, it is marine's.
- The tolerant linker on the gold-standard suite, on the default's logged
  per-sample bins (`pass_src.py`), as a regression check against 742.

### Decision rule (written 2026-12-15, before any run)

The design site is Oral's real assembly; marine's real assembly is scored once,
with the frozen linker. Marine's *truth* is used in step 1's diagnosis, so it is
a holdout for the binning result, not for the linker's design (as in E065).

- **D045 on real assemblies** (reported, not a keep rule). If exact linking gains
  2 NC or fewer over D043 on the two real sites together, D045's gain is a
  property of gold-standard contigs, and its decision entry says so.
- **The tolerant linker against exact linking (D045):**
  - **Keep** (it replaces the exact linker in `binner.link`): **≥ +10 NC** on the
    two real sites together; no real site loses more than 2; no real site's
    bp-weighted purity falls by more than 0.01; the *real* NC count (one recovered
    copy holding 90% of the genome's length) does not fall; on the gold-standard
    suite at least 739 NC, no site losing more than 2, and no purity drop above
    0.005 (those contigs have no errors, so any change there is strain merging);
    and its pooled pass on marine's real assembly takes at most 1.5 times the
    exact pass's time.
  - **Change:** +3 to +9, or ≥ +10 that fails another condition.
  - **Drop:** +2 or less.
- SemiBin2 and the co-assembly are reported beside these, in NC and in real
  counts. A co-assembly far ahead in real counts would point the next experiment
  at pooling reads, not contigs.

### Cost

$10 of Spot time is approved (C3D, `BINNER_VM=c3d`). Rough plan, to be revised
after the timing job:
- timing (one sample per site; MEGAHIT, labels, a mapping slice): about $0.5;
- 18 more MEGAHIT assemblies: $2–4;
- labels and `sam` depth for both sites: about $1;
- v0's runs (per-sample part once per site, pooled passes as arms): about $1.5;
- SemiBin2 with split-contig depth: about $1;
- co-assemblies: about $2 each, marine first.

If the timing job puts the plan above $10, the co-assemblies shrink first
(marine only). Anything beyond $10 goes to the owner first.

## Results

### Timing, and what the reads are like (job `20261215t153849z-e066-time`)

One sample per site, MEGAHIT on c3d-standard-16 (16 vCPUs), then labels:

| | Marine S0 | Oral S7 |
| --- | ---: | ---: |
| MEGAHIT | 60 min | 38 min |
| Peak memory | 7.5 GB | 7.5 GB |
| Contigs; bp (gold standard's bp) | 402,045; 378 Mbp (910 Mbp) | 97,011; 97 Mbp |
| N50 | 1,256 bp | 1,504 bp |
| Labelled bp | 92.6% | 82.6% |
| Chimeric; ambiguous; unaligned bp | 5.7%; 0.7%; 1.0% | 10.1%; 5.8%; 1.6% |
| Differences from the own gold-standard contig, per kb aligned | 11.3 | 12.5 |
| Contigs aligned end to end without a difference | 2.5% | 3.4% |

- *Real contigs are far from error-free.* Only 2–3% of them match their
  gold-standard contig exactly. The differences are substitutions (Oral's long
  contigs: 766 substitutions against 16 indels over 253 kb), and they fall with
  coverage: 17 per kb below 3x, 13 at 3–5x, 10 at 5–10x, 6.7 at 10–20x (Oral
  S7, coverage from E065's estimate). Genomes alone in their species in the
  sample are no cleaner (11.0 against 10.9 per kb on marine), so this is not
  strain collapse.
- *The cause is CAMI II's reads.* Mapped to their own gold-standard contigs,
  Oral S7's reads differ at 3.2% of bases; 2% of reads are error-free. The
  errors sit in low-quality bases: bases below Q10 (6.9% of all) are wrong
  44.5% of the time, bases of Q30 and above 0.03%. Errors rise along the read,
  from 0.7% in the first 30 cycles to 7.4% in the last 20.
- *Quality trimming does not remove them.* fastp, cutting where a 4-base window
  falls below Q20 and dropping reads under 50 bp, removed 29% of the bases and
  still left 1.6% differences. It would cost coverage exactly where linking
  matters. **The assemblies stay as planned: MEGAHIT on the untrimmed reads,
  default settings.**
- *The contig errors come in clusters.* On Oral S7's contigs of at least 1 kb
  aligned end to end (4.6 differences per kb): half of the gaps between
  consecutive differences are under 20 bp; a typical cluster is 4–8
  substitutions within 50 bp, mostly transitions; 30% of the differences lie
  within 150 bp of a contig end. Merged within 20 bp, they make 2.3 clusters per
  kb. Random SNPs make 2.8 such clusters per kb at 0.3% divergence, 5.3 at 0.6%
  and 8.2 at 1%. So two contigs of one genome, with independent errors, would
  differ about as often as two strains 0.6% apart, which is how close Oral's
  missed twins are (E057). Whether errors repeat at the same places across
  samples, which would make contigs of one genome agree with each other more
  than with the truth, is the diagnosis's first question.
- *So E066 tests the opposite extreme from E065.* Gold-standard contigs have no
  errors; these have about 1% at low coverage, more than modern Illumina data
  would give. A tolerant linker must therefore calibrate ε from the run's own
  overlaps, not take a fixed value from this benchmark.
- *Sizing.* The remaining 18 assemblies take about 15 hours on 16 vCPUs
  (about $2.6 on c3d-standard-16). Memory allows smaller machines, but MEGAHIT
  scales with threads, so the cost per sample is about the same.

### Diagnosis on early subsets (jobs `20261215t190816z-e066-diag-oral2`, `20261215t214908z-e066-diag-marine4`, `20261215t221650z-e066-sweep-marine4`)

Run on the first assemblies, so that the bulk job could be stopped before Oral
if linking could not work on real contigs: Oral S6–S7 (`cami2-oral-megahit-t2`)
and marine S0–S3 (`cami2-marine-megahit-t4`), every contig whatever its length.
Pairs are minimap2 `asm20` alignments between contigs of different samples
(`diagnose.py`); tolerant linking is the prototype itself (`sweep.py`).

| | Oral, 2 samples | Marine, 4 samples |
| --- | ---: | ---: |
| Contigs; bp | 165,382; 217 Mbp | 1,960,228; 1,720 Mbp |
| Labelled bp | 87.2% | 91.1% |
| Same-genome overlaps (contained, dovetail) | 20,013; 15,788 | 831,967; 943,637 |
| … differences per kb (contained) | 12.3 | 14.9 |
| … median divergence, contained / dovetail | 1.8% / 2.6% | 1.9% / 2.4% |
| … 90th percentile, contained / dovetail | 5.4% / 6.7% | 4.0% / 5.2% |
| … share without any difference | 2–7% | 1–4% |
| Other-genome overlaps: median divergence, contained / dovetail | 4.9% / 5.4% | 6.1% / 4.8% |
| AUC, divergence separating same from other genome (overlaps 0.3–1, 1–3, ≥ 3 kb) | 0.76, 0.76, 0.73 | 0.83, 0.78, 0.78 |
| Indels per kb (same genome) | 0.08–0.14 | 0.03–0.04 |

- **Two contigs of one genome from two samples differ at about 2% of their
  bases**, almost all substitutions. Fewer than one overlap in ten is exact.
- **Errors are mostly independent across samples.** On Oral, same-genome pairs
  differ at 83–89% of the rate that their own errors against the gold standard
  (alignment edits only) predict if independent. So contigs of one genome do not
  agree with each other more than with the truth. (`diagnose.py`'s built-in
  ratio, 0.63 and 0.66, divides by edits that include unaligned contig bases and
  overstates the expectation.)
- **Divergence separates one genome from two only moderately** (AUC 0.73–0.83),
  and worse for long overlaps: two genomes overlap over kilobases only when they
  are close relatives. Clusters of differences per kb separate no better.
- **Ends.** A third of same-genome overlaps leave a few unaligned bases at an
  end (median 0, 90th percentile 9–10 bp): real contigs' ends are their least
  reliable bases.

**Reachable genome copies** (E065's definition) under each linking. *Clean*
counts a contig's piece only if at least 95% of the piece's labelled bp is one
genome:

| Linking | Oral: copies (genomes) of 144 | Marine: copies (genomes) of 896 |
| --- | ---: | ---: |
| None (D043) | 29 (23) | 113 (53) |
| Exact (D045) | 30 (23) | 115 (54) |
| Oracle: every same-genome overlap | 54 (33) | 347 (99) |
| Perfect positional | — | 393 (114) |

- **Exact linking reaches almost nothing on real contigs**: one copy more on
  Oral, two on marine. This is the step 1 answer for D045: its gain needs
  error-free contigs.
- **The gate passes.** The oracle makes 10 (Oral) and 45 (marine) more genomes
  reachable than exact linking, 55 together against the 10 required.

**Tolerant linking** (the prototype, `HANG` 10; job
`20261215t222958z-e066-sweep-marine4-nosr` for marine's variant). Clean
reachable copies, and the bp-weighted purity of pieces of several contigs. *Rules*
is the prototype as designed. In the *variant* (`sample_rules=False`), contigs
of the end's own sample, and two contigs of one sample over an end, only vote in
the agreement test, and links stay across samples (see below):

| ε | Oral, rules | Oral, variant | Marine, rules | Marine, variant |
| ---: | ---: | ---: | ---: | ---: |
| 0 (exact) | 30 (0.980) | — | 114 (0.984) | — |
| 0.005 | 31 (0.962) | 31 (0.965) | 116 (0.987) | — |
| 0.01 | 32 (0.940) | 34 (0.940) | 123 (0.982) | 124 (0.982) |
| 0.02 | 36 (0.929) | 39 (0.929) | 134 (0.976) | 135 (0.974) |
| 0.03 | 38 (0.923) | 41 (0.919) | 150 (0.973) | 155 (0.964) |
| 0.05 | 38 (0.919) | — | 173 (0.969) | 211 (0.956) |
| 0.08 | — | — | — | 271 (0.946) |
| Oracle | 54 | | 347 | |

- **On marine, tolerance pays as ε rises.** The variant at ε = 0.08 reaches 271
  copies, two thirds of the way from exact linking (114) to the oracle (347),
  with pieces 95% pure.
- **On Oral it stops at 3%,** with 8 copies more than exact linking and pieces
  only 92% pure. 21–27% of Oral's accepted links join two genomes
  (at ε = 0.01: 1,466 of 6,949 labelled links; at 0.03: 4,693 of 17,308), with
  the same divergence and overlap length as the correct ones (median 0.6% at
  ε = 0.01). These are strains whose differences are no larger than two contigs'
  errors. Sequence alone cannot separate them on these contigs; that needs
  another signal, such as abundance across samples, or cleaner contigs.
- **What blocks the rest.**
  - On Oral at ε = 0.03, 88% of the blocked contig ends (59,846 of 67,730) are
    blocked by a contig of the end's own sample. MEGAHIT's contigs overlap their
    graph neighbours (same-sample overlaps: median 121 bp), so on real
    assemblies the own-sample rule fires at most branch points of the graph,
    not only at strains and repeats. A variant in which own-sample contigs only
    vote in the agreement test (`sample_rules=False`; links stay across
    samples) reaches 39 and 41 copies at ε = 0.02 and 0.03, with the same purity.
  - Of the oracle's overlaps within ε (ε = 0.03), the prototype finds 99% and
    links 68%. The agreement test rejects the others, because two contigs
    reaching past an end each carry their own errors. 35% of same-genome
    overlaps are more than 3% divergent, out of reach of any ε that keeps
    genomes apart.

### Plan after the diagnosis (written 2026-12-16, before any NC run on real assemblies)

The decision rule above stands. What the diagnosis changed is the linker that the
rule tests, and how its tolerance is set:

- **Linker.** The prototype with the variant's end rule (`sample_rules=False`:
  own-sample contigs over an end only vote in the agreement test; links stay
  across samples) and `HANG` 10.
- **ε calibrated per run, truth-free** (`tolerant.calibrate`). 20,000 random
  contigs of at least 300 bp are scanned at 10% tolerance for contigs of other
  samples of 300–3,000 bp lying inside them. ε = A × the 10th percentile of
  those containments' divergence. A calibrated 0 runs the exact linker itself.
  Why the 10th percentile: on gold-standard contigs the median is not 0 (Oral
  S6–S7: 0.9%, because strains overlap at 0.5–4%), but the 10th percentile is
  (Oral S6–S7 and GI S0–S1: 0; 15–39% of containments are exact). On Oral's real
  S6–S7 it is 0.9% (fewer than 1% exact). So clean contigs keep D045 exactly,
  noisy ones get a tolerance in proportion to their noise, and a fixed ε can
  never merge the gold-standard sites' strains. Calibration takes 3–7 s on
  Oral's real subset and 2–4 minutes on GI's gold standard (4 threads).
- **Design site: Oral's real assembly (10 samples).** On D043's logged bins
  (`pass66.py`): exact, and the calibrated linker at A = 2, 3, 5 and 8 (about
  1.8–7% on Oral's subset); also A = 3 with the sample rules, to measure the
  variant. **A is chosen** as the arm with the most NC on Oral among those
  whose bp-weighted purity is at least exact linking's minus 0.01; ties go to
  the smaller A. The grid reaches 8 because marine's reach kept rising to 8%
  in the diagnosis (marine's truth thus shaped the grid, not the choice).
- **Marine's real assembly is scored once**, with the frozen A, beside D043 and
  exact linking.
- **Gold-standard regression.** The calibration is computed on each suite
  site's contigs. Where it is 0 the linker is D045's, and the suite's NC stays
  at 742 by construction. Any site where it is not 0 gets the pass and the
  regression condition as written.
- SemiBin2 and the co-assembly as planned.

### Gold-standard regression: the calibration (job `20261216t025313z-e066-calib-gsa`)

`calib` on each gold-standard site's full contigs (20,000 random query contigs,
e2-highmem-8, records in `calib/`):

| Site | Containments | Exact | q10 | q25 | Median | Seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gastrointestinal | 716,242 | 35.5% | 0 | 0 | 0.25% | 185 |
| Oral | 344,092 | 27.6% | 0 | 0 | 0.91% | 33 |
| Marine | 146,967 | 35.4% | 0 | 0 | 0.93% | 52 |
| Skin (reported apart) | 636,991 | 26.8% | 0 | 0 | 0.54% | 35 |

The calibrated tolerance is 0 on every gold-standard site, for any A, so the
calibrated linker runs `binner.link` itself there. **The suite's 742 NC (and
Skin's 219) stand by construction**, as the plan says; no gold-standard pass is
needed. Even the 25th percentile is 0: a quarter or more of cross-sample
containments are exact on error-free contigs, against under 1% on real ones.

The bulk job `20261215t182015z-e066-bulk` was preempted (Spot) at 02:43 UTC on
2026-12-16 while assembling marine S8, after 8.4 hours. Finished steps are in
the bucket and are skipped on a rerun.

C3D Spot capacity in us-central1-a then dried up: Google reclaimed
`dl-binner-c3d` seven times from 02:43 to 05:55 UTC, every 25–30 minutes, which
is shorter than one Oral assembly (38 minutes on c3d-standard-16). Five
automatic relaunches of the Oral prep (`20261216t034022z` to
`20261216t053038z-e066-oral-prep`) finished no step and cost about $0.47. The
prep moved to the cpu VM as **t2d-standard-16 Spot** (job
`20261216t060547z-e066-oral-prep`): another capacity pool, 16 full cores
instead of 8 cores with two threads each, at $0.41/h against $0.18/h.

### Scope and budget (2026-12-16, before any NC run on real assemblies)

- **Spend.** About $3.5 before the two prep jobs, about $0.8 of it lost to
  reclaims and the VM move. The preps add about $4.8: Oral on T2D about $3.4,
  because T2D costs about 2.5 times C3D per assembly (50 against 38–41 minutes,
  at $0.41 against $0.18 an hour), and marine on c3d-highmem-16 about $1.4. That
  is about $8.6 when both preps end.
- **The arms the rule needs, plus Oral's SemiBin2, add about $2.3** on C3D, so
  about $11 in all. The owner left the cap to me (2026-12-16). I set it at
  **$12**, for these arms only.
- **Kept.**
  - Oral: D043, exact, the calibrated linker at A = 2, 3, 5 and 8 without
    sample rules, A = 3 with them, and SemiBin2.
  - Marine: D043, exact, and the frozen A.
- **Dropped: SemiBin2 on marine.** It would cost $1.5–2: split depth over
  4.3 Gbp of contigs, and ten models. The rule does not use it. Oral's real
  assembly already tests whether v0's lead over SemiBin2 survives real contigs,
  and the next experiment, on a real cohort, runs SemiBin2 anyway.
- **Dropped: the co-assembly.** It would cost about $1.5–2.5 per site plus
  binning. It compares assembly strategies, not binners. Our protocol, like
  SemiBin2's, VAMB's and COMEBin's papers, is per-sample assembly with
  multi-sample binning. Yazhini et al. (2025) already compared co-assembly with
  per-sample assembly on CAMI II. It comes back only if the pooled pass is kept
  and a comparison with the standard workaround is needed.
- **Order, all on C3D, one job after another** (the cheapest per vCPU):
  1. Marine's D043 and exact pass, as soon as marine's prep ends. They do not
     depend on A.
  2. Oral's arms (c3d-standard-16), then freeze A.
  3. Marine's tolerant pass.
  4. Oral's SemiBin2 last, since nothing waits for it.
- **Subsets from here on (owner, 2026-12-16).** Prove a point on the smallest
  subset that can show it before paying for full sites. E066 keeps full sites
  for two reasons:
  - the assemblies are already made;
  - the pooled pass links across samples, so a subset of samples would
    understate its gain.

### Diagnosis on the full sites (jobs `20261216t080634z-e066-marine-prep`, `20261216t060547z-e066-oral-prep`)

`ava` and `diag` on all ten samples of each site (`diagnose-<site>.json` in the
bucket under `runs/E066/<site>/`):

| | Oral, 10 samples | Marine, 10 samples |
| --- | ---: | ---: |
| Contigs; bp | 1,247,322; 1.40 Gbp | 4,568,793; 4.10 Gbp |
| Labelled bp | 87.8% | 91.4% |
| Differences from the own gold-standard contig, per kb | 14.9 | 16.3 |
| Same-genome overlaps, contained; dovetail | 959,345; 610,783 | 5,689,868; 5,874,728 |
| … substitutions; indels per kb (contained) | 11.9; 0.05 | 13.6; 0.03 |
| … median divergence, contained / dovetail | 1.7% / 2.4% | 1.9% / 2.5% |
| … 90th percentile, contained / dovetail | 4.2% / 5.7% | 3.9% / 5.1% |
| … share without any difference, contained / dovetail | 1.7% / 5.4% | 0.9% / 3.4% |
| Other-genome overlaps: median divergence, contained / dovetail | 5.1% / 4.9% | 5.4% / 4.5% |
| AUC, divergence separating same from other genome (0.3, 1, 3 kb) | 0.81, 0.81, 0.80 | 0.82, 0.77, 0.79 |
| Exact linker: overlaps; links; pieces of several contigs | 817,912; 29,577; 27,810 | 906,237; 224,157; 205,458 |

**Reachable genome copies** (E065's definition), copies (genomes):

| Linking | Oral, of 862 copies | Marine, of 2,106 copies |
| --- | ---: | ---: |
| None (D043) | 205 (99) | 287 (77) |
| Exact (D045) | 209 (100) | 294 (80) |
| Oracle: every same-genome overlap | 499 (143) | 1,218 (153) |
| Perfect positional | — | 1,257 (166) |

- **The full sites confirm the subsets.** Exact linking reaches 4 and 7 more
  copies (1 and 3 genomes); the oracle reaches 290 and 924 more (43 and 73
  genomes). The gate passes on the full sites too.
- **Finding overlaps is not the problem.** On marine the oracle, which uses only
  the overlaps minimap2 found, reaches 97% of what perfect positional linking
  does (1,218 of 1,257 copies). What is lost is lost when deciding which overlaps
  to trust.
- **Errors do not repeat across samples** (observed over expected shared
  differences 0.61–0.65 by `diagnose.py`'s ratio, which overstates the
  expectation, as on the subsets).

### Where the arms run (2026-12-16, before any NC result)

- Marine's D043 run and exact pass: C3D (job `20261216t124058z-e066-marine-arms`,
  c3d-standard-16 in us-central1-f). A c3d-highmem-16 try
  (`20261216t113107z-e066-marine-arms`) was reclaimed after an hour, and the shape
  then had no Spot capacity in the zone. 64 GB is enough: v0 used 13 GB on marine.
- Oral's arms: the cpu VM as c2d-standard-16 (job
  `20261216t135256z-e066-oral-arms`), in parallel instead of after marine's. Per
  vCPU, C3D Spot is about half the price of C2D, N2D, E2 or T2D (billing catalog,
  2026-12-16: $0.0074 against $0.013–0.017 per vCPU-hour), so this costs about $0.5
  more and saves about 3 hours.

### Oral's arms: A is frozen at 8 (job `20261216t135256z-e066-oral-arms`)

Pooled passes on D043's logged bins (`pass66.py`), c2d-standard-16. Calibration on
Oral's ten samples: 51,556 containments, 0.9% exact, q10 = 0.99% (q25 1.9%,
median 3.5%), so ε = A × 0.99%.

| Arm | ε | NC | MQ | Purity | Assigned | Pass (s) | Pieces | New pooled versions; replacing | Run id |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| D043, no pass | — | 60 | 79 | 0.8349 | 0.457 | — | — | — | `20261216T135518Z-f5a127` |
| Exact (D045) | 0 | 60 | 80 | 0.8354 | 0.460 | 2,776 | 669,437 | 4; 6 | `20261216T145727Z-3c22c9` |
| A = 2 | 2.0% | 61 | 82 | 0.8505 | 0.537 | 1,565 | 515,980 | 129; 14 | `20261216T160527Z-38ff76` |
| A = 3 | 3.0% | 63 | 92 | 0.8529 | 0.576 | 1,303 | 446,787 | 157; 30 | `20261216T151932Z-bb33c5` |
| A = 5 | 4.9% | 70 | 102 | 0.8542 | 0.620 | 1,142 | 373,939 | 187; 41 | `20261216T153858Z-f494e1` |
| **A = 8** | 7.9% | **73** | 113 | 0.8484 | 0.637 | 1,057 | 329,273 | 200; 44 | `20261216T162333Z-d9048a` |
| A = 3, sample rules | 3.0% | 60 | 93 | 0.8536 | 0.567 | 1,479 | 472,419 | 153; 17 | `20261216T164842Z-65ce23` |

- **A = 8 is frozen by the rule**: the most NC among arms whose purity is at
  least exact's minus 0.01 (all are). It is the edge of the grid, so a larger A
  might gain more on Oral. The rule fixed the grid beforehand, and marine is
  scored with A = 8.
- **Exact linking changes nothing on Oral's real contigs**: 60 NC, as D043. Its
  pass makes 4 new pooled versions (3.3 Mbp). At A = 8 it makes 200 (248 Mbp)
  and replaces 45 per-sample bins.
- **Tolerance raises purity** (0.835 → 0.848–0.854) as well as NC (+13) and the
  assigned fraction (0.46 → 0.64): pooled versions replace per-sample bins only
  when their marker quality is at least as good.
- **The variant matters**: with the sample rules A = 3 gives 60 NC, without them
  63.
- **Tolerance makes the pass faster**, not slower: longer pieces, fewer of them,
  so Leiden and recruitment do less (Leiden 1,515 s exact against 354 s at A = 8).
- *Marine's exact pass was still running after 3 hours* (Leiden on about 4.3
  million pieces), so marine's tolerant pass runs at the same time on the cpu VM
  (c2d-standard-16).

### Marine, scored once with A = 8 (jobs `20261216t124058z-e066-marine-arms`, `20261216t165820z-e066-marine-a8`)

Calibration on marine's ten samples: 33,623 containments, 0.7% exact, q10 = 0.73%
(q25 1.3%, median 2.2%), so ε = 5.8%.

| Arm | NC | MQ | Purity | Assigned | Time | Run id |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| D043, no pass | 55 | 77 | 0.9046 | 0.308 | run 4,114 s (c3d-standard-16) | `20261216T124255Z-54617f` |
| Exact (D045) | — | — | — | — | pass not finished after 4.4 h | — |
| **A = 8** | **88** | 113 | 0.9048 | 0.603 | pass 3,250 s (c2d-standard-16) | `20261216T175520Z-8e3913` |

- **+33 NC over D043, none lost**; real NC 55 → 77 (+22, none lost), sequenced
  NC 55 → 88, pooled NC 55 → 84. Purity is unchanged and the assigned fraction
  doubles.
- The pass read 823,208 pieces, made 612 new pooled versions (1.19 Gbp) and
  replaced 91 per-sample bins. Linking took 354 s with the calibration, Leiden
  1,949 s.
- **Exact linking's pass did not finish.** After 4.4 hours on c3d-standard-16 it
  was still in Leiden clustering of about 4.3 million pieces (three workers at
  100% for 2.4 hours), and the job's time budget stopped it. I did not rerun it.
  On Oral exact linking gave D043's bins genome for genome (0 won, 0 lost), and on
  marine the diagnosis gives it 7 more reachable copies (3 genomes) than none. So
  D043 stands in for it on marine. Even if exact linking won all three, A = 8
  would lead by 30.

### The product reproduces the arm (job `20261216t180911z-e066-oral-src8`)

`src/binner/link.py` now holds the tolerant linker (the variant without sample
rules) and its calibration, behind the config key `pooled_tolerance`. Run with
`pooled_tolerance: 8` on Oral's D043 bins (`pass66.py`'s `exact` stand-in plus
the key, so only the product's code links), it gives **bins byte-identical to
E066-a8's**: 73 NC, ε = 7.9%, 329,273 pieces, 200 new pooled versions
(run `20261216T182808Z-4a88ff`, 1,007 s on c2d-standard-16).

### SemiBin2 on Oral's real assembly (job `20261216t182535z-e066-oral-semibin2`)

Multi-sample, split-contig depth (E047's protocol), c3d-standard-16, 14,817 s wall
(10 per-sample models of about 50 minutes; the harness ran 2 at a time, and the last
4 were started side by side by hand on the VM, which memory allowed: 23.5 GB load
peak, about 10 GB steady per training).

| Arm | NC | NC ≥ 2 kb | MQ | Purity | Assigned | Real NC | Run id |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| SemiBin2 | 41 | 52 | 73 | 0.8415 | 0.428 | 41 | `20261216T223434Z-2b970d` |
| SemiBin2, pre-reclustering | 41 | 52 | 73 | 0.8415 | 0.428 | — | `20261216T223440Z-4dc345` |
| D043 | 60 | 74 | 79 | 0.8349 | 0.457 | 59 | `20261216T135518Z-f5a127` |
| A = 8 (the new default) | 73 | 81 | 113 | 0.8484 | 0.637 | 66 | `20261216T162333Z-d9048a` |

- **v0's lead over SemiBin2 survives real contigs and grows with the tolerant pass:**
  73 against 41 NC (+78%); D043 alone 60 (+46%; on the gold standard 244 against
  156, +56%). Against D043, SemiBin2 wins 1 genome and loses 20 (gains66).
- Reclustering split no bin here: every pre-reclustering bin maps to one final bin,
  and the final file adds only small bins the evaluator's floor drops, so both rows
  score the same.

## Verdict: keep (D046, 2026-12-17)

The calibrated tolerant linker (A = 8, own-sample contigs only voting, links across
samples only) against exact linking, condition by condition:

| Condition (written 2026-12-15) | Result | |
| --- | --- | --- |
| ≥ +10 NC on the two real sites together | Oral 60 → 73 (+13), marine 55 → 88 (+33): **+46** | met |
| No real site loses more than 2 | won 13 / lost 0 (Oral), 33 / 0 (marine) | met |
| Purity falls by at most 0.01 | Oral 0.8354 → 0.8484, marine 0.9046 → 0.9048 | met |
| Real NC does not fall | Oral 59 → 66, marine 55 → 77 | met |
| Gold-standard suite ≥ 739, no site −2, purity −0.005 at most | calibration 0 on every site, so the bins are D045's: **742** | met by construction |
| Marine's tolerant pass ≤ 1.5 × the exact pass's time | 3,250 s against exact unfinished after 16,025 s (Oral, same machine: 1,057 s against 2,776 s) | met |

Marine's exact arm did not finish; D043 stands in for it (on Oral exact = D043 genome
for genome; on marine the diagnosis gives exact 3 reachable genomes more than none).
Even if exact had won all three, the tolerant linker would lead by 30.

**D045 on real assemblies (the reported rule):** exact linking gains 0 NC on Oral's real
assembly and reaches 4 and 7 more genome copies than none on the two sites. D045's +147
on the suite is a property of error-free gold-standard contigs.

**Beside the rule:**
- *SemiBin2 on Oral's real assembly:* 41 NC against v0's 73 (D043 alone 60). The lead
  over SemiBin2 grows on real contigs: +78% against +56% on the gold standard.
- *Runtime on Oral's real assembly, depth precomputed:* v0 (D043) about 15 minutes
  (909 s; Leiden 427 s) plus the tolerant pass 18 minutes (1,057 s), on
  c2d-standard-16, against SemiBin2's 4.1 hours (14,817 s) on c3d-standard-16. On
  marine v0 takes about 67 minutes plus the pass 54 minutes.
- *Assembly bounds everything.* Under no linking only 205 of Oral's 862 genome copies
  (99 genomes) and 287 of marine's 2,106 (77) are reachable from contigs of at least
  1 kb; oracle linking would make 499 and 1,218 reachable (143 and 153 genomes).

**Limits.**
- A = 8 is the edge of the grid; a larger A might gain more on Oral.
- Marine is a holdout for the binning result, not for the linker's design: its truth
  shaped the diagnosis and the grid's upper end.
- CAMI II's reads are noisier than modern Illumina data (3.2% of bases wrong). The
  tolerance is calibrated per run, so cleaner data get a smaller one; if 10% or more
  of cross-sample containments are exact, it falls back to exact linking, which is safe
  but may forgo gains where low-coverage contigs still carry errors. Untested.
- Truth on real assemblies comes from aligning contigs to the gold standard: 12–13% of
  Oral's bp and 9% of marine's are chimeric, ambiguous or unaligned and count against
  purity.
- Dropped from the plan, with reasons above: SemiBin2 on marine and a real
  co-assembly.

**Cost:** about $11 of Spot time against the $12 cap (the owner left the cap to Claude
on 2026-12-16): assemblies and labels about $8.6, of which about $0.8 was lost to
reclaims and the move to T2D; arms, calibration and SemiBin2 about $2.4.

**Next.** The real-assembly tier joins the decision suite (D046). The next upgrade is
chosen in docs/plan.md's M3 target 11, from a loss diagnosis on Oral's real assembly
under the new default.
