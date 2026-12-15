# E066 — The virtual co-assembly on real assemblies

Status: running (2026-12-15) · Verdict: —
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
