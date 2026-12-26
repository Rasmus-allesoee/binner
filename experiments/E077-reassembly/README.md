# E077 — Reassembling near-miss bins from their own reads

Status: running (2026-12-25) · Branch: `exp/E077-reassembly`
Datasets: `prjna820119-megahit` (the real cohort, CheckM2), `cami2-oral-megahit` (truth; purity
guard, D051); for the final check, new people from the cohort (a new card) and new seeds

## Question

The default (D055) gives the real cohort 323–325 NC and Oral real 70–75; the taxonomy mode
(D060) 334 and 79. Recruiting existing contigs cannot be made strain-safe without labels (E076),
and cleaning has no evidence (E074, E075). Assembly is the stage no experiment has touched on
real data: most of the cohort's missing DNA is not in any labelled contig of at least 500 bp
(E076), and on CAMI II's real assemblies most genomes are lost there (E066). Does reassembling
a near-miss bin from its reads recover genomes, and can we build it into the binner?

## Where genomes are lost now (before the bar)

The default's seed-8 cohort run (`20261224T204607Z-f07d36`, CheckM2), bins per class:

| Class (CheckM2) | All 8 samples | Probe samples D10, D20, D24 |
| --- | ---: | ---: |
| NC (> 90%, < 5%) | 323 | 127 |
| > 90%, 5–10% ("dirty") | 36 | 15 |
| 85–90%, < 5% | 46 | 16 |
| 70–85%, < 5% | 43 | 10 |
| other MQ / below MQ | 86 / 226 | 40 / 89 |

- **Near-miss bins (125 in the cohort)** are the room. E076 measured the incomplete ones: median
  CheckM2 completeness 85.6%, about 444 kb missing per bin. Of that, own-species unbinned contigs
  of at least 1 kb hold 148 kb, contigs of 500–999 bp 73 kb, other bins 36 kb. About 190 kb is
  not in any labelled contig of at least 500 bp: in pieces MEGAHIT left shorter, or never
  assembled. Recruiting contigs can reach only the first part (ceiling 343 NC, E076). Reassembly
  targets the rest: genes broken at contig ends, short gaps between contigs, and the bin's
  contaminants, which a single-genome assembler at the bin's coverage tends to drop.
- **Oral real (truth):** 288 of 405 genomes with a copy of at least 200 kb lose it at assembly
  (E076). CAMI II's reads differ from their genomes at 3.2% (E066).

## Research audit (2026-12-25)

- **Bin reassembly is a standard refinement step.** MetaWRAP's `reassemble_bins` maps reads to
  each bin, gathers the pairs with a mate on the bin (strict: at most 2 mismatches, permissive: at
  most 5), reassembles each set with SPAdes (`--careful`), and keeps the best version of each bin.
  MetaflowX (NAR 2025) reports that its reassembly module raises MAG completeness by 5.6% and
  lowers contamination by 53% on average. BASALT (Nat Commun 2024) adds restrained
  overlap–layout–consensus gap filling with reassembly. MAGmax (2025) pools the bins of one
  genome cluster across samples and reassembles them, producing one MAG per cluster. None of them
  reports a benchmark on CheckM2-scored real cohorts against the same bins.
- **Beyond binners.**
  - *Gap closing in genome finishing:* IMAGE (2010) and PRICE (2013) close gaps by mapping reads
    to contig ends and reassembling them iteratively.
  - *Targeted assembly from bait sequences:* Kollector (2017) recruits reads that share k-mers
    with a bait (transcripts) and assembles them.
  - *Reference-guided metagenome assembly:* MetaCompass (2020) recruits reads to related
    reference genomes.
  - *Here,* the cohort's own NC bins are references no database holds: a same-species bin from
    another person can bait the reads of regions an incomplete bin lacks.
- **Strains across people.** Different people carry different strains (E070: the pooled pass adds
  nothing across people). So the final bin is built only from its own sample's reads; another
  person's bin is at most bait (the owner's suggestion).

## Shortlist

| Candidate | Stage | Targets (cohort) |
| --- | --- | --- |
| **RS / RP: own-read reassembly**, MetaWRAP-style, strict and permissive; pairs with a mate on the bin | assembly | 125 near-miss bins: broken genes, short gaps, contaminants |
| **RB: own reads plus bait**: also the pairs that map to the same species' best bin in another sample (skani), unless the sample already puts them in another bin; a coverage filter on the new contigs | assembly + completion | incomplete bins with a same-species bin elsewhere (59 of 86 by Metabuli species, E076) |
| **Iterative gap closing** (IMAGE/PRICE): RP repeated on its own output | assembly | longer gaps; only if RP shows room |
| **Fragment views** (`encoder_fragments`, E076): MQ and Q rose in every probe run | representation | a small gain to confirm on new seeds and people; can stack with a winner |
| ~~A light reference for T-rec in the default~~ | | dropped: a user with a reference runs the full taxonomy mode (the owner) |

## The bar for the ceiling probe (written 2026-12-25, before any check)

**Probe.** One self-stopping C3D Spot job.
- *Cohort:* the default's seed-8 bins of the probe samples D10, D20 and D24 (127 NC, MQ 208,
  Q 161.51 by CheckM2): all 65 near-miss bins and 24 NC bins as harm controls (8 per sample,
  seeded). Near-miss means CheckM2 > 70% complete and < 10% contaminated, not NC: 15 are > 90% at
  5–10%, 26 are 70–90% at < 5%, and 24 are 70–90% at 5–10% (`targets-cohort.tsv`).
- *Oral real:* by truth, the 20 near-miss bins of S6 and S16 (> 70% complete, purity > 0.9, not
  NC) and 12 NC controls (`targets-oral.tsv`), as the purity guard.
- *Reads:* each sample's reads, mapped by strobealign to its own contigs. Mismatch cut-offs are
  MetaWRAP's above the run's noise floor: strict NM ≤ m + 2, permissive NM ≤ m + 5, with m the
  sample's median NM over primary alignments with MAPQ ≥ 20 (m ≈ 0 on NovaSeq, which gives
  MetaWRAP's 2 and 5; CAMI II's reads need more).
- *Versions per bin:* O (original), RS, RP, RB with and without its coverage filter (SPAdes
  `--careful`), and RP with MEGAHIT for speed. Contigs ≥ 1 kb.
- *Scoring:* CheckM2 1.1.0 on every version. On Oral real, truth too: new contigs labelled
  against the sample's gold-standard contigs (E066's rules). Completeness is the covered fraction
  of the majority genome's gold-standard contigs; purity is bp-weighted, with unknown bp counted
  against it. Originals are scored the same way.

**The product's choice** (truth-free, CheckM2-free): per bin, the version with the best DAS Tool
score by our own 107-marker panel, as the binner's selection does. Bins whose original wins stay
unchanged. **The ceiling:** per bin, the best version by CheckM2 (an oracle by the scorer; it
inflates, E074, so it is reported, never decisive).

**A candidate clears the bar if**, on the cohort's three probe samples,
1. the product's choice gives ≥ +4 NC over 127, with MQ and Q not lower. That is E076's +10 for
   eight samples, scaled to three; a product gain of half the ceiling would still be E076-sized;
2. on Oral real's two samples (truth), real NC is not lower, and the bp-weighted purity of the
   chosen versions over all probed bins is at least the originals' − 0.005;
3. on Oral real, the bins the choice changes do not lose truth completeness on average. This
   checks that the CheckM2 gain is real, not CheckM2 inflation.

Then a build on a branch, a truth-free Mac or VM gate on all eight samples, and a VM rule written
before its runs (below). If no version clears the bar, diagnose why (coverage, read sets, the
choice, the assembler) and change the approach before any other candidate.

## Iteration log (each change written before its run)

1. **Ceiling probe** (`vm-e077.sh`, `reasm77.py`; tests in `test_reasm77.py`): RS, RP, RB, RBc
   and RPM on the probe bins (definitions in `reasm77.py`'s docstring). RB's reference is the
   highest-ANI bin of another sample that our markers rate NC, with skani ANI ≥ 95 and ≥ 50% of
   the target aligned. A bait pair is dropped when the sample's own mapping already puts a mate in
   another bin at an NM no higher than on the reference. One C3D Spot job (c3d-standard-16, the
   region's C3D quota being 24 vCPUs; 150 GB disk): about 330 SPAdes assemblies (eight at a time,
   two threads each) and five read mappings, estimated 5.5–6.5 hours, about $1.5.

2. **Assemblers changed before any result** (2026-12-25, after timing only). MetaWRAP's SPAdes
   `--careful` spent more than 12 minutes per bin in read correction with two threads (job
   `20261225t211646z-e077-probe2`, stopped): about five hours for one sample, too slow for the
   probe and for a product stage. The probe now assembles RP, RB and RBc with MEGAHIT (default
   settings) and adds RPs, SPAdes `--only-assembler` on RP's pairs of near-miss bins. RS is
   counted, not assembled. The bar is unchanged.

3. **A within-bin redundancy purge, RD** (written 2026-12-26, after the cohort probe's CheckM2
   scores showed reassembly's gain is mostly lower contamination at the same bin size, before any
   RD run). Diploid genome assembly removes haplotigs, redundant copies of one region, with
   alignment (Purge Haplotigs, purge_dups); MEGAHIT keeps strain variants of a region as
   separate contigs, and a bin holding both duplicates its genes. Rule, fixed here: within each
   per-sample bin, contigs in order of length (longest first); a contig is dropped if at least
   80% of its length is covered by minimap2 (`-x asm10`) alignments of at least 95% identity to
   longer contigs of the bin that are kept. Seconds per run, no reads. Measured on the Mac:
   `checkm2-counts` (E074) on all eight cohort samples (contigs of at least 1 kb carry the
   counts; both arms are scored alike), the held-out five apart, and Oral real by truth through
   `binbench eval`. It enters the build only if it gives at least two thirds of RPs's cohort
   effect on the same bins at a fraction of the time; otherwise it is reported and dropped.

4. **Rebuilt bins keep the original's uncovered short contigs, RPs+** (written 2026-12-26 after
   Oral real's probe, before its run). Oral real's probe met two of the bar's three Oral lines
   (truth NC 11 against 9, purity 0.9654 against 0.9637). The third, by the product's choice, was
   a mean truth-completeness change of −0.0009 on the 13 changed bins: a loss, if a tiny one, so
   the bar is not cleared. Diagnosis on S6: the originals hold 4–14% of their bp in 500–999 bp
   contigs (recruited from 500 bp), and dropping them costs 3–8 points of true coverage. The
   rebuilt contigs beat the originals' contigs of at least 1 kb in every changed bin. Change,
   fixed here: a rebuilt version also keeps the original's contigs shorter than 1 kb that are
   not covered by it (at least 50% of their length aligned at 95% identity or more, minimap2
   `-x asm10`). RPs+ replaces RPs in the product's choice; the bar is the same, all lines, on the
   same probe bins (cohort by CheckM2 on the VM, Oral real by truth).

## Results

### Iteration 1: the ceiling probe, cohort (job `20261225t214910z-e077-probe3`, CheckM2)

D10, D20 and D24 of the default's seed-8 run: 65 near-miss bins and 24 NC controls (`sum77.py`;
non-probed bins keep the run's CheckM2). RPs exists for near-miss bins only; RP, RB and RBc for
all probed bins.

| Policy | NC | MQ | Q | Bins changed |
| --- | ---: | ---: | ---: | ---: |
| The originals (CheckM2 rerun on the same files) | 127 | 208 | 161.51 | 0 |
| **The product's choice, O or RPs by our markers** | **141** | 208 | 166.26 | 54 |
| Always RPs | 145 | 208 | 167.01 | 65 |
| Always RP (MEGAHIT) | 138 | 207 | 165.92 | 89 |
| Always RBc / RB (bait) | 137 / 132 | 204 / 196 | 160.82 / 154.24 | 59 |
| Our markers among all versions | 143 | 205 | 164.89 | 68 |
| CheckM2 oracle (inflated, not decisive) | 154 | 208 | 169.31 | 75 |

- **The cohort line holds by a wide margin:** +14 NC against the bar's +4, MQ equal, Q +2.9%.
  Per sample +4, +5 and +5. No NC control was lost by any own-read version.
- **What changes:** on the 65 near-miss bins RPs lowers CheckM2 contamination from 5.36 to 3.82
  on average (median −1.26) and raises completeness from 87.67 to 88.41, at the same size
  (median bp ratio 0.993) with 1.4 times the contig N50. Gains come at every coverage, 7.5x to
  130x. Most near-miss bins are low-coverage and fragmented (N50 2–10 kb).
- **Not short-contig removal:** the versions keep contigs of at least 1 kb, while the originals
  hold contigs from 500 bp. The originals without their short contigs (`checkm2-counts`) make 1
  of the 65 near-miss bins NC (contamination 5.36 → 4.86); RPs makes 18.
- **SPAdes beats MEGAHIT** on the same reads (+18 against +11 on the near-miss bins). Bait adds
  contamination and loses MQ, even with the coverage filter: another person's bin recruits reads
  of other genomes.
- **Speed:** RPs took 40 s per bin (median, four threads; at most 26 minutes for a 5.6-million-
  pair bin). Our markers cannot tell near-miss from NC bins (our completeness of CheckM2's
  near-miss bins: median 76.6; of NC bins 95.3, with wide overlap), so a product would reassemble
  every bin our markers rate at least 50% complete: 566 of the cohort's 760 bins, 1.56 Gbp,
  including 181 of its 182 near-miss bins.

### Iteration 1, Oral real (same job, truth; S6 and S16, 20 near-miss bins and 12 controls)

| Policy | Truth NC | CheckM2 NC | Purity | Changed | Mean truth-completeness change, changed bins |
| --- | ---: | ---: | ---: | ---: | ---: |
| The originals | 9 | 7 | 0.9637 | 0 | |
| **The product's choice, O or RPs** | **11** | 9 | 0.9654 | 13 | **−0.0009** |
| Always RPs | 11 | 9 | 0.9658 | 14 | −0.0000 |
| Always RP (MEGAHIT) | 7 | 9 | 0.9654 | 31 | −0.0604 |
| Our markers among all versions | 10 | 10 | 0.9648 | 21 | −0.0039 |

Truth NC and purity rise, and CheckM2 agrees in direction (7 → 9), so the cohort's CheckM2 gain
is not inflation. The third Oral line asks that the changed bins not lose truth completeness on
average. They lose 0.0009, so the bar is not cleared as written. On S6 the loss sits in the
originals' 500–999 bp contigs, which the rebuilt versions drop (iteration 4). MEGAHIT
reassembly loses 6 points of completeness on CAMI II's noisy reads. SPAdes without read
correction loses none on average.

### Iteration 4: RPs+, the original's uncovered short contigs kept (cohort CheckM2 job `20261226t012405z-e077-cm2plus`; Oral by truth on the Mac)

`plus77.py`: of the short contigs' bp, 68% (cohort) and 70% (Oral) is not covered by RPs and is
kept.

| Product's choice | Cohort NC | MQ | Q | Oral truth NC | Oral purity | Oral mean completeness change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| The originals | 127 | 208 | 161.51 | 9 | 0.9637 | |
| O or RPs | 141 | 208 | 166.26 | 11 | 0.9658 | −0.0000 (with the N50 tie-break) |
| **O or RPs+** | **139** | 208 | 165.65 | **11** | 0.9653 | **+0.0090** |

**RPs+ clears every line of the bar:** cohort +12 NC (bar +4), MQ equal, Q +2.6%; Oral real NC
11 against 9, purity +0.0016, the changed bins gain truth completeness. The short contigs cost
the cohort 2 NC against RPs (they carry contamination CheckM2 sees) and remove Oral real's
completeness loss. The build carries them (`binner.reassemble.uncovered`). Per cohort sample:
+4, +4, +4 (D10, D20, D24).

### Iteration 3: the within-bin redundancy purge (RD), dropped

`rd77.py` on all 760 cohort bins: 9 contigs (2.3 kb of 1.70 Gbp) are redundant by the rule, in
8 bins, in 112 seconds. MEGAHIT does not leave redundant copies inside bins, so reassembly's lower
contamination is not haplotig removal; the likely mechanism is genes rejoined across contig
breaks (fragments that CheckM2 counts twice, or misses). RD is dropped; not scored further.

## The build and the validation rule (written 2026-12-26, before any validation run)

**Build** (`exp/E077-reassembly`, commit 30a4cbd): `binner.reassemble` behind `reassemble: own`
(off by default). After the finished binning, each bin's part in one sample whose marker
completeness is at least 50% (`reassemble_min_completeness`) is rebuilt:
1. The sample's reads are mapped by strobealign to its own contigs.
2. Pairs with a mate on the bin at NM ≤ noise floor + 5 are thinned to at most 100x
   (`reassemble_max_coverage`).
3. SPAdes `--only-assembler` assembles them (one thread per job, as many jobs as threads),
   keeping contigs of at least 1 kb, plus the original's uncovered contigs under 1 kb
   (iteration 4).
4. The rebuilt version replaces the original when our markers' DAS Tool score (then N50) is
   higher.

The probe's rules otherwise (RPs and the product's choice). Two changes from the probe, untested
until this validation: the units are chosen by our markers, not CheckM2, and reads are capped at
100x. `binbench` scores rebuilt contigs: CheckM2 reads them, and truth labels them against the
gold-standard contigs (E066's rules) without changing genome sizes, completeness capped at 1.

**Runs** (`vm-e077v.sh`, C3D Spot): `configs/e077-reasm-s20.yaml`, the default with seed 20
(encoder members 20 and 21; no earlier run used them) and `reassemble: own`, on three datasets:
- the cohort (`prjna820119-megahit`, eight samples);
- the six new people (`prjna820119-megahit-n6`, never used before);
- Oral real (`cami2-oral-megahit`, truth).

Each run's `bins-assembled.tsv` (the same run before reassembly) is scored as its paired default.

**Keep for recovery, into the default, if all of these hold:**
1. *Cohort:* NC gain at least +10 over all eight samples, and at least +6 on the five held-out
   samples (D25, D3, D30, D7, D9); MQ and Q not lower.
2. *New people:* NC gain at least +6; MQ and Q not lower.
3. *Oral real (truth):* bp-weighted purity at least the paired default's − 0.01, and NC at least
   the paired default's − 2.
4. *Speed:* on the cohort the stage takes at most as long as the rest of the run, so it at most
   doubles it (10% margin).

**Other outcomes:**
- *Keep for quality:* NC not lower on the cohort (all and held-out) or on the new people, MQ +10
  or Q +1% on both, and line 3.
- *Modify:* lines 1–3 hold but line 4 fails. The stage stays an option (`reassemble: own`), with
  its time reported.
- *Drop or modify:* anything else, by what fails.

The probe's timing (138 thread-seconds per 100k pairs with four-thread jobs) predicts 100–200
minutes of assembly for the cohort's 566 units, against 123 minutes for the rest of the run.
Line 4 may therefore fail; it stays as written, and a failure there makes speed the next
iteration.

The thresholds: the probe gave +14 on three samples (11%). The held-out samples hold 196 NC, so
half that effect would be about +10. +6 is twice the seed spread (2–3), so luck alone should not
reach it.

### Speed rounds (written 2026-12-26 at 11:00 UTC, before any validation result was read)

The validation runs show the stage is slower than the probe predicted: on the cohort the
reassembly took about seven hours on the per-sample pool (one largest bin of the last sample
ran alone on one of 16 cores for over an hour), against about two hours for the rest. Line 4
will almost surely fail as run. The speed work gets at most two rounds; any round that costs
more than a few NC of the validated gain is dropped.

- *Pool (result-identical, commit cdab331):* one largest-first pool over every sample's bins,
  so the run has one tail instead of one per sample. The new people's run (relaunched as job
  `20261226t103146z-e077-valnew3` after the first attempt, `…-valnew2`, could not finish before
  its VM's hard stop) uses it and records each bin's SPAdes time (commit 2a5c8be).
- *Round 1, skip rule:* a target whose "before" score by our markers is at least 96% complete
  and at most 2% contaminated is not reassembled (on the probe: 105 of 566 units, none of the
  18 new NC bins). Each unit's read selection has its own seed and SPAdes runs one job per
  unit, so skipping a unit is exactly "it keeps its original contigs": `sim77.py` computes the
  variant from a validation run and its pair (CheckM2 rows per bin; Oral by truth), with no new
  run. Its time is the run's time less the skipped units' assembly (their recorded seconds, or
  their share of pairs where not recorded).
- *Round 2, only if round 1 still misses line 4:* a lower read cap or fewer SPAdes k-mer
  rounds. These change every assembly, so a round-2 variant needs its own runs; it is
  written here before they start.
- If the recovery lines hold but no round passes line 4, the stage ships as the option
  (`reassemble: own`, "modify"), with its time and gain reported.

### Speed round 2's probe (written 2026-12-26 at 15:20 UTC, before it runs; the cohort and its pair were read, the new people and Oral real were not)

*Why now.* The cohort passed lines 1–3's first part (NC 315 → 347) and failed line 4 by 3.4×
(stage 413 min, rest 123 min). Round 1 alone cannot close that: the skip rule covers 23% of
the pairs, and the NC gains come from every starting-quality band (none of the cohort's bands
holds both few pairs and no gains), so no target filter is 3× faster. The pool (cdab331)
removes the per-sample tails, but on C3D the stage is CPU-bound (CPU 67–95% busy, disk
pressure about 8%), so a faster disk is not the lever. SPAdes spends about equal time in each
of its four k-mer rounds (Oral real's logs: K21, K33, K55 each 700–1,050 s on 0.76 M pairs),
so fewer rounds is the one lever large enough.

*Probe (`kprobe77.py`, a C3D Spot job after Oral real's job).* The cohort run's bins before
reassembly (seed 20) on the three dev samples D10, D20 and D24 (218 targets, 56 M pairs; not
the five held-out samples), through the product's own stage code, so each target gets the
product's reads; each target's reads go through every config, one thread each, on the job
disk as in the product:

| Config | k-mer rounds | Read cap |
| --- | --- | --- |
| A, the product | SPAdes' own (21, 33, 55, 77) | 100× |
| B | 21, 77 | 100× |
| D | 21, 77 | 50× |

Each config gets the product's choice (our markers before and after) and its bins are scored by
CheckM2 (`binbench eval`, labels `E077-kprobe-<X>-s20`). The probe's A must reproduce the
product's choices (the script checks it).

*Rule.* A config passes if, against the probe's A on these samples: NC ≥ A − 2, Q ≥ 99% of
A's Q, and its summed SPAdes time ≤ 60% of A's. The fastest passing config, with round 1's skip
rule, is projected onto the cohort (per-target seconds fitted on the probe, linear in pairs,
scheduled largest-first on 16 workers, plus the cohort's measured mapping and marker times). If
the projection is at most 1.1 × the rest of the run (135 min), that config goes to a round-2
validation (the cohort, the new people and Oral real with seed 20 against the same pairs, lines
1–3, and line 4 measured for real), which needs the owner's OK beyond the approved budget. If no
config passes, or the projection misses, round 2 ends and the stage ships as the option.
