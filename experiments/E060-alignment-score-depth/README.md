# E060 — A truth-free depth step from stock strobealign: ties by alignment score

Status: running · Verdict: —
Branch: `exp/E060-alignment-score-depth` · Datasets: `cami2-gastrointestinal`, `cami2-skin`, `cami2-oral` (multi-split, dev)

## Question

Can `binner depth`, reading stock strobealign 0.20's SAM output, make the
working depth's two columns per sample (the card's 1/n split and the
per-assembly EM, D037) without the patched mapper? And do ties by alignment
score separate strains better than `--aemb`'s ties by seed-chain score?

Why now:
- **The headline needs it (D037).** E058's per-assembly EM depth gave +16 NC
  (564 → 580), but its equivalence classes came from E057's patched
  strobealign. M3's milestone headline may use that depth only if a
  truth-free step that users can run with stock tools makes it.
- **The errors are strains (E059, D038).** 70–86% of raw features' wrong
  kNN neighbours are another strain of the same species, and only depth can
  separate strains.
- **Ties by alignment score could help.** `--aemb` ties a read's placements
  by seed-chain score, with no base-level alignment. A read that differs
  from one strain by a SNP that no seed covers still ties with it. The
  alignment score counts every mismatch.

## Before the plan: the input structure on a slice (Mac, 2026-12-08)

The first 1M read pairs of Gastrointestinal sample S0 (`scratch/E060/sub/`;
0.3 GB from the bucket's mirror) were mapped to the site's ten-assembly
concatenation (1,978 Mbp, 520,419 contigs) twice on the Mac (8 threads):
- with E057's patched strobealign, `--aemb --aemb-classes` (the classes
  behind E058's depth);
- with stock strobealign 0.20.0, `-p -U -N -1 --st 1.0` (every secondary
  pair placement whose score equals the best; `-M` caps the pair
  placements tried), at `-M 20` (the default) and `-M 100`.

`sam_classes.py` (a slow Python reference) turned each SAM into classes of
the same format, and E058's Rust `asm-em` made the three depths from each.
Truth (contig → genome) was used only to count genomes per tie set.

| | `--aemb` (chain-score ties) | SAM, `-M 20` | SAM, `-M 100` |
| --- | ---: | ---: | ---: |
| mapping time (s, 8 threads) | 84 | 152 | 391 |
| SAM records | | 20.8 M | 39.9 M |
| templates at the cap (exactly `-M` tied pairs) | | 23.8% | 0.14% |
| mean placements per tie set (by bases) | 12.6 | | 20.0 |
| bases placed once | 17.0% | 10.7% | 10.7% |
| distinct genomes per tie set (truth; mean by bases) | 5.75 | 5.35 | 10.18 |
| assemblies per tie set | 5.47 | 5.26 | 6.00 |
| aemb's bases in classes that SAM reproduces exactly | | | 85.5% |

What this says:
- **The default cap binds badly.** At `-M 20`, a quarter of the read pairs
  stop at 20 tied placements. Ties are large: 21% of pairs tie at more than
  50 placements and 0.5% at more than 80. `-M 100` is the smallest cap that
  covers them; it maps 4.7× slower than `--aemb`.
- **Ties by alignment score are coarser, not finer.** A read ties across
  10.2 genomes on average, against 5.75 with chain scores, and across
  slightly more assemblies. A probable reason: a reference seed (randstrobe)
  near a read's end can link to a syncmer beyond the read, in the copy's
  flank. Copies with different flanks then get different chain scores for
  the same read, so `--aemb` drops some identical copies arbitrarily. The
  alignment score sees only the read.
- So the hypothesis that alignment scores break strain ties does not hold
  at the tie level. What remains open is the depth: per-assembly EM gets more
  complete tie sets, while the 1/n column spreads reads over more strains.
  Only full depth tables can tell, as E057–E058 showed.

## Research (2026-12-08)

- **strobealign 0.20.0 is still the newest release** (2026-11-06). Its source
  sets the limits of a stock route:
  - map-only (`-x`, PAF) writes one placement per read, so ties need SAM;
  - in SAM mode a pair's placements are tried in order of seed-chain score
    and the search stops after `-M` tried pairs. `--st 1.0` keeps only
    placements whose pair score (both mates' AS plus an insert-size term)
    equals the best. `-N -1` removes the separate cap on secondaries;
  - secondary records carry no SEQ, so their lines are short.
- **Alignment against chain ties, as others measured it.** In strobealign
  issue 430 (2024), VAMB's author compared `--aemb`, minimap2 and
  strobealign's full alignment for binning and found no difference in
  accuracy. VAMB now recommends `--aemb`. The AEMB paper (Pan et al.,
  bioRxiv 2025.07.30.667338) also reports binning results similar to
  Bowtie2 and BWA at 88–96% less runtime. Both kept one placement per read
  in alignment mode, not every tie, but they make a large gain from ties by
  alignment score unlikely.
- **No binner we found builds depth from all tied placements.** VAMB
  recommends `--aemb`'s 1/n split and SemiBin2 accepts it; the others take
  BAM-based depth (MetaBAT2's script, CoverM). Per-assembly EM over ties
  (E058) is still ours alone.
- **A relevant benchmark** (Yazhini et al., *Briefings in Bioinformatics*
  2025, bbaf617, read through Europe PMC): on CAMI2, deep-learning binners
  beat MetaBAT2 by little, but on real datasets (human and neonatal gut,
  soil; CheckM2) by much, and the contrastive ones (COMEBin, SemiBin2) led.
  Post-binning reassembly improved low-coverage bins. This bears on D038
  (real data is a trigger to revisit deep learning), not on E060's rule.

## Plan

Written before any VM job and any v0 run (2026-12-08).

### The candidate: `binner depth` in `src/binner`

A stock mapping streams into `binner depth classes`, per sample, with no
BAM kept:

    strobealign -t T -p -U -N -1 --st 1.0 -M 100 concat.fa reads.fq.gz \
      | binner depth classes --out S0.classes.tsv.gz

- *Classes* (the slice's definition, `sam_classes.py`): a template's
  records are consecutive; unmapped and supplementary records are ignored;
  a placement is a mate-1 record with the mate-2 record it names (RNEXT,
  PNEXT), or a mate whose partner is unmapped. Its score is the sum of its
  mates' AS; the template keeps the best-scoring placements. If they all
  hold both mates in one assembly (the name's prefix before the separator),
  the template is one pair class; otherwise each mate becomes a single-read
  class, as `--aemb` does for unpaired reads. Bases are read lengths. The
  output is E057's classes format (gzipped TSV), plus a JSON of statistics
  (cap hits, split templates).
- *Parsing speed:* about 670 million SAM records per Gastrointestinal
  sample. The SAM is parsed in chunks by compiled numba code (a new
  dependency); the Python reference parses 0.15 M records/s, far too slow.
- `binner depth table --contigs C --classes S0.classes.tsv.gz ...` writes
  the D037 layout: the 1/n column per sample, then the per-assembly EM
  column per sample. The EM is E058's (sqrt(θ1·θ2) weights inside each
  assembly's tie group, start at the per-assembly 1/n split, at most 1,000
  iterations, tolerance 10⁻⁶ of all bases), in numba, one assembly per
  parallel task.
- *Checks before any VM time* (Mac): `binner depth classes` equals
  `sam_classes.py` on the slice's SAM (every class and its bases), and
  `binner depth table` equals the Rust `asm-em` on the same classes within
  10⁻⁶ × (1 + value), with the same iteration counts. Unit tests cover the
  parser's cases (pairs, unpaired mates, ties, cross-assembly pairs,
  supplementary and unmapped records, chunk boundaries).

### Job 1: Gastrointestinal (Spot VM), then the gate (Mac)

One Spot n2-standard-32 job (commit on the branch):
- each of the ten samples' reads stream from the bucket's mirror into stock
  strobealign 0.20.0 (`-t 16 -p -U -N -1 --st 1.0 -M 100 -r 150`, the
  card's read length) and `binner depth classes`, two samples at a time;
  classes and statistics go to `binner/runs/E060/cami2-gastrointestinal/`;
- `binner depth table` makes the site's table;
- *timing slices for job 2:* the first 1M pairs of one Skin and one Oral
  sample, at `-M 100` and `-M 200`: mapping seconds and cap hits.

**Depth variants** (built on the Mac from the job's classes):
- `sam`: SAM's 1/n column + SAM's per-assembly EM (20 columns). This is the
  product candidate: one stock mapping.
- `card+sam-em`: the card's columns + SAM's per-assembly EM. It needs a
  second, fast `--aemb` mapping in the product.
- The reference is the working depth `card+asm-em` (E058's beside, 580 NC).

**Gate** (Mac, written now; E058's gate plus a v0 run, because the tie
structure changed this much). A variant passes on Gastrointestinal if both
hold against the working depth:
- the kNN same-genome share (E057's `depth_diagnostics.py`, v0 features,
  all contigs; working depth 0.875) falls by at most 0.005;
- v0's NC (`binbench run`, logged, on the Mac; working depth 175) falls by
  at most 3.

Also reported, never decisive: twin pairs separated at r ≥ 2 (working depth
10 of 19), E059's normalised kNN share and the strain share of wrong
neighbours (`diagnose.py`; working depth 0.877 and 86%), the comparison with
E057's classes per sample (classes agreeing, depth differences), and cap
hits. Job 2 runs only the variants that pass. If none passes, E060 drops
without job 2. v0 is deterministic across the Mac and the VM (E057), so the
Gastrointestinal runs count for the rule.

### Job 2: Skin and Oral (Spot VM)

The same mapping and tables for Skin's and Oral's ten samples each, then
`binbench run` with `configs/default.yaml` and `--depth` for each passing
variant on both sites, every run id logged. `-M` is 100 unless job 1's
slices show more than 1% of Skin's or Oral's pairs at the cap; then 200.

*Revised 2026-12-08, after job 1's slices and before any Skin or Oral
depth or run:* `-M` is 200 for both. "At the cap" understates truncation,
because strobealign stops after `-M` *tried* pair placements, not `-M`
tied ones, so a truncated tie set usually ends below the cap. On Skin's
slice, 0.42% of pairs sit exactly at 100 when mapped at `-M 100`, but
mapped at `-M 200`, 6.6% have more than 100 tied placements. The rule's
purpose was to keep truncation under 1%; `-M 200` does that (0.03% at
the cap on Skin, none on Oral). Gastrointestinal stays at `-M 100`: its
ties are smaller, and 0.12–0.14% of its pairs reach the cap.

### Decision rule

NC on all contigs, summed over the three dev sites, for the better passing
variant:
- **H3 = NC − 580** (E057/E058's rule, against E058's beside runs):
  - *keep* (ties by alignment score separate strains better): H3 ≥ +11, and
    no site loses more than 3 NC against E058. The variant becomes the
    working depth.
  - *change:* 1 ≤ H3 ≤ 10, or a site loses 4 or more.
  - *drop:* H3 ≤ 0.
- **The product's depth step** (D037), decided apart from H3, because the
  milestone needs a stock-tool step whatever H3 says: `binner depth`
  qualifies if the variant gives at least 575 NC (D032's 564 + 11, E058's
  own keep rule) and no site falls more than 3 below D032 (GI 168, Skin 194,
  Oral 202). Then the branch merges, and M3's milestone job makes the test
  sites' depth with it. If it fails, `binner depth` stays on the branch, and
  the headline keeps the card's depth (D037).

*Secondary* (reported, never decisive): NC at ≥ 2 kb, MQ, purity, assigned
bp, pairs gained and lost (E057's `results.py`), runtime, mapping cost per
sample.

**Revised 2026-12-08 (evening): two sites, Gastrointestinal and Oral.**
Written after job 2 was stopped and before any v0 run on Oral or Skin.
Gastrointestinal's runs were already known (175 and 176 NC).
- *Why Skin was dropped.* The owner stopped job 2 after Oral's ten
  samples and two of Skin's (S1, S13) were mapped. Skin would cost 3–4
  more VM hours, about $3.50: it is the slowest site for this route
  (2,374–2,680 s of mapping per sample, against 951–1,522 s on Oral). It
  would most likely show what Gastrointestinal shows. The gate already
  found no strain separation there: the strain share of wrong neighbours
  stays at 86%, and the twin pairs separated stay at 10 of 19. Skin also
  has the largest tie sets (6.6% of its slice's pairs hold more than 100
  tied placements), where ties by alignment score are coarsest. The job is
  resumable from the bucket, which holds Skin's S1 and S13.
- *When Skin comes back.* If the better variant reaches *keep* below, Skin
  is proposed to the owner (not run unasked), because making a depth the
  working depth needs the whole dev suite (AGENTS.md's promotion rule).
  Otherwise Skin is not run for E060.
- *H3₂ = NC(GI + Oral) − 382*, against E058's beside runs (175 + 207). The
  thresholds keep E057's definition, 2% of the baseline, rounded to the
  nearest NC:
  - *keep:* H3₂ ≥ +8, and neither site loses more than 3;
  - *change:* 1 ≤ H3₂ ≤ 7, or a site loses 4 or more;
  - *drop:* H3₂ ≤ 0.

  With Gastrointestinal at 0 and +1, keep needs Oral at 215 or more for
  `sam`, or 214 or more for `card+sam-em`.
- *The product's depth step:* `binner depth` qualifies if the better
  variant gives at least 377 NC on the two sites (D032's 168 + 202 =
  370, + 2%), and neither site falls more than 3 below D032 (GI 168, Oral
  202). With Gastrointestinal's results, Oral needs 202 for `sam`, or 201
  for `card+sam-em`. The limitation is recorded: Skin, the site where the
  route is slowest and the ties are largest, is not checked.

### Cost (Spot n2-standard-32 at $0.93/hour, as E058)

VM timings: `--aemb` took 99–193 s per Gastrointestinal sample and
330–375 s per Skin or Oral sample (E057, 16 threads, two samples at a
time). At the slice's 4.7× for `-M 100`:
- **Job 1:** about 60–70 minutes of mapping, plus setup, tables and slices:
  **about 1.5 hours, $1.40; capped at 3 hours.**
- **Job 2:** about 5–6 hours of mapping, plus two variants' v0 runs on two
  sites (about 1.2 hours): **about 7 hours, $6.50; capped at 10 hours.**
  The estimate is redone from job 1's slices before job 2, and the note
  records it.
- **Job 3 (added 2026-12-08, after job 2 was stopped):** Oral's two v0
  runs only, from Oral's table in the bucket (`vm-e060.sh rest 170
  sam,card+sam-em 200 cami2-oral`). E058's Oral beside run took 31 minutes
  of binner time, so with setup: **about 1.3 hours, $1.20; capped at 3
  hours.**
- Job disks: 200 GB pd-balanced (reads stream; only classes are written).
- The Mac's slice cost about $0.04 of egress.

## Results

### Step 1: `binner depth` matches both references (Mac)

`src/binner/depth.py` (numba; `binner depth sample`, `binner depth merge`),
14 unit tests in `tests/test_depth.py`:
- *Classes:* on the slice's SAM (39.9 million records), `binner depth
  sample` writes the same 226,102 classes with the same bases as
  `sam_classes.py`, byte for byte as a file. It parses 1.8 million records
  per second on the Mac (one thread), against 0.15 million for the
  Python reference.
- *EM:* on the same classes, its asm-split and asm-em columns equal the Rust
  `asm-em`'s printed values exactly (1,000 iterations, the same last change
  to 15 digits). The plain column differs in 2 of 520,419 values, in the
  last printed digit (summation order).
- The unit tests cover ties, lower-scoring secondaries, unmapped mates, pairs
  across assemblies, supplementary records, CIGAR-only lengths, chunk
  boundaries (1-byte chunks included), a tie resolved by abundance, thread
  independence, and the EM against a plain-Python implementation of E058's
  definition.
- *A new dependency:* numba 0.68 (with llvmlite); the lock file gains only
  those, so v0's environment is otherwise unchanged.
- The job (`vm-e060.sh`) and `variants.py` were run on the slice's files on
  the Mac first: the stream into `binner depth sample`, `binner depth
  merge`, and both variants' tables over all 520,419 contigs.

### Step 2: job 1 and the gate (Gastrointestinal)

*Job 1* (Spot n2-standard-32, commit `ce54d85`, 15:05–16:08 UTC, about
$1): all ten samples mapped at `-M 100` and turned into classes and depth
columns. Each sample took 239–906 s end to end, two at a time. Of the
mapped pairs, 0.03–0.14% reached the cap, and 0.06–0.13% of templates were
split across assemblies. The per-assembly EM ran its 1,000 iterations on
every sample, as E058's did. The timing slices (1M pairs, 32 threads) gave
Skin 63 s at `-M 100` and 89 s at `-M 200`, and Oral 32 s and 33 s. That
led to the `-M 200` revision above.

*Classes against E057's `--aemb` classes* (`compare_classes.py`, samples
S0 and S1; `compare-classes-cami2-gastrointestinal-S0-S1.json`):

| | S0 SAM | S0 `--aemb` | S1 SAM | S1 `--aemb` |
| --- | ---: | ---: | ---: | ---: |
| bases placed once | 10.7% | 17.0% | 4.7% | 9.8% |
| mean tie size (bp-weighted) | 20.0 | 12.6 | 15.2 | 9.9 |
| genomes per tie set | 10.2 | 5.8 | 7.4 | 4.3 |
| assemblies per tie set | 6.0 | 5.5 | 5.3 | 4.9 |
| bases in classes the other source has too | 77% | 94% | 83% | 95% |

Ties by alignment score are coarser than `--aemb`'s chain-score ties, as
the slice showed: twice as many genomes per tie set. The plain column moves
little against the card's: Pearson 0.98 on log(1 + depth) for contigs of
at least 1 kb, with 19–20% moved by more than 0.1. The per-assembly EM
column moves more against E058's: Pearson 0.77–0.80, with 30% moved.

*The gate* (Mac; E057's `depth_diagnostics.py` and this folder's
`diagnose_depth.py`; `depth-diagnostics-cami2-gastrointestinal.json`,
`diagnose-depth-cami2-gastrointestinal.json`):

| Depth | kNN same genome | twin pairs r ≥ 2 | E059 normalised share | lost classes | wrong neighbours | strain share of wrong | v0 NC | run id |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| card alone (`--aemb`) | | | 0.848 | 0.633 | 0.154 | 87.7% | | |
| working (card + E058's EM) | 0.8745 | 10 of 19 | 0.877 | 0.674 | 0.126 | 85.6% | 175 | `20261206T135630Z-96eba0` |
| `sam` | 0.8773 | 10 of 19 | 0.879 | 0.670 | 0.123 | 85.9% | 175 | `20261208T160347Z-6e755e` |
| `card+sam-em` | 0.8801 | 10 of 19 | 0.882 | 0.676 | 0.120 | 85.6% | 176 | `20261208T162727Z-e2f17a` |

**Both variants pass**: the kNN share rises (+0.003 and +0.006, where the
rule allowed a fall of 0.005), and v0's NC holds (175 and 176 against 175;
at least 172 was needed). Secondary measures, for the working depth, `sam`
and `card+sam-em` in that order:
- NC at ≥ 2 kb: 183, 184, 184;
- MQ: 205, 206, 206;
- bp-weighted purity: 0.985, 0.983, 0.983;
- assigned fraction: 0.826, 0.833, 0.828.

The working depth's run is E058's run on the VM. The two variants ran on
the Mac (v0 is deterministic across them, E057). `card+sam-em`'s run
records a dirty tree because this note was being edited; no code differed
from `c4e0174`.

*What the gate says about the hypothesis:* the strain share of wrong
neighbours does not fall. It stays at 86%, and the twin pairs separated
stay at 10 of 19. So ties by alignment score do not separate strains better
on Gastrointestinal. Both variants cut wrong neighbours a little (0.126 to
0.120–0.123), mostly among non-strain neighbours. That is a small gain in
the depth signal, not a strain mechanism. By the rule, job 2 still runs
both variants. H3 decides on all three sites, and job 2 also answers the
product question (D037): can one stock mapping replace the card's depth?

*Job 2's estimate, redone from the slices (before the job):* each sample
has 16.7 M pairs. At `-M 200`, Skin maps in about 25 minutes per sample
(4.1 hours for ten) and Oral in about 9 minutes (1.5 hours), with about
15% more for the pipe into `binner depth`, as on Gastrointestinal. The four
v0 runs take about 1.5 hours, and the two indexes and setup about 0.3
hours. **That is about 7.8 hours, about $7.30. The job's own budget is 585
minutes, and the VM's hard cap is 10 hours (at most $9.30).**

## Verdict and next

## Errors and costs
