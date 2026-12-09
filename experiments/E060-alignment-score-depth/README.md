# E060 — A truth-free depth step from stock strobealign: ties by alignment score

Status: done · Verdict: keep (D039); Skin confirmed it, and `sam` is the working depth on all three dev sites
Branch: `exp/E060-alignment-score-depth`, merged · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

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
- **Job 4 (added 2026-12-09, before any Skin run; the owner left the
  choice to us):** Skin's remaining eight samples at `-M 200`, the merged
  table, and one v0 run with `sam` (`vm-e060.sh rest 330 sam 200
  cami2-skin`). Mapping takes four rounds of two samples at about 47
  minutes, from S1's and S13's times. With setup, indexing and the v0 run
  (E058's Skin run took 22 minutes of binner time): **about 3.9 hours,
  $3.70; capped at 6 hours.**
  - *Rule, as written in the Verdict:* `sam` becomes the working depth on
    all three dev sites if Skin's NC falls no more than 3 below the working
    depth's 198 (that is, at least 195).
  - *Also reported:* the original three-site H3 = NC − 580 (keep ≥ +11,
    no site losing more than 3).
  - Only `sam` runs: it is the better variant and the product's layout.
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

### Step 3: Oral (job 2's mapping, job 3's v0 runs)

Job 2 mapped Oral's ten samples at `-M 200` (commit `43b1ad3`); the owner
stopped it during Skin's mapping. Job 3 (commit `cddc980`, 22:00–22:49
UTC, about $0.80) ran v0 with both variants from Oral's table in the
bucket. The tables were rebuilt on the Mac from the same inputs for the
diagnostics: their content is identical, though the gzip files differ in
their header's timestamp, and so in sha256.

| Depth | Oral NC | NC ≥ 2 kb | MQ | purity | assigned | NC pairs | run id |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| D032 (card) | 202 | 234 | 261 | 0.9608 | 0.4649 | 457 | `20261204T132329Z-b9b5db` |
| working (card + E058's EM) | 207 | 240 | 277 | 0.9586 | 0.4900 | 482 | `20261206T123118Z-145df8` |
| `sam` | **225** | **257** | 294 | 0.9588 | **0.5167** | **521** | `20261208T220303Z-915f6f` |
| `card+sam-em` | 220 | 254 | **298** | **0.9617** | 0.5153 | 511 | `20261208T222630Z-8cc1d2` |

*Pairs gained and lost against D032* (E057's `results.py`, which
rescored every run with the harness's evaluator and reproduced its logged
NC; `results-e060-<site>.json`). Pairs are NC genome–sample pairs; gains
are counted by D032's loss class:

| Site, depth | NC pairs | gained (twin, contaminated, in pool, short, mid, long) | lost | fragment-required NC |
| --- | ---: | --- | ---: | ---: |
| GI, D032 | 324 | | | 114 |
| GI, working | 336 | 23 (4, 4, 12, 1, 0, 2) | 11 | 118 |
| GI, `sam` | 342 | 31 (4, 8, 12, 2, 2, 3) | 13 | 123 |
| GI, `card+sam-em` | 338 | 27 (4, 6, 12, 1, 1, 3) | 13 | 123 |
| Oral, D032 | 457 | | | 150 |
| Oral, working | 482 | 37 (9, 14, 8, 2, 1, 3) | 12 | 156 |
| Oral, `sam` | 521 | **76 (24, 23, 11, 8, 4, 6)** | 12 | **181** |
| Oral, `card+sam-em` | 511 | 65 (19, 22, 10, 6, 2, 6) | 11 | 173 |

On Oral, `sam` recovers 24 of D032's missed twin pairs, against E058's
9, and loses no more pairs. E057's twin diagnostic agrees
(`depth-diagnostics-cami2-oral.json`; 106 missed twin pairs). The pairs
whose depth centres sit at least 2 (or 1) spreads apart rise from 34 (64)
with the working depth to 37 (75) with `sam` and 36 (77) with
`card+sam-em`. The kNN same-genome share of the twins' copies rises from
0.690 to 0.737. Its gain is spread over every class, and
fragment-required genomes gain most (156 to 181).

*What the depth does to v0's neighbours* (`diagnose_depth.py`; the
"other" column is wrong neighbours that are not another strain of the
same species):

| Site, depth | E059 normalised share | lost classes | strain neighbours | other wrong neighbours | strain share of wrong |
| --- | ---: | ---: | ---: | ---: | ---: |
| GI, working | 0.877 | 0.674 | 0.107 | 0.018 | 85.6% |
| GI, `sam` | 0.879 | 0.670 | 0.106 | 0.017 | 85.9% |
| GI, `card+sam-em` | 0.882 | 0.676 | 0.103 | 0.017 | 85.6% |
| Oral, card alone | 0.651 | 0.631 | 0.263 | 0.087 | 75.2% |
| Oral, working | 0.693 | 0.686 | 0.225 | 0.083 | 73.2% |
| Oral, `sam` | **0.731** | **0.743** | 0.204 | **0.066** | 75.6% |
| Oral, `card+sam-em` | 0.729 | 0.736 | **0.198** | 0.074 | 72.9% |

- **On Oral the SAM route lowers strain errors and the others.** Strain
  neighbours fall by 9–12% (0.225 to 0.198–0.204), the other wrong
  neighbours by 10–20%, and the lost classes' share rises by 0.05–0.06.
  Every length band gains (1–1.5 kb: 0.618 to 0.658; ≥ 50 kb: 0.909 to
  0.951).
- **The pre-registered measure missed it.** The gate asked whether the
  strain *share* of wrong neighbours falls. On Oral it rises for `sam`
  (73.2% to 75.6%), because the other errors fall even faster. Strain
  neighbours per contig, an absolute rate, is the measure that tracks
  the result.
- **Why Oral and not Gastrointestinal.** E057 measured how alike the
  missed twins are: Gastrointestinal's share a median 99.5% of their
  31-mers, Oral's 82%. Alignment scores count mismatches, so they break
  ties only where strains differ. On Gastrointestinal's near-identical
  twins there is little to break, which matches E057's expectation that
  "Oral decides".

*Classes on one Oral sample* (S6, `compare-classes-cami2-oral-S6.json`):

| S6 | SAM route | `--aemb` (E057) |
| --- | ---: | ---: |
| bases placed once | 3.8% | 19.3% |
| mean tie size (bp-weighted) | 17.9 | 10.3 |
| genomes per tie set | 5.4 | 2.9 |
| assemblies per tie set | 8.0 | 6.3 |
| bases in classes the other source has too | 76% | 84% |

Here too the alignment-score ties are coarser than the chain-score ties,
so the gain does not come from narrower ties. *A likely reason, not
tested:* a read's true source always ties for the best alignment score,
so the EM can share the read by abundance. Chain scores are blind to
mismatches, so `--aemb` places a read on one location more often, and
often on the wrong strain. E057 measured that kind of cross-mapping: in
samples where a twin is absent, its contigs carry about half of their
partner's coverage. The per-assembly EM converged on S6 in 302
iterations. The plain column moves more against the card's here than on
Gastrointestinal (Pearson 0.95 against 0.98).

### Step 4: Skin (job 4)

Job 4 (`20261208t235356z-e060-skin`, commit `9dce630`, Spot
n2-standard-32, 23:55–03:32 UTC) mapped Skin's other eight samples at
`-M 200`, merged the table with S1's and S13's from the bucket, and ran v0
once with `sam` (run `20261209T031447Z-1bf778`):

| Skin | NC | NC ≥ 2 kb | NC pairs | MQ | purity | assigned |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| D032 (card) | 194 | | | | | |
| working (D037, `20261206T132519Z-a311b2`) | 198 | 224 | 359 | 267 | 0.9607 | 0.590 |
| `sam` | **203** | 228 | 375 | 266 | 0.9617 | 0.609 |

- **The rule says replace:** 203 ≥ 195. `sam` becomes the working depth
  on all three dev sites.
- **Three sites:** 175 + 225 + 203 = **603 NC** against the working
  depth's 580: H3 = **+23** (keep ≥ +11), and no site loses. At ≥ 2 kb,
  669 against 647.
- Skin gains less than Oral (+5 against +18) but more pairs (+16):
  its genomes are recovered in more samples.

### Step 5: mapping speed, the stock SAM route against `--aemb`

Each sample is timed end to end: the reads stream from the bucket through
`rapidgzip` into strobealign, two samples at a time on n2-standard-32.
The SAM route runs strobealign on 15 threads, piped into `binner depth`.
The reference is E057's patched `--aemb` on 16 threads, which also wrote
its equivalence classes and ran its own EM over the concatenation. That
EM was dropped in E057 and the product would not run it, so the ratio is
also given without it (`scratch/E060/speed/`; the job logs of E057 and
E060):

| Site (`-M`) | Samples | SAM route per sample | `--aemb` per sample | Ratio | Ratio without E057's EM |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gastrointestinal (100) | 10 | 239–906 s | 110–211 s | 2.2–4.3× (median 3.4) | 2.5–5.5× (median 4.1) |
| Oral (200) | 10 | 1,057–1,673 s | 347–443 s | 3.0–3.8× (median 3.3) | 4.3–6.2× (median 5.1) |
| Skin (200) | 10 | 1,429–3,619 s | 260–453 s | 5.5–8.0× (median 7.3) | 8.8–13.4× (median 12.2) |

- **The cost is strobealign's.** `binner depth` adds 5–24% to the pipe:
  it parses about 1.8 million SAM records per second per thread and keeps
  up with the mapper. The mapper itself is slow here because it aligns
  every tied placement up to `-M` (base-level alignment, to report `AS`)
  and prints each as a SAM line. `--aemb` maps without base-level
  alignment and only counts.
- **The slowdown grows with the ties.** It is smallest on Gastrointestinal
  (`-M 100`, smaller tie sets) and largest on Skin, whose slice had 6.6%
  of its pairs with more than 100 tied placements.
- **What it costs per site** (wall clock on 32 vCPUs, ten samples): 53
  minutes for Gastrointestinal, 1 hour 51 minutes for Oral, and about 4.0
  hours for Skin (47 minutes for S1 and S13 in job 2, 3 hours 17 minutes
  for the other eight in job 4). E057's `--aemb`
  took about 15, 33 and 34 minutes. On real data with more samples, this
  is the depth step's dominant cost.
- *A faster route exists in principle:* E057's patch makes `--aemb` write
  its tie classes (chain-score ties, no alignment) at `--aemb`'s speed. If
  strobealign accepted it upstream, the product could get its classes from
  a stock release. Not pursued now (the owner's call, 2026-12-08).

## Verdict and next

**Keep (D039), on Gastrointestinal and Oral**, under the rule revised
before any Oral run:

| Depth | GI NC | Oral NC | Two sites | H3₂ | Site losses |
| --- | ---: | ---: | ---: | ---: | --- |
| D032 (card) | 168 | 202 | 370 | | |
| working (card + E058's EM) | 175 | 207 | 382 | 0 | |
| `sam` | 175 | 225 | **400** | **+18** | none |
| `card+sam-em` | 176 | 220 | 396 | +14 | none |

- **H3₂ = +18 for `sam`, the better variant: keep** (≥ +8, and no site
  loses). `card+sam-em` also keeps (+14).
- **The product's depth step qualifies:** 400 NC ≥ 377, and neither site
  falls below D032 (GI 175 ≥ 168, Oral 225 ≥ 202). `binner depth` merges
  into `main`, and M3's milestone job makes the test sites' depth with it
  (`sam` layout, `-M 200`).
- **The hypothesis holds where its precondition holds.** Ties by alignment
  score lower strain errors on Oral, whose twins differ (82% shared
  31-mers), and leave Gastrointestinal's near-identical twins (99.5%) as
  they were. The gate's ratio measure, the strain share of wrong
  neighbours, did not show it; strain neighbours per contig did.
- **Skin (added 2026-12-09, after job 4).** Skin gives 203 NC against 198,
  so `sam` is the working depth on all three dev sites: 603 NC, H3 = +23
  (Step 4). The paragraph below is kept as it was written before job 4.
- **Skin.** By the revised rule, a keep makes Skin the owner's decision,
  because replacing the working depth needs the whole dev suite. The
  reason given for dropping Skin was that it would likely show what
  Gastrointestinal shows. Oral now argues the other way: Skin's missed
  twins are the most distinct of the three sites (78% shared 31-mers,
  E057), so it is the site most likely to gain. Skin's remaining eight
  samples and one `sam` v0 run would take about 4 hours (about $4; S1 and
  S13 are mapped already; the job resumes from the bucket).
- **Speed.** The SAM route maps 3–8× slower than `--aemb` (Step 5), and
  that is the price of the gain. The alignment scores come only from
  aligning every tied placement, and the fast chain-score ties are
  E058's depth (207 on Oral). The upstream strobealign pull request the
  owner raised would make `--aemb`'s chain-score classes fast and stock,
  but would not give this depth.

**What changes now.**
- `src/binner/depth.py` and `binner depth` (`sample`, `merge`) join
  `main`, with numba as a dependency. The default config is unchanged.
- The working depth stays D037's (580 NC over three sites) until Skin is
  checked. Then `sam` replaces it if Skin loses no more than 3 NC against
  198, and the cards gain `files.depth_sam`. *Done 2026-12-09:* Skin gave 203, `sam`
  is the working depth (603 NC), and the three cards name
  `files.depth_sam`.
- Upstream depth work stops here for now (the owner, 2026-12-08).

**Next (recommended): E061, recover the genomes v0's pool already holds:
selection and candidate surgery** (plan.md, target 5). Under the working
depth, 143 of the 375 missed reachable genomes are already more than 90%
together in some candidate: 33 have an NC candidate that selection did not
take, and 110 have a candidate contaminated by a genome of different
composition. The baselines confirm the target (`next_targets.py`,
`next-targets.json`). SemiBin2 recovers 37 of v0's misses, 27 of them in
these two classes, and none of the short-contig or twin losses. VAMB and
MetaBAT2 show the same pattern. SemiBin2's own marker reclustering is worth
44–80 NC per site to it. The mechanisms (NC-aimed and global selection,
marker-seeded splits, recursive Leiden, purification) are cheap to test
offline on the logged pools.

## Errors and costs

- **Cloud cost:** about $8.50 of Spot n2-standard-32 time, all Free Trial
  credits (estimated at $0.93 per hour, not billed figures):
  - job 1 (Gastrointestinal mapping and timing slices): 1.0 hour, about
    $1;
  - job 2 (Oral and part of Skin), stopped by the owner after 3.6 hours:
    about $3.30;
  - job 3 (Oral's two v0 runs): 49 minutes, about $0.80;
  - job 4 (Skin's other eight samples and one v0 run): 3.6 hours, about
    $3.40 (estimated at 3.9 hours, $3.70).

  The Mac's downloads (a slice of reads, Oral's table and S6's classes)
  were under 1 GB.
- **Job 2 was stopped on purpose,** not preempted. Skin's S1 and S13 are
  in the bucket, and `vm-e060.sh` resumes from them.
- **`vm-e060.sh` fetched contigs only when it mapped a site.** A run from a
  table already in the bucket would have failed. This was fixed before job
  3, which also gained a site argument.
- **`variants.py` rewrites the `sam` table in place:** that variant is the
  SAM table itself. It is safe because the script reads both inputs fully
  before writing. The Mac's copy was checked against the bucket's.
- **The depth checksums in the run log differ between the Mac's and the
  VM's tables** because gzip writes a timestamp into each file's header.
  Their content is the same: the same script and the same two inputs.
- **E059's diagnostics need the repository root as working directory**
  (they read `configs/default.yaml`). `vamb_latent.py` failed once when run
  from its own folder.
- **The gate's ratio measure was the wrong one** (see Verdict): it is kept
  as pre-registered and reported beside the absolute rate.
- **The rule was revised twice, both times before the runs it governs:**
  `-M 200` for Skin and Oral (after the slices), and two sites (after job 2
  was stopped).
