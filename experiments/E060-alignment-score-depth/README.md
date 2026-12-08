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

## Verdict and next

## Errors and costs
