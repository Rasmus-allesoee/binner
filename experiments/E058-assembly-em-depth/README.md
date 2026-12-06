# E058 — Per-assembly EM depth for composition twins

Status: running (2026-12-06) · Verdict: —
Branch: none until a depth variant wins (it would change how depth is made) · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

## Question

Does EM depth, with a read's tied placements competing only inside each
sample's assembly, add NC genomes to v0's reference-free headline (D032,
564 NC) on the three multi-split dev sites?

Why now (M3 target 3, D036):
- **Correct depth is the lever.** E057's oracle depth gains 41 NC and 71 of
  the 167 missed twin pairs, and it raises every site's kNN same-genome
  share.
- **EM over the concatenation failed, and the cause is known.** Most reads
  tie between copies of one sequence in different sample assemblies. EM
  treats those copies as competitors and scatters each genome's contigs
  (−20 NC beside the card's depth, −85 replacing it).
- **Per-assembly EM removes that cause.** Each assembly receives the read's
  full bases, as if the sample's reads were mapped to that assembly alone,
  and EM splits them only among that assembly's placements. On
  Gastrointestinal it separated 10 of 19 missed twin pairs (card 1, oracle
  17), raised the kNN share (0.846 → 0.860), and gave +1 NC in v0 (169;
  oracle 182).
- **Oral decides.** It holds 106 of the 167 twin pairs, and its twins share
  fewer 31-mers (82%) than Gastrointestinal's (99.5%), so EM has more
  evidence there.

## Plan

Written before any E058 run (2026-12-06). It needs no new mapping: E057
saved each sample's equivalence classes (`binner/runs/E057/<site>/aemb/`).

### The depth

**asm-em**, as `assembly_em.py` (E057) defines it:
- A class's placements are grouped by the assembly of their contigs.
- Each group receives the class's full bases.
- Inside a group, a placement's share is proportional to
  sqrt(θ(c1) · θ(c2)), where θ is the contig's abundance (bases per bp).
- EM starts from the even split, and runs up to 1,000 iterations or until
  the bases moved in an iteration fall below 10⁻⁶ of all bases.

Since it often stops at the cap, the cap is part of the method. It stays at
1,000, as on Gastrointestinal.

### Step 1: a fast EM, checked (Mac)

`assembly_em.py` took 147–1,285 s per Gastrointestinal sample in numpy, and
Oral's classes are about 5× larger. A small Rust program here (`asm-em/`)
reads a classes file and the contigs and writes, per contig, the plain 1/n
depth, asm-split and asm-em.
- *Rust, standalone:* it needs only two pure-Rust crates (flate2 with its
  Rust backend, and rayon), not a strobealign rebuild.
- *Checks:*
  - on all ten Gastrointestinal samples, asm-split and asm-em equal
    `assembly_em.py`'s tables within 10⁻⁶ × (1 + value), with the same
    iteration counts;
  - on every site, the plain column reproduces the card's depth table
    (E057's `depth_tables.py` check).

### Step 2: depths and diagnostics on the exact inputs (Mac)

The Skin and Oral classes come from the bucket (5.4 GB). asm-em is computed
for all 30 samples. E057's `depth_diagnostics.py` then measures, on each
site, the card's depth, asm-em, and the two side by side (card + asm-em):
- missed twin pairs at r ≥ 2;
- the kNN same-genome share (v0's features, k = 10).

**Gate for the VM job** (the owner's E057 lesson: test the exact input
structure before spending VM time). The job runs if at least one variant
(asm-em, or card + asm-em) passes both:
- it separates more missed twin pairs (r ≥ 2) over the three sites than
  the card's 38;
- it lowers no site's kNN same-genome share (all contigs) by more than
  0.005.

If neither passes, E058 drops without the job. If one passes, both run:
they cost little, and the runs test the gate.

Calibration: E057's EM would have failed this gate (18 twin pairs; Oral's
kNN −0.018 beside, −0.19 replacing), and its v0 runs (about 2 VM-hours)
would have been saved. The oracle passes (130 pairs, kNN up everywhere).

### Step 3: v0 runs (one Spot VM job)

`binbench run` with `configs/default.yaml` and `--depth`:
- *replace* (label `E058-asm-em`): asm-em alone, ten columns;
- *beside* (`E058-asm-em-beside`): the card's columns, then asm-em's (20
  columns, the same block weight; E057's plain + EM).

The depth tables are made on the Mac and uploaded to
`binner/runs/E058/<site>/`. The VM builds nothing.

**Decision rule** (E057's thresholds). H3 is the NC gain on all contigs,
summed over the three dev sites, over D032's 564, for the better of replace
and beside.
- **Keep:** H3 ≥ 11 (2%), and no site loses more than 3 NC.
  - asm-em becomes a dataset input, made by the harness's preparation.
  - v0's default changes only by AGENTS.md's promotion rule.
  - The note then plans the product's truth-free depth step.
- **Change:** 1 ≤ H3 < 11, or a site loses 4 or more.
- **Drop:** H3 ≤ 0, or the gate fails.

*Secondary* (reported, never decisive): NC at ≥ 2 kb, MQ, purity, assigned
bp, twin pairs gained and pairs lost (E057's `results.py`), runtime. A
diagnostic, also not decisive: on Gastrointestinal, asm-em run to
convergence (up to 20,000 iterations), to see what the cap does.

**Cost** (Spot n2-standard-32 at $0.93/hour; E057's v0 runs took 5–6 min
on Gastrointestinal, 14–15 on Skin and 19–25 on Oral):
- two variants on three sites: about 1.5 hours of runs, plus about 15
  minutes of setup;
- **about 1.75 hours, $1.70; capped at 3 hours ($2.80);** a 100 GB
  pd-balanced job disk, deleted after the job;
- the Mac's download of 5.4 GB from the bucket: about $0.65 of egress.

## Results

### Step 1: the fast EM matches `assembly_em.py` (Mac)

`asm-em/` (Rust, flate2 and rayon; built with `pixi exec -s rust -- cargo
build --release`):
- *Its structure:* no read pair is placed across two assemblies (checked in
  every sample), and each assembly's contigs are one block of the
  reference. So each assembly is one parallel task on its own slice of
  contigs, and the result does not depend on the thread count.
- *Gastrointestinal, all ten samples* (`tables.py --compare`,
  `tables-cami2-gastrointestinal.json`):
  - asm-em equals E057's table within 2.7 × 10⁻⁸ (relative); 2 of 5.2
    million printed values differ in the last digit;
  - asm-split equals it within 3.2 × 10⁻⁷ (3 values);
  - the iteration counts are identical (1,000 in nine samples, 911 in S11).
- *Speed:* 9–62 s of EM per Gastrointestinal sample on the Mac's 8 threads,
  against 147–1,285 s in numpy, about 20× faster.
- *The card:* on every site, the plain column reproduces the card's depth
  (at most 7 values per sample differ in the last printed digit).

### Step 2: depths and diagnostics; the gate passes (Mac)

**The depths** (`depths.sh`, `tables.py`; `tables-<site>.json`):

| | GI | Skin | Oral |
| --- | --- | --- | --- |
| placements in EM groups per sample (millions) | 1.8–11.6 | 19.5–40.7 | 15.8–28.8 |
| EM iterations | 1,000 (cap) in 9 of 10; 911 | 81–478 | 97–226 |
| EM seconds per sample | 9–62 | 10–92 | 14–151 |
| contigs moved by > 0.1 in log(1 + depth) from the card's | 23–36% | 23–32% | 22–37% |

Skin and Oral converge well before the cap, so there the cap does not shape
the result. Gastrointestinal's twins are the most nearly identical, and its
EM stops at the cap with 1.3–3.0 × 10⁻⁶ of all bases still moving per
iteration. All 30 samples took about 40 minutes of wall time on the Mac,
tables included. numpy needed 2 hours of compute for Gastrointestinal's
ten alone.

**Diagnostics** (E057's `depth_diagnostics.py`, `depth-diagnostics-<site>.json`;
the card's numbers are E057's, which the GI rerun reproduces exactly):

| Depth | twin pairs r ≥ 2: GI / Skin / Oral (sum) | kNN same genome: GI / Skin / Oral | twin copies: GI / Skin / Oral |
| --- | --- | --- | --- |
| card | 1 / 7 / 30 (38) | 0.846 / 0.608 / 0.650 | 0.602 / 0.459 / 0.607 |
| asm-em | 10 / 7 / 32 (49) | 0.860 / 0.611 / 0.656 | 0.630 / 0.469 / 0.613 |
| card + asm-em | 10 / 6 / 34 (50) | 0.875 / 0.635 / 0.692 | 0.659 / 0.517 / 0.690 |
| *oracle (E057)* | *17 / 26 / 87 (130)* | *0.926 / 0.689 / 0.799* | *0.785 / 0.437 / 0.894* |

- **Gate: both variants pass.** asm-em separates 49 twin pairs and card +
  asm-em 50, against the card's 38, and neither lowers any site's kNN share.
  The VM job runs both.
- On Oral, asm-em alone barely moves the twins (32 pairs against 30; oracle
  87). E057's guess that Oral's less identical twins give EM more evidence
  does not hold at r ≥ 2.
- **Side by side, the two depths do more than either alone.** The kNN
  share rises by 0.029, 0.027 and 0.042, and the twins' copies by 0.06–0.08.
  A plausible reason: where the card and asm-em disagree, a contig's reads
  are shared with another assembly's sequence. That disagreement is
  consistent across a genome's contigs, so it is itself a feature. E057's
  EM beside the card did the opposite (Oral −0.018), and lost 14 NC there.

## Verdict and next
