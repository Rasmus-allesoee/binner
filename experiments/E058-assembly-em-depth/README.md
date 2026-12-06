# E058 — Per-assembly EM depth for composition twins

Status: done (2026-12-06) · Verdict: keep (D037): beside the card's depth, +16 NC (564 → 580)
Branch: none (no `src` change; the kept depth is a dataset input) · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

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

**Two diagnostics run while the VM job ran** (Mac; not decisive, and the
job was already fixed):
- *The cap is harmless.* With up to 20,000 iterations, Gastrointestinal's
  EM converges in 911–1,815 (`tables-cami2-gastrointestinal-converged.json`).
  Its diagnostics equal the capped run's to four decimals
  (`depth-diagnostics-cami2-gastrointestinal-converged.json`).
- *Where the beside gain comes from (ablation).* asm-split is the same
  per-assembly depth with no EM, the 1/n split inside each assembly
  (`beside.py`, `depth-diagnostics-<site>-ablation.json`; GI's asm-split from
  E057):

| Depth | twin pairs r ≥ 2: GI / Skin / Oral (sum) | kNN same genome: GI / Skin / Oral | twin copies: GI / Skin / Oral |
| --- | --- | --- | --- |
| card | 1 / 7 / 30 (38) | 0.846 / 0.608 / 0.650 | 0.602 / 0.459 / 0.607 |
| asm-split | 1 / 7 / 36 (44) | 0.851 / 0.616 / 0.665 | 0.564 / 0.460 / 0.608 |
| asm-em | 10 / 7 / 32 (49) | 0.860 / 0.611 / 0.656 | 0.630 / 0.469 / 0.613 |
| card + asm-split | 1 / 6 / 34 (41) | 0.862 / 0.629 / 0.681 | 0.623 / 0.493 / 0.648 |
| card + asm-em | 10 / 6 / 34 (50) | 0.875 / 0.635 / 0.692 | 0.659 / 0.517 / 0.690 |

  - Most of the beside gain needs no EM. card + asm-split already gains
    0.016, 0.021 and 0.030 in kNN share. The card spreads a read over
    every assembly's copy, while asm-split gives each assembly the whole
    read. So their ratio says, per sample, in how many assemblies a
    sequence occurs. That is a property of the genome, the same across its
    contigs.
  - EM adds 0.006–0.012 on top, and on Gastrointestinal it is the only
    source of the separated twin pairs (10 against 1).
  - Alone, asm-split beats asm-em on Skin and Oral (kNN 0.616 against 0.611,
    0.665 against 0.656; Oral twin pairs 36 against 32). There, EM inside an
    assembly helps only beside the card.

### Step 3: v0 runs; beside the card's depth gains on every site (Spot VM)

**The job** (`20261206t115442z-e058`, commit `c959652`, Spot
n2-standard-32, 100 GB pd-balanced, no preemption). It ran 2 h 8 min
(11:56–14:04 UTC), about $2.00 of credits, and stopped itself. The waiter
deleted the job disk. The six runs were fetched and logged on the Mac
(`fetch.py`).

**NC on all contigs** (the rule's metric):

| Site | D032 | replace: asm-em | beside: card + asm-em |
| --- | ---: | ---: | ---: |
| Gastrointestinal | 168 | 169 (+1), `20261206T134836Z-9df189` | 175 (+7), `20261206T135630Z-96eba0` |
| Skin | 194 | 192 (−2), `20261206T130333Z-7a2813` | 198 (+4), `20261206T132519Z-a311b2` |
| Oral | 202 | 201 (−1), `20261206T115730Z-2f4ac6` | 207 (+5), `20261206T123118Z-145df8` |
| **Three sites** | **564** | **562 (−2)** | **580 (+16)** |

**H3 = +16** (beside), and no site loses: **keep** by the rule.

**Secondary** (E057's `results.py`, `results-<site>.json`; it rescored
every run with the harness's evaluator and reproduced every logged NC).
Pairs are genome–sample pairs recovered NC, gained or lost against D032;
twins are those among D032's missed twin pairs.

| Site, depth | NC ≥ 2 kb | MQ | purity | assigned | pairs gained (twins) | pairs lost | binner s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GI, D032 | 177 | 201 | 0.9827 | 0.8126 | | | 317 |
| GI, replace | 179 | 202 | 0.9759 | 0.8299 | 22 (4) | 18 | 441 |
| GI, beside | 183 | 205 | 0.9850 | 0.8258 | 23 (4) | 11 | 440 |
| Skin, D032 | 220 | 258 | 0.9579 | 0.5792 | | | 862 |
| Skin, replace | 215 | 249 | 0.9575 | 0.5825 | 17 (0) | 14 | 1,253 |
| Skin, beside | 224 | 267 | 0.9607 | 0.5898 | 21 (2) | 12 | 1,339 |
| Oral, D032 | 234 | 261 | 0.9608 | 0.4649 | | | 1,258 |
| Oral, replace | 234 | 267 | 0.9522 | 0.4842 | 35 (9) | 21 | 1,950 |
| Oral, beside | 240 | 277 | 0.9586 | 0.4900 | 37 (9) | 12 | 1,853 |

- **Beside wins on every headline-adjacent metric.** Over the three sites:
  NC at ≥ 2 kb 647 against 631 (+16), MQ 749 against 720, assigned bp up
  on every site, purity up on GI and Skin and slightly down on Oral
  (0.9586 against 0.9608). Replacing loses purity on every site and loses
  more pairs (53 against 35).
- **The gain is mostly not twins.** Beside gains 81 pairs: 32 "in pool, not
  selected", 21 contaminated, 15 twins, 6 short-contig, 6 long-contig, 1
  mid-contig. It recovers 15 of D032's 167 missed twin pairs; the oracle
  recovered 71. So the better depth mainly sharpens the graph for every
  genome, as the kNN share predicted, and the twins stay mostly unsolved.
  On GI, 10 twin pairs separate at r ≥ 2 in the diagnostics, but v0
  recovers 4.
- **The gate predicted the ranking.** kNN gains of 0.027–0.042 per site
  (beside) came with +4 to +7 NC; gains of 0.003–0.014 (replace) came with
  −2 to +1.
- **Runtime:** both variants took 35–60% longer than D032's runs, mostly in
  Leiden, including replace, whose input has the card's shape. E057's VM
  runs on Oral also varied (1,159–1,520 s), so this is probably the
  machine, but it was not checked. Peak memory is unchanged (11.5 GB on
  Oral).

## Verdict and next

**Keep (D037).** Per-assembly EM depth beside the card's depth gives
580 NC on the three multi-split dev sites against D032's 564, and every
site gains. Replacing the card's depth does not help (−2). What carries
the gain is the pair of depths: the card's depth spreads a read over every
assembly's copy, while the per-assembly depth gives each assembly the
whole read, so their ratio is a genome-level copy-count signal. EM inside
each assembly adds a little on top, and it is the only source of GI's
separated twins.

**What changes now.**
- The three multi-split dev cards name the kept table
  (`files.depth_card_asm_em`, sha256 and provenance in the notes). It is
  M3's working depth on these sites: the next experiments there pass it with
  `--depth` and compare with this note's beside runs (580 NC).
- `configs/default.yaml` and the cards' `depth` do not change. The MAM
  targets keep their depth: one assembly has no cross-assembly ties, so the
  copy-count signal does not exist there.

**How the depth enters the product: a truth-free depth step.** The owner
does not want users to build a patched strobealign, and our effort should
go to the binner. So the plan is a `binner depth` step that reads stock
mapper output:
1. *Input:* stock strobealign's SAM with secondary alignments (`-N`),
   streamed per sample from the mapping to the concatenation; no BAM is
   kept. `binner depth` keeps each read pair's placements with the best
   alignment score (`AS`), groups them by assembly (the contig-name
   separator), and writes per sample the card's 1/n column and the
   per-assembly EM column.
2. *EM in `src/binner`:* the per-assembly loop from `asm-em`, in numpy with
   segment sums (`np.add.reduceat`) or numba; one assembly per task as
   here. The Rust tool stays the reference implementation for the check.
3. *Check on the exact inputs first* (the owner's E057 lesson): one GI
   sample mapped with stock strobealign on the Mac or a small VM, compared
   with E057's classes for that sample. How many classes agree, and how far
   apart are the depths? Strobealign caps the sites it tries (`-M`, 20 by
   default) and the secondary alignments it prints (`-N`), so the check
   must show how often a class has more ties than that.
4. *Ties by alignment score come with it.* `--aemb` ties placements by
   chain score, without base-level alignment. SAM ties by alignment score,
   which counts mismatches, so a read from one strain should tie less
   often with its twin. That is the first step toward the oracle, and the
   check measures it: twin pairs and kNN share, then v0 if it differs.
5. *Then* all 30 dev samples and the two test sites in M3's milestone job.
   The headline uses the new depth only if this step makes it there
   (D037).

**Other steps toward the oracle's +41 NC** (we reach +16):
- *Bin-informed EM:* after a first binning, let each bin's contigs share
  one abundance in the EM, then bin again. It uses the classes already
  saved and runs on the Mac. It is binner work, not mapping.
- *A non-redundant pan-assembly:* deduplicate the concatenation's copies
  so that they stop competing. It needs new mapping and changes the
  reference; it is the most upstream of the three.
- *Not run:* the per-assembly 1/n split beside the card in v0 (the no-EM
  ablation). The diagnostics say it carries most of the kNN gain. It
  matters only if the depth step must drop EM, and EM is cheap.

**Next experiment (recommended): E059, a learned representation.** The
owner wants deep learning soon, and GPU work needs the credits that expire
on 2027-01-12, while the depth step and bin-informed EM can run on the
Mac. Remaining losses on the working depth are short contigs, contaminated
candidates and twins (only 15 of 167 twin pairs recovered). E044 found
dl_binner's embedding no better than raw features on contigs ≥ 2.5 kb, so
E059 is measured first: where do raw features' neighbours fail, what does
a supervised ceiling give there, and only then a self-supervised encoder on
a Spot GPU, under M2's kNN rule and then NC against 580. The prompt is in
STATE.md.

## Errors and costs

- **Costs:** the VM job about $2.00 (Spot n2-standard-32 for 2.1 h, 100 GB
  pd-balanced for the same time); the Mac's downloads about $0.70 (Skin's
  and Oral's classes, 5.4 GB; the run folders, 0.35 GB). The Rust EM saved
  the hours of numpy compute that Skin and Oral would have needed.
- **The first Rust EM was slow.** A per-contig gather (random reads), then
  a chunked scatter with eight full-size buffers, were both slower than one
  task per assembly on its own contiguous slice, which is also exact and
  deterministic.
- **Two waiters were wrong and stopped.** The first diagnostics waiter
  grepped "differs", which `tables.py` prints in a field name
  (`plain_differs_in_last_digit`), so it would have aborted falsely. The
  ablation waiter's `pgrep -f` matched its own command line. Both were
  replaced by waits on a file or a process id.
- bioRxiv refused automated reading (403) for SCGBinner's preprint; it is
  cited from its search abstract only.
