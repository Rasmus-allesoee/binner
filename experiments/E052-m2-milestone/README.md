# E052 — M2's first milestone run: v0 and tier 1 on the sealed test sites

Status: running (job launched 2026-12-03) · Verdict: —
Branch: none (no `src/` change) · Datasets: `cami2-airways`, `cami2-urogenital` (sealed test sets, multi-split)

## Question

v0 with `configs/default.yaml` (D030: split-and-cluster) leads tier 1 on
every dev dataset. On the multi-split dev sites it recovers 543 NC genomes on
all contigs against SemiBin2's 451, 611 against 491 at ≥ 2 kb, and 367
fragment-required genomes against 323 (E051). Every one of those numbers
comes from data we designed v0 on.

**Does the lead hold on sites v0 has never seen?** This run opens the two
sealed test sites, Airways and Urogenital, once, for v0 and for tier 1
(SemiBin2 from split-contig depth, VAMB, MetaBAT2). It fixes the reference
numbers every later milestone is compared with. It closes M2 (plan.md).

This run decides no design. M2's gate was met on dev data, so M2 closes
whatever the test numbers are, and M3 starts with E051's dev-side targets.
If v0 trails on the test sites, the cause is looked for on dev data only.
The test sites stay sealed, and nobody looks at their per-genome results.

## Plan

Written before any run (2026-12-03).

**The sites** (dataset cards; contig lengths counted on the Mac from
`contigs.fna.gz`, the binners' own input; no truth read):

| Site | Samples | Contigs | Contigs ≥ 1 kb (bp) | Largest / smallest sample ≥ 1 kb | Contigs ≥ 2 kb | Genomes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Airways | 10 | 4,148,884 | 512,978 (2.09 Gbp) | 96,570 / 15,363 | 187,685 | 828 |
| Urogenital | 9 | 457,433 | 131,290 (1.11 Gbp) | 39,267 / 180 | 57,762 | 254 |
| *Oral (dev), for scale* | 10 | 2,964,257 | 541,954 (2.40 Gbp) | 87,725 / 7,027 | | 799 |

- Airways' 4.1 million contigs are mostly under 1 kb. For v0, which bins
  contigs ≥ 1 kb, Airways is about the size of Oral and Urogenital about the
  size of Gastrointestinal.
- Two Urogenital samples are nearly closed assemblies: S22 has 180 contigs
  ≥ 1 kb (34 of them ≥ 100 kb), S6 has 362. v0 caps k at the sample's size
  minus one. SemiBin2's own benchmark binned the same nine samples.

**Runs**: one Spot VM job, `vm-e052.sh` (n2-standard-32, 300 GB
pd-balanced). Each scoring is a milestone access made on the VM from the
job's clean, pushed commit, with the reason "M2 first milestone run (E052):
v0 with configs/default.yaml (D030) and tier 1 … on the sealed test sites".

| Phase | Lane | What | Label |
| --- | --- | --- | --- |
| 1, alone | | `binbench run --config configs/default.yaml --threads 32`: Airways, then Urogenital | `E052-v0` |
| 2, side by side | 1 | `binbench baseline --tool semibin2` on Airways (split depth, five samples at a time, 32 threads), then `binbench eval` | `E052-semibin2` |
| | 2 | the same on Urogenital | `E052-semibin2` |
| | 3 | perfect bins (the truth file scored as bins) on both sites; then VAMB and MetaBAT2 (4 threads) on Airways, then Urogenital | `E052-oracle`, `E052-vamb`, `E052-metabat2` |

- v0 runs alone, so its runtime compares with E051's dev runs.
- The baselines run as in E047: the same tool versions, settings and
  pixi environments. Each tool's bins go to `binner/baselines/` before they
  are scored.
- E047 ran SemiBin2's sites one after another, which cost 2–3 hours. Here
  both SemiBin2 sites run at once.
- Perfect bins give each test site's ceiling, as for the dev sites
  (benchmarks.md). Their score uses truth only as the harness does when it
  scores, so it informs nothing about design.
- The job is safe to rerun after a preemption: parts already scored are
  skipped, and a baseline whose bins were uploaded is scored without
  running the tool again.
- **Accesses:** ten scorings, each logged in `results/test-ledger.jsonl`
  (v0, SemiBin2, VAMB, MetaBAT2 and the ceiling on each site). Nothing
  else reads either site's truth.

**Reported** for each site and method, and summed over the two sites (the
harness's aggregate metrics only, no per-genome analysis):
- NC on all contigs (headline) and at ≥ 2 kb, against the ceiling;
- NC genome-sample pairs, NC multi-contig and fragment-required;
- MQ, bp-weighted purity and assigned fraction;
- wall time and peak memory, against the dev runs (E047, E051);
- v0's lead over SemiBin2 on the test sites against its lead on the dev
  sites (543 against 451, +20%);
- published numbers for the same sites, labelled as published
  (benchmarks.md):
  - SemiBin2 2023, all contigs: SemiBin2 ≈ 96 (Airways) and ≈ 108
    (Urogenital), VAMB ≈ 63 and ≈ 78;
  - TaxVAMB 2026, ≥ 2 kb: TaxVAMB 238 (Airways) and 142–154 (Urogenital);
    on Urogenital SemiBin2 128, VAMB 124, COMEBin 116, MetaBAT2 71;
    COMEBin 145 on Airways;
  - GenomeFace 2024: ≈ 124 (Airways) and ≈ 128 (Urogenital).
- Limitation: VAMB tuned its hyperparameters on both test sites
  (`vamb_paper.md:112`), which may favour VAMB.

**How the result is read** (written before any run; it decides no design).
1. *Sanity first* (catches harness or run problems, as in E047). These
   must hold before any number is accepted:
   - every count is at most the site's ceiling;
   - at ≥ 2 kb, SemiBin2 and VAMB beat MetaBAT2 on each site, as on every
     dev site;
   - SemiBin2 lies within ±30% of SemiBin2 2023's count on each site
     (all contigs; on the dev sites ours was 1–9% above it), and on
     Urogenital within ±30% of TaxVAMB 2026's 128 at ≥ 2 kb;
   - VAMB lies within ±30% of TaxVAMB 2026's VAMB on Urogenital (124 at
     ≥ 2 kb). The older VAMB versions in the 2021 and 2023 papers are no
     check: on the dev sites our VAMB 5 scored 24–44% above them. Neither
     is MetaBAT2, which sits far above its published numbers on dev
     (E047).

   A tool that breaks one of these gets its log, inputs and per-sample
   counts checked (not its per-genome results) before its numbers are
   accepted.
2. *The lead holds* if, summed over both test sites, v0's NC on all
   contigs is above SemiBin2's and its fragment-required NC is at least
   SemiBin2's. Then the test sites confirm the dev result.
3. *The lead shrinks* if it holds but v0's NC is under 110% of
   SemiBin2's (on dev it is 120%). Then the note records how much of the
   dev lead carried over; M3's plan does not change.
4. *The lead fails* otherwise. Then M3's first step finds the cause on
   dev data (for example a dev site that resembles the losing test site),
   and the test sites stay sealed until the next milestone.

**Cost and time estimate**, from E051's dev runs on the same machine
(32 vCPUs):
- *v0 on Airways, about 30 minutes:* markers about 6 min (2.09 Gbp ≥ 1 kb;
  Oral's 2.40 Gbp took 7), features about 3, kNN about 2 (the sum of
  squared sample sizes, 3.3 × 10¹⁰, is Oral's), Leiden about 15 (about
  41 million edges at about 7.5 µs per edge and run per thread: 41 M × 96 ×
  7.5 µs / 32), selection about 1.5, scoring about 3. Memory: the largest
  sample graph (about 7.7 million edges) needs about 2 GB per Leiden worker,
  so all 32 workers fit (about 64 GB) beside the main process (about 15 GB).
- *v0 on Urogenital, about 10 minutes* (about Gastrointestinal's size,
  which took 10).
- *SemiBin2* took 197 minutes on Oral and 148 on Gastrointestinal (E047),
  so about 3–4 hours on Airways and about 2–2.5 on Urogenital, both at
  once. Running two at once is new: two feature steps and up to ten
  trainings share the machine. E047's three lanes peaked at about 52 GB of
  128.
- *Lane 3,* about 2.5 hours: VAMB about 80–100 minutes on Airways (it
  trains on contigs ≥ 2 kb: 188,000, against Oral's 77 minutes) and about
  25 on Urogenital. MetaBAT2 takes about 30 and 10, and each ceiling about
  5.
- *In all:* setup about 10 minutes, phase 1 about 40, phase 2 about 3–4
  hours. That is **about 4–5 VM-hours, about $4–5** (Spot n2-standard-32 at
  $0.93/hour, plus the 300 GB pd-balanced job disk at about $0.04/hour).
  The cap is 10 hours, so at most about $10.

## Results

(after the run)

## Verdict and next

(after the run)
