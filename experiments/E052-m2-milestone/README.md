# E052 — M2's first milestone run: v0 and tier 1 on the sealed test sites

Status: done (2026-12-04) · Verdict: the lead holds (v0 250 NC against SemiBin2's 216 on all contigs, 116%; dev 120%); M2 closes (D031)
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

**The job** `20261203t224510z-e052` (commit `8a9e91f`, Spot
n2-standard-32) ran from 2026-12-03 22:46 to 2026-12-04 02:08 UTC, 3 h
22 min, with no preemption. All ten parts exited 0. The VM stopped
itself and the job disk was deleted.

| Part | UTC | Minutes |
| --- | --- | ---: |
| v0, Airways (alone) | 22:47–23:17 | 30 |
| v0, Urogenital (alone) | 23:17–23:25 | 8 |
| Ceilings, both sites | 23:25–23:26 | 1 |
| SemiBin2, Airways (32 threads) | 23:25–02:09 | 164 |
| SemiBin2, Urogenital (32 threads) | 23:25–01:30 | 125 |
| VAMB, then MetaBAT2, Airways (4 threads) | 23:26–01:05 | 79 + 19 |
| VAMB, then MetaBAT2, Urogenital (4 threads) | 01:05–01:34 | 25 + 4 |

**Accesses.** Ten scorings, as planned, each logged in
`results/test-ledger.jsonl` from the clean commit `8a9e91f` with the
planned reason. Each matches its run line (checked by `fetch.py`), and
none is duplicated. Only the harness's aggregate metrics were read. The
bins and pools stay in the bucket (`binner/runs/E052/`,
`binner/baselines/`).

| Site | v0 | SemiBin2 | VAMB | MetaBAT2 | Ceiling |
| --- | --- | --- | --- | --- | --- |
| Airways | `20261203T224703Z-b2e617` | `20261204T020842Z-546524` | `20261204T004512Z-340b75` | `20261204T010427Z-15a6c2` | `20261203T232537Z-c950c1` |
| Urogenital | `20261203T231642Z-3a7d1d` | `20261204T013010Z-735357` | `20261204T012948Z-b8224a` | `20261204T013348Z-45569f` | `20261203T232546Z-c1b781` |

**Per site** (`summary.py`; NC counts distinct genomes; "frag" is
fragment-required NC out of the fragment-required genomes; wall time and
peak memory are the run's own: v0's main process, a baseline's largest
child).

| Site | Method | NC | NC ≥ 2 kb | NC pairs | NC multi | NC frag | MQ | Assigned | Purity | Wall (min) | Peak (GB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Airways | **v0** | **125** | **163** | **268** | **86** | **83** / 807 | **190** | 35.6% | **96.1%** | 29 | 12.9 |
| Airways | SemiBin2 | 103 | 111 | 161 | 79 | 73 / 807 | 171 | **43.3%** | 80.5% | 163 | 23.8 |
| Airways | VAMB | 81 | 107 | 173 | 57 | 53 / 807 | 139 | 37.8% | 78.1% | 79 | 1.0 |
| Airways | MetaBAT2 | 60 | 65 | 120 | 41 | 38 / 807 | 108 | 32.3% | 73.9% | 19 | 4.4 |
| Airways | ceiling | 794 | 370 | 1,581 | 784 | 773 / 807 | 794 | 99.9% | 100% | | |
| Urogenital | **v0** | **125** | **136** | **205** | 70 | **64** / 218 | **168** | 74.7% | **96.0%** | 8 | 10.4 |
| Urogenital | SemiBin2 | 113 | 117 | 172 | **75** | 63 / 218 | 145 | **77.8%** | 91.6% | 125 | 23.4 |
| Urogenital | VAMB | 102 | 111 | 168 | 59 | 54 / 218 | 133 | 77.0% | 86.8% | 25 | 0.9 |
| Urogenital | MetaBAT2 | 96 | 102 | 164 | 53 | 49 / 218 | 126 | 73.5% | 88.7% | 4 | 2.0 |
| Urogenital | ceiling | 249 | 224 | 431 | 224 | 213 / 218 | 249 | 99.9% | 100% | | |

**Summed over the two test sites, against the three multi-split dev
sites** (dev: E051 for v0, E047/E046 for tier 1, `step5-oracle` for the
ceiling).

| Method | Test NC | ≥ 2 kb | Pairs | Frag | MQ | Dev NC | ≥ 2 kb | Pairs | Frag | MQ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| v0 | **250** | **299** | **473** | **147** | **358** | 543 | 611 | 1,079 | 367 | 712 |
| SemiBin2 | 216 | 228 | 333 | 136 | 316 | 451 | 491 | 783 | 323 | 643 |
| VAMB | 183 | 218 | 341 | 107 | 272 | 380 | 443 | 719 | 279 | 517 |
| MetaBAT2 | 156 | 167 | 284 | 87 | 234 | 310 | 328 | 586 | 214 | 451 |
| Ceiling | 1,043 | 594 | 2,012 | 986 | 1,043 | 1,618 | 1,253 | 3,174 | 1,515 | 1,618 |

**The reading rule, as written before the run.**
1. *Sanity: every check passes.*
   - Every count is under its site's ceiling.
   - At ≥ 2 kb, SemiBin2 and VAMB beat MetaBAT2 on both sites (111 and 107
     against 65; 117 and 111 against 102).
   - Our SemiBin2 is 107% and 105% of SemiBin2 2023's ≈ 96 and ≈ 108 (all
     contigs), and 91% of TaxVAMB 2026's 128 on Urogenital at ≥ 2 kb.
   - Our VAMB is 90% of TaxVAMB 2026's 124 on Urogenital at ≥ 2 kb.
2. *The lead holds.* v0 recovers 250 NC on all contigs against SemiBin2's
   216, and 147 fragment-required genomes against 136.
3. *It does not shrink below the line.* v0 is at 116% of SemiBin2 (dev
   120%): 121% on Airways and 111% on Urogenital.

**What carried over from dev, and what did not** (aggregate metrics only).
- *The lead is as large as on dev, or larger, everywhere except grouping.*
  - At ≥ 2 kb, 299 against 228 (131%; dev 124%).
  - Genome–sample pairs: 473 against 333 (142%; dev 138%).
  - MQ: 358 against 316 (113%; dev 111%).
- *No sign that v0 fits its dev sites.* At ≥ 2 kb, v0 recovers 50% of the
  ceiling on the test sites and 49% on dev; SemiBin2 38% and 39%. On all
  contigs both fall (v0 24% against 34%, SemiBin2 21% against 28%)
  because Airways is the most fragmented site: its ceiling drops from 794
  to 370 at ≥ 2 kb, and neither tool bins contigs under 1 kb.
- *Purity and assigned fraction behave as on dev.* v0's bins are 96% pure
  against SemiBin2's 81–92%, and v0 assigns less of the assembly (36%
  against 43% on Airways, 75% against 78% on Urogenital).
- *Grouping is level on the test sites.* NC genomes recovered by
  multi-contig bins: 156 for v0 against 154 for SemiBin2 (101%; dev 381
  against 340, 112%). On Urogenital SemiBin2 has more (75 against 70), as
  on Gastrointestinal, the dev site of its size (116 against 112). v0's
  lead on unseen sites comes mostly from genomes a long contig carries
  (single-contig NC 94 against 62) and from purity. This is reported, not
  acted on. M3's targets come from E051's dev diagnostics, which already
  point at grouping.
- *Tier 1 keeps its dev order.* On all contigs SemiBin2 is above VAMB, and
  VAMB above MetaBAT2, on both sites. At ≥ 2 kb VAMB nearly ties SemiBin2
  (107 against 111, 111 against 117), as on dev, where it leads on Oral.

**Runtime and memory.**
- *v0 ran to estimate.* Airways took 28.5 minutes of stages: markers 6.3
  (estimated 6), features 2.2 (3), kNN 1.9 (2), Leiden 16.3 (15) and
  selection 1.2 (1.5), plus reading. Oral, the dev site of the same size,
  took 29.8. Urogenital took 8.1 (estimated 10).
- *v0's memory.* The main process peaked at 12.9 GB. The machine peaked
  at 40 GB used during Airways' Leiden grid (32 workers), under the 64 GB
  estimated from about 200 bytes per edge.
- *SemiBin2* took 163 and 125 minutes on 32 threads. It shared the machine
  with the other SemiBin2 run and lane 3, so these times are not
  comparable with v0's 29 and 8 minutes alone. E047's dev runs, also
  shared, took 148–197 per site. The machine peaked at 97 GB of 128 at
  23:52, when both SemiBin2 runs computed features at once.
- *VAMB* took 79 and 25 minutes, and *MetaBAT2* 19 and 4, on 4 threads,
  each under 5 GB.

**Against published numbers** (labelled as published; benchmarks.md).
The papers use other evaluators and floors, and our evaluator gives the
same tool 90–99% of TaxVAMB 2026's count (E046, above). So each paper's
ratio to its own SemiBin2 is the fairer comparison.

| Source (universe) | Site | Published | Ours |
| --- | --- | --- | --- |
| SemiBin2 2023 (all contigs, AMBER) | Airways | SemiBin2 ≈ 96 | SemiBin2 103; v0 125 |
| | Urogenital | SemiBin2 ≈ 108 | SemiBin2 113; v0 125 |
| GenomeFace 2024 (VAMB's tool) | Airways | GenomeFace ≈ 124, SemiBin2 ≈ 103 (1.20×) | v0 1.21× SemiBin2 (all contigs) |
| | Urogenital | GenomeFace ≈ 128, SemiBin2 ≈ 115 (1.11×) | v0 1.11× SemiBin2 |
| TaxVAMB 2026 (> 2 kb, BinBencher) | Urogenital | TaxVAMB 142–154 (1.11–1.20× SemiBin2 128); VAMB 124, COMEBin 116, MetaBAT2 71 | v0 136 (1.16× SemiBin2 117); VAMB 111, MetaBAT2 102 |
| | Airways | TaxVAMB 238, COMEBin 145 | v0 163, SemiBin2 111, VAMB 107 |
| TaxVAMB preprint v1 2024 (text) | Airways | TaxVAMB 272, next best VAMB 138 | |
| | Urogenital | TaxVAMB 158, next best AVAMB 127 | |

- *Against every published tool without taxonomy, v0 is ahead on both
  sites,* as far as the papers allow comparison. Its ratio to SemiBin2
  equals GenomeFace's (1.21 and 1.11 against 1.20 and 1.11). On Airways
  its 163 at ≥ 2 kb is above the best non-taxonomy count in either
  TaxVAMB version (145, 138), although our evaluator scores lower.
- *Against TaxVAMB, v0 is level on Urogenital but well behind on Airways.*
  On Urogenital v0's ratio to SemiBin2 (1.16) lies inside TaxVAMB's
  (1.11–1.20). On Airways TaxVAMB's 238 is 46% above v0's 163, before
  allowing for our lower-scoring evaluator. On Airways taxonomy is worth
  most: TaxVAMB is 64% above COMEBin there (97% above VAMB in the
  preprint), against 9–37% on the other sites in the published version.
- *The same pattern is visible on dev*, so M3 can work on it without the
  test sites. Ratios to SemiBin2 match TaxVAMB's on Oral (v0 1.37,
  TaxVAMB 1.25–1.41), Gastrointestinal (1.08, 1.09) and Urogenital, but
  on Skin TaxVAMB's 247 is far above v0's 212 at ≥ 2 kb.
- MetaBAT2 is again far above its published numbers: 102 against 71 on
  Urogenital at ≥ 2 kb. Our depth input is the likely reason, as on dev
  (E047).

**Bookkeeping.** The first `fetch.py` read the bucket while the job was
still uploading, and it took two ledger lines whose run lines had not
arrived as accesses without a run. It was fixed before any duplicate was
written: orphans are now looked for only with `--final`, after the job
ends. The ledger holds ten entries, one per run line.

## Verdict and next

**The lead holds.** On sites it has never seen, v0 recovers 250 NC
genomes on all contigs against SemiBin2's 216 (116%; dev 120%), 299
against 228 at ≥ 2 kb, and 147 fragment-required genomes against 136. Its
bins are purer (96% against 81–92%), and it bins both sites in 37
minutes. Every sanity check passed, and our baselines land within 5–10%
of their published numbers on these sites. The harness and the dev
numbers carry over to unseen data.

**M2 closes** (D031). These are the test sites' reference numbers for
later milestones:

| Method | NC, all contigs | NC, ≥ 2 kb |
| --- | ---: | ---: |
| v0 (D030, commit `8a9e91f`) | 250 (125 + 125) | 299 (163 + 136) |
| SemiBin2 | 216 (103 + 113) | 228 (111 + 117) |
| VAMB | 183 (81 + 102) | 218 (107 + 111) |
| MetaBAT2 | 156 (60 + 96) | 167 (65 + 102) |
| Ceiling | 1,043 (794 + 249) | 594 (370 + 224) |

**What it does not show.**
- *v0 is not yet the best published binner.* TaxVAMB, which adds
  taxonomic labels from a reference classifier, reports 238 on Airways at
  ≥ 2 kb against v0's 163. On Skin, a dev site, it reports 247 against
  212.
- *Its taxonomy has a caveat:* the CAMI II genomes are old public genomes,
  very likely in the reference databases TaxVAMB's classifiers use
  (GTDB, NCBI; not checked), so its CAMI II gains are an upper bound
  for real data. Our rules allow a declared reference database, with its overlap with
  benchmark genomes recorded as a limitation.
- *One run per tool.* Seed variance is untested on these sites; on dev,
  v0's fixed seeds change at most 2 genomes per site (E051).
- *VAMB tuned its hyperparameters on both sites,* which can only favour
  VAMB.

**Next: M3.** It opens with E051's dev targets, each measured offline on
the logged dev pools first:
1. a combined SC + CS pool (+14 offline);
2. marker cannot-links that tolerate a few duplicated families (70 of 100
   lost long-contig pairs);
3. composition twins (99) and short contigs (119), which need a better
   representation.

Taxonomy is M3's open question. It is the representation signal with the
largest published effect, and it targets twins and short contigs. It is
judged on dev data and published numbers only. The test sites stay
sealed until the next milestone.

**Cost.** 3 h 22 min on Spot n2-standard-32 with a 300 GB job disk: about
$3.3, under the $4–5 estimate, because both SemiBin2 sites ran at once.
