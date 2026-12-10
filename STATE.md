# State — 2026-12-10

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Ten experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054–E056 (D033–D035): a reference-assisted taxonomy mode (Metabuli,
  GTDB R226) keeps on every dev site. It is v0's reference-assisted
  configuration, reported apart, and joins M3's milestone run.
- E057–E058 (D036–D037): depth is the lever for twins.
- E059 (D038): no learned representation; raw features' errors are strains.
- E060 (D039): `binner depth`'s `sam` depth is the working depth (603 NC).
- E061 (D040): change; selection is near its truth-free limit. S4 (exact
  marker ties to the lower kNN misfit) was kept as a candidate.
- **E062 (D041): keep, the new default.** Recruitment after selection,
  with S4:
  - *fusion:* non-selected candidates that are split-off pieces of a bin's
    genome join it;
  - *likelihood recruiter:* unbinned contigs from 500 bp join a bin when a
    negative-binomial depth and 4-mer likelihood prefers it to every other
    bin and to background components, with leave-one-bin-out calibrated
    rejection.
  - **+29 NC: 603 → 632** (690 at ≥ 2 kb). Purity falls at most 0.005 per
    site; Skin's margin is 0.0001.
  - Logged end-to-end runs reproduce the offline numbers.
  - What it settled:
    - E059's distance recruiter fails because it cannot say "none":
      unbinned contigs of genomes without a bin (mostly strains) outnumber
      recruitable ones 2–7 to 1.
    - Short contigs are recruited at 86–98% precision.
    - Fusion is the larger lever for long contigs.
    - Cross-assembly 31-mer anchors cannot separate strains.
  - **The learned recruiter** (R2, a classifier trained on v0's own bins
    with dynamic fragment views, PyTorch) beats the likelihood recruiter by
    9 NC (+1, +3, +5; Skin was the holdout). It costs purity and is not in
    `src`. This is the first deep-learning gain in this repo.

**The default (`configs/default.yaml`, D041):** v0 (D032) with
`dastool_tie_break: misfit` and `recruit: likelihood` (`configs/e062.yaml`
holds the same settings).
- *Working depth on the multi-split dev sites (D039):* the cards'
  `files.depth_sam`; pass it with
  `binbench run --depth data/<site>/depth-sam.tsv.gz`.
- *The product's depth step (D039):* per sample, `strobealign -t T
  --use-index -r 150 -p -U -N -1 --st 1.0 -M 200 ref.fa reads | binner depth
  sample --name S --separator C --out-prefix S`, then `binner depth merge`.
- *Taxonomy mode* (`taxonomy_candidates: true`,
  `configs/e055-taxonomy.yaml`, D032's settings): reference-assisted,
  reported apart.

**Results** (NC on all contigs):

| Dev site | D032 | `sam` (D039) | **E062, the default (D041)** | Taxonomy mode (D032 settings) |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal | 168 | 175 | **182** | 181 |
| Oral | 202 | 225 | **237** | 211 |
| Skin | 194 | 203 | **213** | 232 |
| **Three sites** | 564 (631 at ≥ 2 kb) | 603 (669) | **632 (690)** | 624 (702) |

- SemiBin2 gives 451 on the three dev sites (491 at ≥ 2 kb).
- *Published, for orientation (TaxVAMB 2026, at ≥ 2 kb, another
  evaluator):* GI 174, Oral 222–251, Skin 247. The default gives GI 191,
  Oral 265 and Skin 234 at ≥ 2 kb.
- *Test references (E052, M2):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216.

## Current best and in flight

- **Default runs (E062, label `E062-recruit`, from commit `b5e33dc`):** GI
  `20261210T003819Z-c6103f`, Oral `20261210T012423Z-985434`, Skin
  `20261210T030855Z-9a160e` (632 NC; Oral's and Skin's records say dirty
  because the docs had uncommitted edits; `src` and configs were
  `b5e33dc`'s).
  The `sam` runs (D039): GI `20261208T160347Z-6e755e`, Oral
  `20261208T220303Z-915f6f`, Skin `20261209T031447Z-1bf778`.
- E062's tools (`experiments/E062-recruitment/`):
  - `common.py` loads a run's contigs from 500 bp with depth, bins and
    truth;
  - `final.py` runs `binner.recruit` on a logged run exactly as the
    pipeline does;
  - `r2.py` is the learned recruiter (`ml` environment);
  - `seqtools/` is a Rust tool for k-mers from 500 bp, fragments and
    FracMinHash anchors.
- Reference-assisted runs (D035): GI `20261205T133547Z-b76ad4`, Oral
  `20261205T134243Z-8e8524`, Skin `20261205T052636Z-07e846`.
- The test sites stay sealed until M3's milestone run. That job classifies
  them with Metabuli (D035; about $4) and makes their depth with `binner
  depth` (D039).
- **Nothing in flight.** The VM is TERMINATED, and no job disk is left.
- Bucket: `binner/runs/E060/` (4.4 GB); the `sam` tables are also under
  `binner/datasets/<site>/depth-sam.tsv.gz`.
- Local data, all ignored by Git (the Mac has about 13 GB free):
  - `data/`;
  - `scratch/E062/` (universe caches, fragment banks, saved recruits). The
    500–999 bp k-mer files, R2's fragment banks and the anchors were deleted
    to free disk; `seqtools` regenerates them in minutes;
  - `scratch/E061/` (kNN graphs), `scratch/E060/`, `scratch/E059/` (k-mer
    counts), `scratch/E058/`, `scratch/E057/`.

  All can be regenerated.
- Rust tools build with `CARGO_HOME=scratch/E058/cargo
  CARGO_TARGET_DIR=scratch/E0NN/target pixi exec -s rust -- cargo build
  --release` in their folders (E062's target is `scratch/E062/target`).
- Experiment scripts run from the repository root, with
  `.pixi/envs/default/bin/python` (or `.pixi/envs/ml/bin/python` for
  PyTorch); this avoids pixi's manifest warning.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; SSD quota 812 GB.
- The binner repo's VM jobs have used about $75 (E062: none).
- Plan the remaining credits: M3's milestone job (Metabuli, test-site
  mapping with `binner depth`, and runs: about $8–12), and a diverse dev
  site if the owner wants one (downloads and mapping: to be estimated).
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 416 GB (about $8/month).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E063: the learned recruiter in the product, with strain-aware fusion
(plan.md target 7). E062's learned recruiter beat the likelihood one by 9
NC, but it costs purity and needs PyTorch. Skin's purity margin is 0.0001,
because fusion merges strain components there.

> Start M3's next experiment in the binner repo: E063, the learned
> recruiter in the product, with strain-aware fusion (plan.md target 7;
> D041, D038). Read STATE.md, AGENTS.md, docs/lessons.md (E059–E062), D038
> and D041 in docs/decisions.md, and E062's note and tools (`final.py`,
> `r2.py`, `recruit.py`, `src/binner/recruit.py`). E062's default (S4, then
> fusion, then the likelihood recruiter) gives 632 NC.
> - Offline, its learned recruiter (R2: a classifier of v0's own bins and
>   background components, trained with dynamic fragment views) gained +9
>   NC over the likelihood recruiter on every site, holdout included. It
>   lowered purity, and its softmax is overconfident on unseen genomes.
> - Fusion merged 7 Mb of markerless strain components on Skin, leaving
>   Skin's purity guard a 0.0001 margin.
>
> 1. Write `experiments/E063-...` with the question and a keep/change/drop
> rule before any run (against D041's runs; the same purity guard; Skin
> stays the holdout).
> 2. Measure S4 + fusion + R2 against the default. Then improve its
> open-set rejection, for example with an energy score, background classes
> from held-out bins, or temperature scaling on held-out bins.
> 3. Make fusion strain-aware: per-assembly EM depth separates strains
> (E060), and fusion reads only the plain columns now. Measure per-bin
> calibration (strain pairs set every bin's margin now).
> 4. If R2 wins, decide how it enters `src/binner`: PyTorch as an optional
> dependency, or training in PyTorch and inference ported to numpy. Write
> the decision first (D038 kept PyTorch out). Confirm end to end with logged
> runs on the Mac.
> 5. Apply the rule, write the verdict, docs and STATE, commit, push, and
> recommend the next prompt. Before M3's milestone run, propose to the owner
> a more diverse dev site (CAMI II marine or plant gold-standard
> assemblies, or real data with CheckM2), with download sizes and a cost
> estimate.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in
> `src/binner`, run ids for every number, Spot jobs that stop themselves,
> and ask before anything that costs real money or downloads external data.
