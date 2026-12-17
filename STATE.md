# State — 2026-12-17

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**Nothing is in flight.** All VMs are stopped, with no job disks. E066 is merged into
`main` (D046) and E067 chose the next upgrade (D047): a learned linker (E068).

## Where we are

**M3 is open (plan.md, D031).** Fifteen experiments are done in this repo's M3.
- E053–E063 (D032–D043): tolerant cannot-links, the taxonomy mode (reference-assisted,
  reported apart), per-assembly EM and `sam` depth, S4 selection, recruitment, strain-aware
  fusion and the learned (numpy) recruiter. No learned representation (E059).
- E064 (D044): CAMI II marine is a dev site.
- E065 (D045): the virtual co-assembly (contigs of all samples merged along overlaps, v0 run
  again on the pieces, the better version kept per sample): the suite 595 → 742 NC.
- **E066 (D046): keep.** On real MEGAHIT assemblies exact linking gains nothing; a
  calibrated error-tolerant linker (`pooled_tolerance: 8`) gives Oral's real assembly 73 NC
  against 60 and marine's 88 against 55, none lost, purity equal or up. SemiBin2 gets 41 on
  Oral's real assembly in seven times v0's time. The real-assembly sites join the decision
  suite as a second tier: a config must win on both.
- **E067 (D047): the next upgrade is a learned linker.** On Oral's real assembly the default
  keeps 66 of 117 real genomes (73 of 405 NC). Lost bins are mixed with other genomes
  (mostly other species) and incomplete: cleaning + completing would add 40 real. Dropped,
  as measured: a self-supervised contrastive encoder (kNN 0.882 against v0's 0.899), graph
  propagation, chimera splitting (+2), selection (+3). The linker is precision-limited: more
  tolerance lowers clean reach (115 → 111 genomes) against an oracle's 143.

**The default (`configs/default.yaml` = `configs/e066.yaml`, D046):** v0 with
`dastool_tie_break: misfit`, `recruit: learned`, `recruit_fusion: union`, `pooled: joint`,
`pooled_min_overlap: 31`, `pooled_single_min_bp: 2500`, `pooled_tolerance: 8`.
- Working depth: the cards' `files.depth_sam` (`binbench run --depth ...`); the product's
  depth step is `binner depth` over stock strobealign's SAM (D039).

**Results** (NC on all contigs; NC at ≥ 2 kb in brackets where known):

| Site | D043 | **Default (D046)** | SemiBin2 | Perfect bins |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal (gold standard, design) | 188 (196) | **190** (196) | 153 | 265 |
| Oral (gold standard, design) | 244 (264) | **253** (269) | 156 | 758 |
| Marine (gold standard, holdout) | 163 (199) | **299** (254) | 122 (139) | 775 (327) |
| **Gold-standard suite** | 595 | **742** | 431 | 1,798 |
| Oral, real assembly (design) | 60 (74) | **73** (81) | 41 (52) | 405 |
| Marine, real assembly (holdout) | 55 (76) | **88** (99) | not run | — |
| Skin (outside the suite) | 217 (234) | **219** (236) | 142 | 595 |

- Real NC (a copy ≥ 90% of the genome): Oral real 59 → 66, marine real 55 → 77; the gold
  suite 627.
- Run ids: gold standard as E065 (`20261212T225611Z-73ae0d`, `20261212T231000Z-b726e0`,
  `20261212T232303Z-f2291a`, Skin `20261213T000508Z-547525`; the tolerance is 0 there).
  Real: Oral `20261216T162333Z-d9048a` (reproduced by the product, `20261216T182808Z-4a88ff`),
  marine `20261216T175520Z-8e3913`, SemiBin2 Oral `20261216T223434Z-2b970d`.
- Test references (E052, M2): v0 250 NC on Airways + Urogenital against SemiBin2's 216. The
  test sites stay sealed.

## Tools and data

- **E067 (`experiments/E067-next-upgrade/`):** `losses67.py` (loss classes, ceilings, real
  counts), `impurity67.py`, `merged67.py`, `sep67.py` (in-bin separability oracle),
  `pool67.py`, `graph67.py`, `reach67.py` (clean reach under the product's linker), `rep67.py`
  (the contrastive-encoder probe; `pixi run -e ml`).
- **E066 (`experiments/E066-real-assemblies/`):** `label.py`, `card.py`, `diagnose.py`
  (overlaps, reachable copies, oracle pieces), `sweep.py`, `tolerant.py` (the prototype),
  `pass66.py` (the pooled pass on a logged run's bins), `gains66.py` (NC with real counts on
  real assemblies), `vm-e066.sh` (VM steps).
- **Bucket:** `binner/datasets/cami2-{oral,marine}-megahit/`; E066's runs, labels
  (`runs/E066/<site>/labels/`) and diagnoses in `binner/runs/E066/`.
- **Locally:** GI, Oral, Skin data; Oral's real assembly (`data/cami2-oral-megahit/`:
  contigs, `sam` depth, truth) and its labels in `scratch/e067/oral-labels/`; marine's real
  truth only.
- **Known harness gap:** `binbench baseline --tool semibin2` trains `threads // 6` samples at
  once (2 on 16 vCPUs); memory allows 4 with staggered starts (load peaks of about 24 GB,
  10 GB steady), which would cut a 10-sample run by about 1.5 hours.

## Cloud

- **VMs, all TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a; C2D, T2D, E2,
  N2D) and `dl-binner-c3d` (us-central1-f; C3D, about half the price per vCPU). The old
  `dl-binner-c3d` in us-central1-a and the machine image `dl-binner-c3d-image` remain:
  **owner, may they be deleted?** (about $1.2/month and the image's storage).
- **E066 used about $11** of Spot time against a $12 cap; E067 used none. The binner repo's
  VM jobs total about $97.
- **Standing:** three 30 GB boot disks and the bucket (about 490 GB, about $10/month).
- **Credits until 2027-01-12. Owner, before then:** set a budget alert; decide on the bucket
  and the boot disks.

## Next step

E068: a learned linker (plan.md target 12, D047).

> Start M3's next experiment in the binner repo: E068, a learned linker (plan.md target 12;
> D047). Read STATE.md, AGENTS.md, docs/lessons.md (E059, E065–E067), D045–D047 in
> docs/decisions.md, E066's and E067's notes and tools, and `src/binner/link.py`.
>
> E067 found the calibrated tolerant linker precision-limited: on Oral's real assembly it
> reaches 115 genomes with clean pieces against an oracle's 143, and more tolerance lowers
> clean reach. Find out whether better link decisions can close that gap.
>
> 1. Write experiments/E068-... with the question and a keep/change/drop rule before any
>    run. Offline first, on Oral's real assembly (local data), truth only to score.
> 2. Oracle step: label every cross-sample overlap the tolerant linker considers by truth,
>    compute candidate features (divergence, overlap length, edit counts and clustering,
>    edits near ends, how far each contig reaches past the overlap, both contigs' depth
>    profiles across samples and their own-sample depth, TNF distance), and fit a classifier
>    on truth labels with held-out evaluation. Gate: its clean reach (E067's `reach67.py`
>    scoring) must approach the oracle's (≥ 130 of 143 genomes, from 115); otherwise stop
>    and report.
> 3. If it passes: truth-free labels from v0's own bins (overlaps between contigs of
>    matched confident bins as positives, of different bins as negatives), the same model,
>    and the pooled pass with it (`pass66.py`) on Oral's real assembly: NC, real NC,
>    purity, runtime against the default's 73. Prefer a linear model or gradient boosting;
>    use a neural network only if it wins on held-out overlaps.
> 4. Only a winner goes to marine's real assembly (holdout, once) and the gold-standard
>    suite (742 must hold). Heavy runs as self-stopping Spot jobs on C3D; ask the owner
>    before spending beyond $5.
> 5. Apply the rule, write the verdict, docs and STATE, commit, push, and recommend the
>    next prompt (cleaning and completing mixed bins, or a real cohort with CheckM2).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for
> every number, Spot jobs that stop themselves.
