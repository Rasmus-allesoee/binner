# State — 2026-12-17

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**Nothing is in flight.** All VMs are stopped, with no job disks. E068 (a learned linker)
failed its pre-registered gate and is dropped (D048); the default is unchanged (D046). The
owner now allows reference-assisted upgrades in the default (D048, AGENTS.md rule 2).

## Where we are

**M3 is open (plan.md, D031).** Sixteen experiments are done in this repo's M3.
- E053–E063 (D032–D043): tolerant cannot-links, the taxonomy mode (reference-assisted, off
  by default), per-assembly EM and `sam` depth, S4 selection, recruitment, strain-aware
  fusion and the learned (numpy) recruiter. No learned representation (E059).
- E064 (D044): CAMI II marine is a dev site. E065 (D045): the virtual co-assembly (the suite
  595 → 742 NC). E066 (D046): a calibrated error-tolerant linker on real MEGAHIT assemblies
  (Oral real 60 → 73 NC, marine real 55 → 88); real assemblies join the decision suite.
- E067 (D047): on Oral's real assembly the default keeps 66 of 117 real genomes; lost bins
  are mixed with other genomes (mostly other species and genera) and incomplete.
- **E068 (D048): drop.** A gradient-boosting classifier fitted on true labels separates one
  genome from two at AUC 0.849 against divergence's 0.737 (depth across samples carries
  it), but its links reach at most 117 genomes with clean pieces against the gate's 130
  (default 116; perfect decisions on the same candidates 147). Pieces need about 99% right
  links; the wrong candidates are 76% strains. Labels from v0's own bins were 65% right
  (model AUC 0.633). A piece-level linker is recorded as a later option.

**The default (`configs/default.yaml` = `configs/e066.yaml`, D046):** v0 with
`dastool_tie_break: misfit`, `recruit: learned`, `recruit_fusion: union`, `pooled: joint`,
`pooled_min_overlap: 31`, `pooled_single_min_bp: 2500`, `pooled_tolerance: 8`.
- Working depth: the cards' `files.depth_sam` (`binbench run --depth ...`); the product's
  depth step is `binner depth` over stock strobealign's SAM (D039).
- Reference-assisted option: `configs/e055-taxonomy.yaml` (D034–D035; Metabuli + GTDB R226
  species candidates; taxa files on the GI, Oral and Skin gold-standard cards only; built
  on D034's default, not yet on D046's).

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
  `20261212T232303Z-f2291a`, Skin `20261213T000508Z-547525`). Real: Oral
  `20261216T162333Z-d9048a` (the product: `20261216T182808Z-4a88ff`), marine
  `20261216T175520Z-8e3913`, SemiBin2 Oral `20261216T223434Z-2b970d`. E067–E068 are
  offline diagnoses with their JSON files in the experiment folders.
- Test references (E052, M2): v0 250 NC on Airways + Urogenital against SemiBin2's 216. The
  test sites stay sealed.

## Tools and data

- **E068 (`experiments/E068-learned-linker/`):** `cands68.py` (the tolerant search's
  candidates, re-walked, 43 features, truth class), `fit68.py` (oracle classifiers out of
  fold by genome, block ablation), `arms68.py` (decisions → the product's ambiguity,
  accept and layout steps → clean reach), `self68.py` (labels from v0's bins), `wrong68.py`.
  Their 4 GB of candidate tables are in `scratch/e068/` only (rebuilt in about 30 minutes).
- **E067 / E066:** loss classes, ceilings, separability and reach (`losses67.py` …
  `rep67.py`); labelling, diagnosis, the pooled pass on logged bins (`pass66.py`), real NC
  (`gains66.py`), VM steps (`vm-e066.sh`).
- **Bucket:** `binner/datasets/cami2-{oral,marine}-megahit/`; E066's runs and labels in
  `binner/runs/E066/`. **Locally:** GI, Oral, Skin data; Oral's real assembly
  (`data/cami2-oral-megahit/`) and its labels in `scratch/e067/oral-labels/`.
- **Known harness gap:** `binbench baseline --tool semibin2` trains `threads // 6` samples at
  once; memory allows 4 on 16 vCPUs with staggered starts (about 1.5 hours saved per run).

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a; C2D, T2D, E2,
  N2D) and `dl-binner-c3d` (us-central1-f; C3D). The old us-central1-a C3D VM, its disk
  and the machine image `dl-binner-c3d-image` were deleted on 2026-12-17 (owner's go).
- **Spend:** E066 about $11, E067 and E068 none. The binner repo's VM jobs total about $97.
- **Standing:** two 30 GB boot disks and the bucket (about 490 GB, about $10/month).
- **Credits until 2027-01-12. Owner, before then:** set a budget alert; decide on the bucket
  and the boot disks.

## Next step

E069: reference-assisted separation of mixed bins (plan.md target 13, D048).

> Start M3's next experiment in the binner repo: E069, reference-assisted separation of
> mixed bins on real assemblies (plan.md target 13; D048). By sending this prompt the owner
> approves up to $10 of Spot VM time (C3D, or an N2 highmem for Metabuli; a GPU only if the
> DNA-model arm passes its probe). Read STATE.md, AGENTS.md, docs/lessons.md (E054–E056,
> E059, E067, E068), D033–D035 and D046–D048 in docs/decisions.md, E056's and E067's notes,
> and the taxonomy mode in `src/binner` (`taxonomy_candidates`, `binner taxa`).
>
> On Oral's real assembly the default loses 51 of 117 real genomes, mostly in bins mixed
> with other species and genera (E067: 40 of 49 partners), which v0's features and markers
> do not separate. Species labels do, and the owner now allows reference-assisted
> mechanisms in the default (D048). Find out how much they recover on real assemblies.
>
> 1. Write experiments/E069-... with the question and a keep/change/drop rule before any
>    run. Subset and offline first.
> 2. Oracle (Mac, offline, truth to label only): the taxonomy mode on Oral's real assembly
>    with perfect species labels from CAMI's taxonomy (as E054's oracle), on the default's
>    pool: NC and real NC against 73 and 66. Also with genus labels. If the oracle adds
>    fewer than +8 NC, stop and report.
> 3. Real labels: Metabuli 1.2.0 + GTDB R226 on Oral's and marine's real assemblies in one
>    self-stopping VM job (E056's script; about $4–5). The taxonomy mode on the current
>    default (D046) for both real sites and for GI and Oral gold standard (their taxa
>    files exist): NC, real NC, purity, run time; report the reference's overlap.
> 4. The DL arm, only if cheap: a pretrained DNA model (DNABERT-S; GenomeOcean's 4 billion
>    parameters are too many) as composition beside TNF, probed first with E067's kNN
>    protocol (`rep67.py`) on three Oral-real samples. Continue only if it raises the
>    same-genome share above v0's 0.899 by at least 0.02, or separates E067's lost
>    mixtures better than TNF.
> 5. Apply the rule (a promotion must win on both tiers; marine gold needs a taxa file,
>    one more Metabuli run, only for a winner), write the verdict, docs and STATE, commit,
>    push, and recommend the next prompt (completing cleaned bins, or a real cohort with
>    CheckM2, where reference-assisted gains are finally judged).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for
> every number, Spot jobs that stop themselves, and ask before spending beyond the approval.
