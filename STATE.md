# State — 2026-12-19

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**Nothing is in flight.** All VMs are stopped, with no job disks. E070 is done: on a real
human-gut cohort SemiBin2 beats the default (Q1 lost), the genus split is kept (Q2), and the
real cohort joins the decision suite (D050). The default and `configs/taxonomy.yaml` are
unchanged.

## Where we are

**M3 is open (plan.md, D031).** Eighteen experiments are done in this repo's M3.
- E053–E063 (D032–D043): tolerant cannot-links, the taxonomy mode, per-assembly EM and `sam`
  depth, S4 selection, recruitment, strain-aware fusion, the learned (numpy) recruiter.
- E064 (D044): CAMI II marine. E065 (D045): the virtual co-assembly. E066 (D046): the
  calibrated tolerant linker; real assemblies become a second tier. E067 (D047): losses on a
  real assembly. E068 (D048): the learned linker dropped; references allowed. E069 (D049):
  the genus split, opt-in as `configs/taxonomy.yaml`.
- **E070 (D050): a real cohort, scored with CheckM2.** Eight of Han et al.'s Human gut II
  samples (PRJNA820119, NovaSeq), MEGAHIT per sample (`prjna820119-megahit`, no truth).
  - **SemiBin2 265 NC, the default 221** (0.83, *lost*); our SemiBin2 matches Han et al.'s
    per-sample yield. The CAMI tiers did not predict this.
  - **Why:** for 68 of the 87 genomes SemiBin2 gets and we miss, no candidate in v0's pool is
    NC (the best reach about 82% at 0.6% contamination). The missing contigs are long,
    atypical in own-sample depth and GC, and 79% carry the genome's genus. Real genomes vary
    within themselves; CAMI II's simulated coverage does not, and v0 weights depth heavily.
    19 are selection errors (contamination our markers miss). SemiBin2's learned clustering
    alone gets 244.
  - **The genus split is kept:** 242 NC, MQ 545, Q 421.5 (SemiBin2 520 and 398.2). Human gut
    is 98.9% genus-labelled, so its novel-genome risk barely shows here.
  - **The pooled pass** adds no NC across individuals (MQ +16, Q +7.7, 2.2 times the time,
    peak 29 GB); it stays until E071 measures it on the new representation.

**Configs.**
- **`configs/default.yaml` (= `e066.yaml`, D046):** v0 with `dastool_tie_break: misfit`,
  `recruit: learned`, `recruit_fusion: union`, `pooled: joint`, `pooled_tolerance: 8`.
- **`configs/taxonomy.yaml` (D049, digest `8b19dd4b9682`):** the default plus
  `taxonomy_split: genus` (needs a taxa file).
- **Promotion (D050):** win NC overall on the gold-standard and real-assembly tiers, and lose
  no NC on the real cohort (CheckM2). CAMI purity guards what CheckM2 cannot see.

**Results** (NC; reference-assisted numbers apart):

| Site | **Default (D046)** | Taxonomy mode (D049) | SemiBin2 |
| --- | ---: | ---: | ---: |
| Gold-standard suite (GI 190, Oral 253, marine 299) | **742** | 751 | 431 |
| Oral, real assembly (design) | **73** | 80 | 41 |
| Marine, real assembly (holdout) | **90** | 89 | not run |
| **Real gut cohort, 8 samples (CheckM2)** | 221 | 242 | **265** |

- **E070's runs:** default `20261218T235849Z-71a4db`, taxonomy `20261219T063128Z-2b9be7`, no
  pooled pass `20261219T050908Z-030714`, SemiBin2 `20261219T050542Z-4405ef` (before
  reclustering `20261219T050845Z-f3e55f`).
- **Earlier runs** (E069): Oral real `20261217T175137Z-4ff6a9`, marine real
  `20261218T002058Z-259204`; the mode `20261218T022730Z-49be87`, `20261218T021802Z-18b9f3`;
  gold-standard default E065's `20261212T225611Z-73ae0d`, `20261212T231000Z-b726e0`,
  `20261212T232303Z-f2291a`. Test references (E052): v0 250 against SemiBin2's 216; sealed.

## Tools and data

- **E070 (`experiments/E070-real-cohort/`):** `vm-e070.sh` (steps fetch, asm, concat, depth,
  split, checkm2db, run, baseline, metabuli, tsplit, species, miss, cand); `table70.py`
  (arms table); `miss70.py` (where one binning's NC genomes sit in another's bins);
  `cand70.py` (CheckM2 on the closest pool candidates of each lost genome); `diag70.py` (the
  split's changes and novelty); `species70.py` (skani species); research oracles `ops70`,
  `split70`, `home70`, `ko70` (Oral real, truth).
- **`binbench`** scores cards without truth by CheckM2 1.1.0 (`src/binbench/checkm2.py`,
  database v3 in the bucket at `binner/refs/checkm2/`); SemiBin2 trains up to five samples at
  once on 16 vCPUs.
- **Bucket:** the cohort's trimmed reads (`binner/reads/prjna820119/`, 36 GB), assemblies
  (`binner/runs/E070/asm/`), card files with taxa (`binner/datasets/prjna820119-megahit/`),
  runs and bins (`binner/runs/E070/runs/`). **Locally:** `scratch/e070/` (contigs, depth,
  runs, taxa).
- **SemiBin2's models were not kept** (job disk). E071 reruns it on its subset and keeps
  `model.pt` per sample; `SemiBin/cluster.py` embeds with `model.embedding(features)`.

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D, quota 24 vCPUs).
- **Spend:** E070 about $7.1 (Metabuli on N2 $3.2: N2 Spot is 2.7 times C3D per vCPU). The
  binner repo's VM jobs total about $109.
- **Standing:** two 30 GB boot disks and the bucket (531 GB, about $11/month).
- **Credits until 2027-01-12. Owner, before then:** set a budget alert; decide on the bucket
  and the boot disks.

## Next step

E071: a learned representation for real data (plan.md target 15, D050). A cheap probe first:
v0's pipeline on SemiBin2's learned embedding, on three cohort samples. Only if it recovers
most of the clustering losses do we build our own self-supervised encoder (deep learning, on
CPU) and check it on all three tiers. Later candidates: contamination our markers miss (19 of
the 87), completing cleaned bins, label refinement for the taxonomy mode; GenomeFace's
pretrained composition model if our encoder falls short (its weights need the owner's OK).

> Start M3's next experiment in the binner repo: E071, a learned representation for real data
> (plan.md target 15; D050). By sending this prompt the owner approves up to $10 of Spot VM
> time (C3D). No new downloads are needed: the cohort, its depth and labels, and the CAMI sites
> are in the bucket. Read STATE.md, AGENTS.md, docs/lessons.md (E044, E059, E067, E069,
> E070), D042–D050 in docs/decisions.md, E070's note and tools (`cand70.py`, `miss70.py`),
> `src/binner/pipeline.py` (`v0_features` and the graph) and SemiBin2's `SemiBin/cluster.py`.
>
> On the real gut cohort SemiBin2 beats the default 265 to 221 NC. For 68 of the 87 genomes
> it gets and we miss, no candidate in v0's pool is NC: the closest reach about 82% at 0.6%
> contamination, and the missing contigs are long, atypical in own-sample depth and GC, and
> mostly the genome's own. Real genomes vary within themselves; CAMI II's simulated ones do
> not. SemiBin2's learned clustering alone gets 244. Find out whether a learned representation
> closes the gap inside our pipeline, and build our own if it does.
>
> 1. Write experiments/E071-... with the question and a keep/change/drop rule before any run.
>    Probes on a seeded subset of three cohort samples (binning only their contigs, with all
>    eight depth columns), without the pooled pass.
> 2. Probe: v0's graph, Leiden grid, selection and recruitment on SemiBin2's learned
>    embedding (rerun SemiBin2 on the three samples and keep its per-sample models) against
>    v0's TNF and depth at the same length floor; controls: a lower `depth_weight` and
>    SemiBin2's 2.5 kb floor; SemiBin2 itself on the same samples. Score with CheckM2 (NC, MQ,
>    Q) and rerun cand70 and miss70 per arm. Gate, written before the runs: the embedding
>    inside v0 must recover most of the clustering losses; otherwise stop and report where
>    the loss lies (graph, selection or recruitment).
> 3. If it passes: our own self-supervised encoder in `src/binner` (deep learning on CPU,
>    trained on each run's contigs: fragments of one contig as positives, augmentations
>    matched to real within-genome variation in depth and composition; SemiBin2's and
>    COMEBin's designs as references), as v0's features or beside them. Prefer the smallest
>    model that matches the probe, and measure its training time.
> 4. Check the winner on all three tiers: the full cohort (CheckM2, with and without the
>    pooled pass, E070's open Q3), the gold-standard suite (742 must hold) and the
>    real-assembly tier (Oral 73; marine, the holdout, once). CAMI purity guards what CheckM2
>    cannot see.
> 5. Apply the rule, write the verdict, docs and STATE, commit, push, and recommend the next
>    prompt.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for
> every number, Spot jobs that stop themselves, and ask before spending beyond the approval.
