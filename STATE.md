# State — 2026-12-25

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E076 is done (D060): the taxonomy mode recruits with its own labels.** Merged to `main`.
- *T-rec* (`binner.taxrecruit`, `taxonomy_recruit: true` in `configs/taxonomy.yaml`): after
  the genus split, each unbinned contig joins the nearest bin of its sample that shares its
  Metabuli species, unless it repeats the bin's markers, depth or sequence, or most of its
  neighbours lie elsewhere. Paired on seed 8: cohort 334 against 322 NC (held out 203 against
  200, MQ +20, Q +2.6%), Oral real 79 against 75 at purity −0.004; 1.4 minutes. minimap2 is
  now in the default environment.
- *The default is unchanged:* every truth-free recruiter failed Oral real's strain guard.
- *Short-fragment views* (`encoder_fragments`, off): modify; MQ and Q up, NC within the seed
  spread (cohort +2).
- E076 cost about $2.7 of its $8 (three C3D Spot jobs; one crashed in the run statistics after
  the stage, fixed in `d6337eb` with a test that forces a recruit).

## Where we are

**M3 is open (plan.md, D031).** Twenty-four experiments are done in this repo's M3.
- E053–E069 (D032–D049): selection, recruitment, the virtual co-assembly, real assemblies as
  a tier, references allowed, the genus split as `configs/taxonomy.yaml`.
- E070 (D050): on a real gut cohort SemiBin2 beat the old default 265 to 221 (representation).
- E071–E073 (D051–D055): our contrastive encoder, as a product stage, then two in-batch encoders
  per sample pooled as candidates: cohort 325 NC in 123 minutes.
- D056: recovery upgrades first; the M3 milestone once at the end (about $10 reserved; it
  starts by 2027-01-06 at the latest).
- **E074 (D057) and E075 (D058): cleaning dropped.** CheckM2 cannot judge contig removal (a
  perfect ordering stops at 73–75 NC on Oral real where exact removal gives 93), and no
  evidence separates the leftover look-alike contamination (supervised AUC at most 0.80 with
  the assembly graph, amino-acid usage, protein hits and Metabuli labels). Kept as tools:
  `checkm2-counts` (CheckM2 from per-contig counts in seconds) and MEGAHIT's graph rebuilt
  from final contigs.
- **E076 (D060): T-rec for the taxonomy mode, kept** (above).

**Configs.**
- **`configs/default.yaml` (= `e073-val-pool.yaml`, D055):** v0 on `features: encoder` with
  `encoder_loss: ntxent`, `encoder_members: 2`, `ensemble: pool`, 400 epochs, augmentation;
  Leiden resolutions [1, 5, 10, 30, 50]; the pooled pass; `recruit: learned`. Needs
  `--split-depth` (README).
- **`configs/taxonomy.yaml` (D049, D060):** the default plus `taxonomy_split: genus` and
  `taxonomy_recruit: true` (a test keeps them equal otherwise). Needs a taxa file.
- `configs/e072-promote.yaml` is D054's default (A0); `configs/e066.yaml` the pre-encoder one.

**Results** (NC; reference-assisted apart):

| Site | Old default (D046) | Taxonomy on old (D049) | SemiBin2 | **Default (D055)** | **Taxonomy mode (D060)** |
| --- | ---: | ---: | ---: | ---: | ---: |
| Real gut cohort, 8 samples (CheckM2) | 221 | 242 | 265 | **325** (323 with seed 8) | **334** (seed 8) |
| Oral, real assembly (purity guard) | 73 | 80 | 41 | **75** (70 with seed 8) | **79** (seed 8) |
| Marine, real assembly (holdout) | 90 | 89 | not run | not run | not run |
| Gold-standard suite | 742 | 751 | 431 | not run (milestone) | not run (milestone) |

Seed 8 runs (E076): the default `20261224T204607Z-f07d36` and `20261225T015454Z-2bf3f5`; the
mode `20261225T062408Z-09960c` and `20261225T055529Z-8767b8`. The genus split alone no longer
adds cohort NC on the encoder (322), but raises MQ, Q and Oral real's purity.

**Speed** (16 vCPUs, markers cached): cohort encoder 65 + binner 58 minutes; Oral real 30 + 26.
T-rec adds 1.4 and 0.6 minutes. SemiBin2 took 171 minutes on the cohort.

## Tools and data

- **E076 (`experiments/E076-recovery/`; `pixi run -e ml`):** `rec76.py` (recruiter ceilings),
  `enc76.py` (encoder trainings with fragment views, `--seed`), `chim76.py` (T-rec's arms),
  `prod76.py` (the product's recruiter on lib74 data), `score76.py`, `vm-e076.sh` (steps
  `run`, `runf`, `pre`, gates; caches encoder trainings in `binner/runs/E076/cache/`). The
  cohort card now lists its taxa file (Metabuli 1.2.0 + GTDB R226).
- **E075 (`experiments/E075-lookalike-evidence/`; `pixi run -e ml`):** `graph75.py` (each
  sample's MEGAHIT k141 graph from its final contigs, into `scratch/e075/graph-SITE.npz`),
  `evid75.py` (evidence added to E074's supervised test; `oral ARM T` exports bins),
  `mech75.py` (graph cleaning and completion), `sel75.py` (the selection's room), `near75.py`,
  `recheck75.py` (true-label and chimeric-contig ceilings).
  DIAMOND hit tables come from `binner/runs/E074/annot/`; MEGAHIT 1.2.10's osx-64 conda package
  provides `megahit_toolkit` (needs the default environment's `lib` on `DYLD_LIBRARY_PATH`).
- **E074 (`experiments/E074-gene-content-quality/`; run with `pixi run -e ml`, which holds
  lightgbm and h5py):** `annot74.py` and `vm-e074.sh` (genes and CheckM2's DIAMOND search once per
  dataset), `cm2.py` (`checkm2-counts`), `lib74.py` (a run's contigs, pieces, embedding, depth,
  gene content and truth, aligned; per-contig features relative to a bin), `reach74.py`,
  `clean74.py`, `diag74*.py`, `calls74.py`, `genus74.py` (genus or species labels of removed DNA),
  `export74.py` (pieces to a bins TSV for `binbench eval`). CheckM2 1.1.0's model files come from
  its GitHub release (tag 1.1.0, `checkm2/models` and `checkm2/data`) into `scratch/e074/`.
- **Bucket:** per-contig gene content for the cohort and Oral real (`binner/runs/E074/annot/`);
  E073's runs, bins, pools (`candidates.npz`) and embeddings (`binner/runs/E073/`); E072's encoder
  cache. Halves exist for the cohort, the probe, Oral real and marine real; the gold-standard and
  test cards have none yet.
- **Downloads to the Mac:** use `gcloud storage cat URL > file` for files over about 50 MB;
  `gcloud storage cp` stalls on this connection (sliced downloads).
- **Run log:** `results/runs.jsonl` (128 lines, 0.66 MB) plus closed parts
  `runs-2026-11.jsonl` and `runs-2026-12a.jsonl`; `binbench` reads them all. Close a new part
  before the active file passes 1 MB.

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D Spot c3d-highmem-16, about $0.24/h). Two 30 GB boot disks remain.
- **Spend:** E076 about $2.7; E075 none (Mac only); E074 about $0.2; E073 about $3.3. **Standing:** the bucket (about
  $11/month) and the boot disks ($4.20/month).
- **Credits until 2027-01-12.** About $10 reserved for the M3 milestone (last, D059; it starts
  by 2027-01-06 at the latest). The rest goes to recovery upgrades (recent ones cost $4–8).

## Next step

E077, the next recovery upgrade (plan.md target 21; D059), chosen by its evidence-limited
ceiling; the milestone (target 22) follows by 2027-01-06. Leading candidate: per-bin
reassembly from every sample's reads, the assembly stage no experiment has touched on real
data (E066: most real-assembly loss is there; E076: the cohort's missing DNA is in short
contigs). The reads are mirrored in `binner/reads/` (the cohort in `prjna820119/`).

> Start M3's next experiment in the binner repo: E077, the next recovery upgrade (plan.md
> target 21; D059). By sending this prompt the owner approves up to $8 of Spot VM time (C3D).
> Downloads of public tools, databases, model weights and datasets need no OK. Read STATE.md,
> AGENTS.md, docs/lessons.md (E066, E067, E070–E076), D055–D060 in docs/decisions.md, and
> E076's note.
>
> The default (D055) gives the real cohort 323–325 NC and Oral real 70–75; the taxonomy mode
> with T-rec (D060) 334 and 79. Recruiters for the default cannot be made strain-safe without
> labels (E076), and cleaning has no evidence (E074, E075). The stage no experiment has
> touched on real data is assembly: on CAMI's real assemblies most of the loss is there (E066),
> and the cohort's missing DNA sits in short contigs (E076). Find out whether reassembly
> recovers genomes, and build it if it does.
>
> 1. Shortlist candidates with a short research audit that looks beyond binners: per-bin
>    reassembly from the bin's reads in every sample (MetaWRAP's reassemble_bins, targeted
>    assemblers, read recruitment by the bin's contigs and their mates), and any stronger
>    idea; also a light reference that labels short contigs well enough to bring T-rec into
>    the default. Say where each one's genomes are lost now and how many.
> 2. Write experiments/E077-... with the bar a ceiling must clear before the checks run.
> 3. Measure ceilings cheaply first: reassembly on the near-miss bins (CheckM2 70–90%
>    complete, < 5% contaminated) of two cohort samples in one self-stopping Spot job,
>    scored by CheckM2 before and after, with Oral real's truth (contigs labelled by
>    alignment, E066) as the purity check; the light reference by T-rec with its labels.
>    If no candidate clears the bar, stop and report.
> 4. Build the best candidate behind a config key, with a keep/change/drop rule written before
>    the runs: the held-out cohort gain with new seeds decides, with Oral real's purity guard.
> 5. Apply the rule, write the verdict, docs and STATE, commit, merge, push, and recommend the
>    next upgrade or the milestone (it starts by 2027-01-06).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for every
> number, Spot jobs that stop themselves, and ask before spending beyond the approval.
