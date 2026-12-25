# State — 2026-12-25

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E076 is running: T-rec, label recruitment for the taxonomy mode (branch `exp/E076-recovery`).**
- Short-fragment views for the encoder: **modify** on the VM (cohort NC +2, held out +1, MQ +6,
  Q +0.5% with seed 8; keep needs +6 NC or MQ +10 / Q +1%). `encoder_fragments` stays off.
- Iteration 8 (split-depth chimera filter) failed; iteration 9 (T-rec + neighbourhood
  majority) passed the Mac gate. Built as `binner.taxrecruit` (`taxonomy_recruit`, off by
  default; minimap2 joins the default environment); the product reproduces the tested arm
  exactly: cohort 319 -> 326 NC (held out 191 -> 198), Oral real 75 at purity 0.8405.
**In flight: VM job `20261225t055217z-e076-trec2`** (C3D Spot, started 05:52 UTC, cap 5 h):
`configs/e076-taxrec-s8.yaml` on Oral real, then the cohort, each paired with its own bins
without T-rec's additions (`pre` step); rule in E076's note. The first job
(`20261225t041703z-e076-trec`) crashed in the run statistics after the stage (fixed in
`d6337eb`). Expected end about 08:15 UTC (09:15 Danish time), about $0.6. Wait with
`BINNER_VM=c3d scripts/gcp.sh wait JOB`.

## Where we are

**M3 is open (plan.md, D031).** Twenty-three experiments are done in this repo's M3.
- E053–E069 (D032–D049): selection, recruitment, the virtual co-assembly, real assemblies as
  a tier, references allowed, the genus split as `configs/taxonomy.yaml`.
- E070 (D050): on a real gut cohort SemiBin2 beat the old default 265 to 221 (representation).
- E071–E073 (D051–D055): our contrastive encoder, as a product stage, then two in-batch encoders
  per sample pooled as candidates: cohort 325 NC in 123 minutes.
- D056: recovery upgrades first; the M3 milestone once at the end (about $10 reserved; it
  starts by 2027-01-06 at the latest).
- **E074 (D057): a contig-level cleaner, dropped.**
  - *Diagnosis:* 60 default cohort bins are > 90% complete but ≥ 5% contaminated by CheckM2
    (SemiBin2 36); our 107-marker estimate sees under 5% for most of them.
  - *Tool:* `checkm2-counts` (`cm2.py`) scores any contig set with CheckM2 1.1.0's models from
    per-contig counts: 98% NC agreement with CheckM2 on the cohort, 753 bins in 6 seconds.
  - *Truth on Oral real:* CheckM2-judged removal loses true NC (selection −4, cleaning −12, −15);
    even with a perfect contig ordering CheckM2 stops at 73–75 NC where exact removal gives 93.
    The truth ceiling for removing known foreign contigs is +4 (unknown ones too: +18).
  - *Information:* supervised on truth, gradient boosting 0.75 and a set network 0.79 AUC.
    Synthetic contamination from neighbouring clusters is too easy (0.997, through depth).
  - *Real data:* about half of what selection removes from cohort bins is the bin's own
    species (Metabuli labels; on Oral real they track truth).

- **E075 (D058): new evidence for look-alike contigs, dropped.**
  - *Graph:* MEGAHIT's k141 graph is the final contigs' 141-base end joins (`graph75.py`,
    identical to `contig2fastg 141`); only 12–23% of contigs ≥ 1 kb have a join, and joins cross
    genomes about half the time (propagation precision 38–45% by truth, 47–58% own genus).
  - *Separability (Oral real, truth, AUC from 0.746):* graph 0.769, amino-acid usage 0.745,
    protein-hit identity 0.749, Metabuli labels 0.784, all 0.804. On the cohort other-genus
    contigs are already separable (0.889); the look-alike part is unknown and same-genus DNA.
  - *Selection room (truth):* none of 21 missed CheckM2-NC pool candidates is a true NC genome.
  - GenomeFace (only a 2.8 GB CUDA conda package, empty GitHub) and paired-end links were skipped
    by their pre-registered conditions.

**Configs.**
- **`configs/default.yaml` (= `e073-val-pool.yaml`, D055):** v0 on `features: encoder` with
  `encoder_loss: ntxent`, `encoder_members: 2`, `ensemble: pool`, 400 epochs, augmentation;
  Leiden resolutions [1, 5, 10, 30, 50]; the pooled pass; `recruit: learned`. Needs
  `--split-depth` (README).
- **`configs/taxonomy.yaml` (D049):** the default plus `taxonomy_split: genus` (a test keeps
  them equal). Not yet scored on the encoder.
- `configs/e072-promote.yaml` is D054's default (A0); `configs/e066.yaml` the pre-encoder one.

**Results** (NC; reference-assisted apart):

| Site | Old default (D046) | Taxonomy on old (D049) | SemiBin2 | D054 (A0) | **Default (D055)** |
| --- | ---: | ---: | ---: | ---: | ---: |
| Real gut cohort, 8 samples (CheckM2) | 221 | 242 | 265 | 309 | **325** |
| Oral, real assembly (purity guard) | 73 | 80 | 41 | 71 | **75** |
| Marine, real assembly (holdout) | 90 | 89 | not run | 88 (E071) | not run |
| Gold-standard suite | 742 | 751 | 431 | not run | not run (milestone) |

**Speed** (16 vCPUs, markers cached): cohort encoder 65 + binner 58 minutes (A0 98 + 42);
Oral real 30 + 26 (A0 121 + 21). SemiBin2 took 171 minutes on the cohort.

## Tools and data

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
- **Run log:** `results/runs.jsonl` (115 lines, 0.55 MB) plus closed parts
  `runs-2026-11.jsonl` and `runs-2026-12a.jsonl`; `binbench` reads them all. Close a new part
  before the active file passes 1 MB.

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D Spot c3d-highmem-16, about $0.24/h). Two 30 GB boot disks remain.
- **Spend:** E075 none (Mac only); E074 about $0.2; E073 about $3.3. **Standing:** the bucket (about
  $11/month) and the boot disks ($4.20/month).
- **Credits until 2027-01-12.** About $10 reserved for the M3 milestone (last, D059; it starts
  by 2027-01-06 at the latest). The rest goes to recovery upgrades (recent ones cost $4–8).

## Next step

E076, a recovery upgrade (plan.md target 20; D059). The candidate is chosen inside E076 by its
evidence-limited ceiling, not in advance; the milestone (target 21) follows the upgrades.

> Start M3's next experiment in the binner repo: E076, the next recovery upgrade (plan.md target
> 20; D059). By sending this prompt the owner approves up to $8 of Spot VM time (C3D). Downloads
> of public tools, databases, model weights and datasets need no OK. Read STATE.md, AGENTS.md,
> docs/lessons.md (E067, E070–E075), D051–D059 in docs/decisions.md, and E073's and E075's notes
> (E075's recheck included).
>
> The default (D055) gives the real cohort 325 NC and Oral real 75. E074 and E075 closed the
> near-miss routes: no evidence repairs the near-complete bins (Oral real's ceilings are 77–78),
> so more NC must come from genomes we now recover poorly or not at all. Choose the upgrade by
> what the evidence can reach, then build it.
>
> 1. Shortlist candidates from our evidence and a research audit that looks beyond binners
>    (E073's diverse-encoder union, a learned recruiter for completion, label refinement for the
>    taxonomy mode, and anything new). For each, say where its genomes are lost now (assembly,
>    eligibility, representation, clustering, selection) and how many there are.
> 2. Write experiments/E076-... with the bar a ceiling must clear before the checks run.
> 3. Measure each candidate's evidence-limited ceiling on the Mac: a model fitted on truth on
>    Oral real (and the cohort by `checkm2-counts` where it applies), using only the evidence
>    the mechanism would see; check label oracles for leaks (E075's recheck). Report NC, MQ, Q
>    and purity. If no candidate clears the bar, stop and report.
> 4. Build the best candidate behind a config key, with a keep/change/drop rule written before
>    the runs: the held-out cohort gain with new seeds decides (E073's lesson), with Oral real's
>    purity guard. If the candidate targets a property our tiers lack, say so and weigh adding a
>    dataset (D059).
> 5. Apply the rule, write the verdict, docs and STATE, commit, merge, push, and recommend the
>    next upgrade or the milestone (it starts by 2027-01-06).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for every
> number, Spot jobs that stop themselves, and ask before spending beyond the approval.
