# State — 2026-12-24

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E075 is done: no evidence separates the look-alike contigs (drop, D058).** On Oral real (truth)
MEGAHIT's own assembly graph, amino-acid usage, protein-hit identity and even Metabuli's genus
and species labels raise the supervised separation of the default's leftover contamination from
0.746 to at most 0.804 (gate 0.90); the best truth NC is 77 against 75 (gate 85). Graph
completion and cleaning lose NC on Oral real and the cohort, and selection leaves no true NC in
the pool. The default is unchanged (D055, 325 NC). E075 ran on the Mac only: no cloud cost.
A recheck after the verdict (CAMI's true labels in place of Metabuli's; the near-miss bins'
extra DNA is 51% chimeric contigs) leaves every Oral-real ceiling at 77–78 against the gate's 85.
**Recommended next: the M3 milestone (E076), moved forward from "last" (D058).**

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
- **Credits until 2027-01-12.** About $10 for the M3 milestone (recommended next, D058; by
  2027-01-06 at the latest); the rest for one final upgrade chosen from what it shows.

## Next step

E076, the M3 milestone (plan.md target 20; D058 recommends it now). The alternative, if the
owner prefers another upgrade first, is a larger ensemble of diverse encoders (E073's union:
141 genomes on the probe against 125) or a learned recruiter's truth ceiling (D058).

> Start M3's milestone in the binner repo: E076, the M3 milestone run on the encoder default
> (plan.md target 20; D056, D058). By sending this prompt the owner approves up to $10 of Spot VM
> time (C3D). Downloads of public data, tools and databases need no OK. Read STATE.md, AGENTS.md,
> docs/benchmarks.md (protocol, suites, the milestone references from E052), D046, D049, D051 and
> D055–D058 in docs/decisions.md, E052's and E073's notes, and `configs/default.yaml` and
> `configs/taxonomy.yaml`.
>
> The default (D055: two in-batch encoders per sample, their clusters pooled) has run only on the
> real cohort (325 NC) and Oral real (75). Measure it, and the taxonomy mode on it, everywhere the
> milestone requires, once, from a clean commit.
>
> 1. Write experiments/E076-... before any run: what is run, the reference each number is compared
>    with (E052's test-site references, D046's gold-standard suite at 742, D055's dev results),
>    and what would decide the final upgrade (a gold-suite loss against the old default, a large
>    taxonomy-mode gain). Plan the jobs with a timeline (UTC and Danish time) and a cost estimate.
> 2. Inputs: the gold-standard cards (GI, Oral, marine) and the sealed test cards (Airways,
>    Urogenital, CAMI III toy gut holdout) need their halves' depth (`binner depth sample
>    --halves`) from their reads (mirrored in the bucket where E052 or earlier jobs put them; a
>    public CAMI download otherwise); map once, cache in the bucket, add to the cards.
> 3. Runs as self-stopping Spot jobs, with the encoder's trainings cached for reuse: the default
>    on the gold suite and on marine real (holdout, once); the taxonomy mode on the cohort and
>    Oral real (their taxa exist) and on gold sites with taxa; the sealed test sites with
>    `--milestone` from a clean commit (the default; the taxonomy mode only if its taxa exist).
> 4. Report NC (headline), MQ, purity, Q, assigned fraction and run time against the references;
>    for the cohort and Oral real, the taxonomy mode against the default (CheckM2 and truth).
> 5. Write the verdict, docs and STATE (benchmarks.md's milestone table), commit, merge, push, and
>    recommend the final upgrade from what the milestone shows, within the credits left.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for every
> number, Spot jobs that stop themselves, and ask before spending beyond the approval.
