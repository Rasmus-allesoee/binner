# State — 2026-12-06

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Six experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054 (D033): perfect taxonomy has a large headroom, so M3 builds a
  reference-assisted taxonomy mode.
- E055 (D034) and E056 (D035): a real classifier (Metabuli, GTDB R226)
  keeps on every dev site. It is v0's reference-assisted configuration and
  joins M3's milestone run.
- E057 (D036): EM over tied reads on the multi-split concatenation is
  dropped. Correct depth is the lever for twins (oracle +41 NC).
- E058 (D037): **per-assembly EM depth beside the card's depth keeps**: +16
  NC (564 → 580), and every site gains. It is M3's working depth on the
  multi-split dev sites. It enters the headline only through a truth-free
  depth step with stock tools (below).

**v0** (`configs/default.yaml`, D032, reference-free):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.
- *Working depth on the multi-split dev sites (D037):* the cards'
  `files.depth_card_asm_em`: the card's ten columns, then ten per-assembly
  EM columns. Pass it with `binbench run --depth data/<site>/depth-card-asm-em.tsv.gz`.
- *Taxonomy mode* (`taxonomy_candidates: true`,
  `configs/e055-taxonomy.yaml`): one extra candidate per species and sample
  from a taxa file. Reference-assisted: reported apart, never the headline.

**Results so far** (NC on all contigs unless noted):

| Dev site | Reference-free (D032) | + per-assembly EM depth (D037) | Taxonomy mode | Oracle depth (E057) |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal | 168 | 175 | 181 | 182 |
| Oral | 202 | 207 | 211 | 229 |
| Skin | 194 | 198 | 232 | 194 |
| **Three sites** | **564** (631 at ≥ 2 kb) | **580** (647) | **624** (702) | **605** (661) |

- SemiBin2 gives 451 on the three dev sites (491 at ≥ 2 kb). MAM targets:
  v0 114 against 87.
- *Published, for orientation (TaxVAMB, at ≥ 2 kb, another evaluator):* GI
  174, Oral 222–251, Skin 247.
- *Test references (E052):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216. TaxVAMB reports 238 on Airways at ≥ 2 kb against v0's 163.

**E058** ([note](experiments/E058-assembly-em-depth/README.md)):
- *Depth:* each sample's tied reads (E057's saved classes) go in full to
  every assembly holding a tied placement, and EM splits them inside it. A
  standalone Rust tool (`asm-em/`) matches E057's numpy within 3 × 10⁻⁸ and
  is about 20× faster.
- *Gate on the Mac, before any VM time:* beside raised the kNN same-genome
  share by 0.027–0.042 per site, replacing by 0.003–0.014. The runs
  followed: beside +16 NC, replacing −2.
- *Why it works:* the ratio of the card's depth (a read split over every
  assembly's copy) to the per-assembly depth (the whole read per assembly)
  says in how many assemblies a sequence occurs, which a genome's contigs
  share. EM adds a little; on GI it alone separates twins.
- Still open toward the oracle's +41: ties by alignment score, bin-informed
  EM, a non-redundant pan-assembly.

**M3's remaining targets** (plan.md): short contigs (recruitment or a
better representation); twins beyond E058 (depth steps or a
representation); genus candidates (own experiment); the last 42
long-contig pairs. **Required before M3's milestone:** the truth-free depth
step (E058's note): `binner depth` reads stock strobealign's SAM with
secondary alignments and writes the card + per-assembly EM columns, checked
first on one sample's exact inputs.

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  D032 dev runs: Oral `20261204T132329Z-b9b5db`, GI
  `20261204T130250Z-6a80b3`, Skin `20261204T130828Z-765515`. MAM runs:
  `20261204T130213Z-4ba9f1`, `20261204T130303Z-3fe28e`,
  `20261204T130830Z-a975c0`.
- Working-depth runs (E058 beside, same config): GI
  `20261206T135630Z-96eba0`, Oral `20261206T123118Z-145df8`, Skin
  `20261206T132519Z-a311b2`.
- Reference-assisted: `configs/e055-taxonomy.yaml` (digest `7be186b74c51`).
  Runs: GI `20261205T133547Z-b76ad4`, Oral `20261205T134243Z-8e8524`, Skin
  `20261205T052636Z-07e846`.
- The test sites stay sealed until M3's milestone run. That job also
  classifies them with Metabuli (D035; about $4) and, if the depth step
  exists, makes their per-assembly depth (D037).
- Nothing in flight. The VM is TERMINATED; E058's job disk is deleted.
- Bucket: E057's per-sample `aemb/` (equivalence classes) and run folders
  in `binner/runs/E057/<site>/`; E058's depth tables and run folders in
  `binner/runs/E058/<site>/`; the kept tables also in
  `binner/datasets/<site>/depth-card-asm-em.tsv.gz`.
- Local data, all ignored by Git:
  - `data/`: contigs, depth and the kept depth tables of Skin, GI and Oral
    (about 3.8 GB);
  - `data/cami2-taxonomy/`: CAMI's metadata, taxdump, the genome-taxonomy
    table and E057's true abundances (truth);
  - `scratch/E058/`: Skin's and Oral's classes (4.1 GB, also in the
    bucket), per-sample asm-em outputs (1.7 GB) and tables (0.6 GB);
    `scratch/E057/` (0.9 GB). All safe to delete; the Mac has about 19 GB
    free.
- `asm-em` builds with `CARGO_HOME=scratch/E058/cargo
  CARGO_TARGET_DIR=scratch/E058/target pixi exec -s rust -- cargo build
  --release` in `experiments/E058-assembly-em-depth/asm-em/`.
- Download from the bucket through `scripts/gcp.sh gcloud storage ...`
  (macOS blocks gcloud's own crc32c helper; docs/cloud.md).
- Unresolved: spawned Leiden workers hung on the VM when started from
  experiment scripts; experiment scripts use fork workers there. E058's VM
  runs took 35–60% longer than D032's, mostly in Leiden, in both variants
  (E057's Oral runs also varied, 1,159–1,520 s): machine variance, not
  checked.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; the region's SSD quota
  is 812 GB.
- The binner repo's VM jobs have used about $67. E058 cost about $2.00
  (Spot n2-standard-32 for 2.1 h, 100 GB pd-balanced), plus about $0.70 of
  downloads to the Mac.
- Plan the remaining credits: M3's milestone job (Metabuli, test-site
  mapping and runs, about $5–10) and GPU work for a learned representation
  both need them before 2027-01-12. Mac-only work can wait past that date.
- Prices come from Google's billing catalog API (docs/cloud.md).
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 407 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of
  E051–E058, CAMI's taxonomy files, the dev sites' taxonomy files.
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E059: a learned representation, the deep learning the project is for. It
needs GPU credits that expire on 2027-01-12, while the depth step and the
other cheap targets can run on the Mac. Do it measured first: E044 found
dl_binner's embedding no better than raw features on contigs ≥ 2.5 kb, so
it must win where raw features fail (short contigs, twins).

> Start M3's next experiment in the binner repo: E059, a learned
> representation for v0 (deep learning), measured first. Read STATE.md,
> AGENTS.md, docs/lessons.md (E044, "What helped", E057–E058), docs/plan.md
> (M3 target 3), D037, and dl_binner's contrastive learner
> (`../dl_binner/src/dl_binner/multiview/` and `bootstrap/`, read only).
> 1. Research first: how the newest open-source binners learn their
> representation (COMEBin, SemiBin2, GenomeFace, CompleteBin, SCGBinner,
> DCVBin, McDevol, QuickBin, and anything newer): inputs, augmentations,
> losses, and which ones help short contigs or strains. A pretrained
> model's training genomes must be declared and their overlap with CAMI's
> recorded.
> 2. Diagnose on the Mac: where do raw features' kNN neighbours fail on the
> working depth (`files.depth_card_asm_em`), by contig length band and by
> E054's loss class (short-contig, twin, contaminated)? Name the target a
> representation must hit.
> 3. A cheap ceiling: a small supervised metric-learning model, trained on
> half of a site's genomes and scored on the other half with the kNN
> diagnostic (truth only in this diagnostic, never in src/binner). If it
> cannot beat raw features where we lose, stop.
> 4. If it can: a self-supervised encoder (contrastive views from
> sub-fragments and depth noise, marker cannot-links as negatives), trained
> per dataset on a Spot GPU, with a cost estimate and a keep/change/drop
> rule written first. Held to M2's rule (it must beat raw features on the
> kNN diagnostic), then NC in v0 on the three multi-split dev sites against
> 580.
> Test on the exact input structure before VM time (the E058 gate). Follow
> AGENTS.md's hard rules (sealed test data, truth never in src/binner, run
> ids for every number, Spot jobs that stop themselves, ask before anything
> that costs real money or downloads external data).
