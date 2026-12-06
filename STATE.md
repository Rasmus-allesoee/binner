# State — 2026-12-07

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Seven experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054 (D033): perfect taxonomy has a large headroom, so M3 builds a
  reference-assisted taxonomy mode.
- E055 (D034) and E056 (D035): a real classifier (Metabuli, GTDB R226)
  keeps on every dev site. It is v0's reference-assisted configuration and
  joins M3's milestone run.
- E057 (D036): EM over tied reads on the multi-split concatenation is
  dropped. Correct depth is the lever for twins (oracle +41 NC).
- E058 (D037): per-assembly EM depth beside the card's depth keeps: +16
  NC (564 → 580). It is M3's working depth on the multi-split dev sites,
  and enters the headline only through a truth-free depth step with stock
  tools.
- E059 (D038): **a learned representation is dropped for now.** Raw
  features' wrong neighbours are mostly other strains of the same species
  (86% GI, 70% Skin, 73% Oral), and no learned metric of TNF/k-mers, depth
  and length beats raw features on held-out species. No cloud money spent.

**v0** (`configs/default.yaml`, D032, reference-free):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.
- *Working depth on the multi-split dev sites (D037):* the cards'
  `files.depth_card_asm_em` (the card's ten columns, then ten per-assembly
  EM columns). Pass it with `binbench run --depth data/<site>/depth-card-asm-em.tsv.gz`.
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

**E059** ([note](experiments/E059-learned-representation/README.md)):
- *Diagnosis (working depth):* raw features' kNN share is 0.88 (GI), 0.64
  (Skin), 0.69 (Oral). Their errors are strains, also in E051's short-,
  mid- and long-contig loss classes. TNF alone finds 0.27–0.42 of the right
  neighbours, depth alone 0.42–0.81. Contigs under 2.5 kb hold only 3–14%
  of the missed bp.
- *Ceilings:* supervised metric learning on half the species, scored on the
  other half:
  - from scratch it loses 0.02–0.06 to raw features;
  - started at raw features with a soft-kNN loss (NCA) it never leaves epoch
    0 by validation (best test epoch +0.004 at most);
  - labels on every genome's long contigs do not help short contigs.
- *Headroom found:* perfect recruitment of v0's unbinned contigs into their
  genome's bin gives +69 NC (≥ 1 kb; +100 from 500 bp). A nearest-centre
  recruiter gets about +3, with 9–42% precision, because of strains.
- *Research:* COMEBin and SemiBin2 learn from sub-fragment views. GenomeFace
  and CompleteBin are pretrained on reference genomes, so they would be
  reference-assisted on CAMI II. QuickBin learns a pairwise judge. No paper
  shows strain separation by representation.

**M3's remaining targets** (plan.md):
- **Strain separation by depth (next, E060):** the truth-free depth step
  with ties by alignment score. Required before M3's milestone anyway
  (D037). `binner depth` reads stock strobealign's SAM with secondary
  alignments and writes the card + per-assembly EM columns. It is checked
  first on one sample's exact inputs, with E059's `diagnose.py` as the gate
  (the strain share of wrong neighbours must fall).
- **Then bin completion:** recruitment of unbinned and sub-kilobase contigs
  (+69 to +100 NC ceiling), possibly as a learned, bin-supervised
  classifier (D038).
- Genus candidates (own experiment); the last 42 long-contig pairs;
  bin-informed EM; selection losses ("in pool, not selected": 33, 20 and 18
  pairs).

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
- Nothing in flight. The VM is TERMINATED.
- Bucket: E057's per-sample `aemb/` (equivalence classes) and run folders
  in `binner/runs/E057/<site>/`; E058's depth tables and run folders in
  `binner/runs/E058/<site>/`; the kept tables also in
  `binner/datasets/<site>/depth-card-asm-em.tsv.gz`.
- Local data, all ignored by Git:
  - `data/`: contigs, depth and the kept depth tables of Skin, GI and Oral
    (about 3.8 GB);
  - `data/cami2-taxonomy/`: CAMI's metadata, taxdump, the genome-taxonomy
    table and E057's true abundances (truth);
  - `scratch/E059/`: k-mer counts (2.8 GB; remade in 20 s per site by
    `kmers/`), loss classes and neighbour caches;
  - `scratch/E058/` (6.4 GB: Skin's and Oral's classes, also in the bucket;
    asm-em outputs and tables) and `scratch/E057/` (0.9 GB). All safe to
    delete; the Mac has about 20 GB free.
- Rust tools build with `CARGO_HOME=scratch/E058/cargo
  CARGO_TARGET_DIR=scratch/E059/target pixi exec -s rust -- cargo build
  --release` in `experiments/E058-assembly-em-depth/asm-em/` or
  `experiments/E059-learned-representation/kmers/`.
- Experiment scripts needing PyTorch run in the `ml` environment
  (`pixi run -e ml python ...`; CPU PyTorch 2.13, D038).
- Download from the bucket through `scripts/gcp.sh gcloud storage ...`
  (macOS blocks gcloud's own crc32c helper; docs/cloud.md).
- Unresolved: spawned Leiden workers hung on the VM when started from
  experiment scripts; experiment scripts use fork workers there. E058's VM
  runs took 35–60% longer than D032's, mostly in Leiden (machine variance,
  not checked).
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; the region's SSD quota
  is 812 GB.
- The binner repo's VM jobs have used about $67; E059 used none.
- Plan the remaining credits: E060's mapping (one small check, then one
  Spot job for the 30 dev samples) and M3's milestone job (Metabuli,
  test-site mapping and runs, about $5–10). No GPU work is planned now
  (D038). GPUs are rarely free in our zone, and CPU Spot is the default.
- Prices come from Google's billing catalog API (docs/cloud.md).
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 407 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of
  E051–E058, CAMI's taxonomy files, the dev sites' taxonomy files.
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E060: the truth-free depth step with ties by alignment score. It is
required before M3's milestone (D037), and it attacks the error E059
found (strains). It also decides whether bin completion (+69 NC ceiling)
can work.

> Start M3's next experiment in the binner repo: E060, the truth-free
> depth step with ties by alignment score (E058's plan; D037, D038). Read
> STATE.md, AGENTS.md, docs/lessons.md (E057–E059), D036–D038, E058's note
> ("How the depth enters the product") and E059's note (step 2 and its
> `diagnose.py`).
> 1. Write `experiments/E060-...` with the question and a keep/change/drop
> rule before any run. The candidate is `binner depth` in `src/binner`
> (branch `exp/E060-...`). It reads stock strobealign 0.20's SAM with
> secondary alignments (`-N`) per sample against the ten-assembly
> concatenation, streamed with no BAM kept. It keeps each read pair's
> placements with the best alignment score (`AS`), groups them by assembly,
> and writes the card's 1/n column and the per-assembly EM column (E058's
> EM in numpy or numba, with the Rust `asm-em` as the reference).
> 2. Check on the exact inputs first: map one Gastrointestinal sample (a
> small Spot VM or the Mac, with a cost estimate). Compare it with E057's
> classes for that sample: classes agreeing, depth differences, and how
> often the `-M`/`-N` caps bind. Then run E059's `diagnose.py` on a depth
> table using the new column for that sample: does the strain share of
> wrong neighbours fall?
> 3. If the gate passes: one Spot VM job maps all 30 dev samples, makes the
> depth with `binner depth`, runs v0 beside the card's depth (as D037),
> logs every run id, and applies E057/E058's H3 rule against 580.
> 4. Write the verdict, docs and STATE; commit, push; recommend the next
> prompt. If strains separate better, the next is bin completion
> (recruitment of unbinned and sub-kilobase contigs; E059 measured a +69
> to +100 NC ceiling), possibly as a learned, bin-supervised classifier.
> Follow AGENTS.md's hard rules: sealed test data, truth never in
> `src/binner`, run ids for every number, Spot jobs that stop themselves,
> and ask before anything that costs real money or downloads external
> data.
