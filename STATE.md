# State — 2026-12-10

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Eleven experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054–E056 (D033–D035): a reference-assisted taxonomy mode (Metabuli,
  GTDB R226) keeps on every dev site. It is v0's reference-assisted
  configuration, reported apart, and joins M3's milestone run.
- E057–E058 (D036–D037): depth is the lever for twins.
- E059 (D038): no learned representation; raw features' errors are strains.
- E060 (D039): `binner depth`'s `sam` depth is the working depth (603 NC).
- E061 (D040): change; selection is near its truth-free limit (S4 kept).
- E062 (D041): keep. Recruitment after selection (fusion and a likelihood
  recruiter) with S4: 632 NC.
- **E063 (D042, D043): keep, the new default.**
  - *Strain-aware fusion:* a candidate joins the bin that the genome models
    prefer for most of its bp with it removed, and E062's fusion pairs join
    only if their per-assembly EM depth agrees.
  - *The learned recruiter:* a softmax regression of each sample's own bins,
    in numpy, gated by the likelihood test (agreement, depth typicality).
  - **+17 NC: 632 → 649** (694 at ≥ 2 kb), purity up on every site, the
    added bp 90–95% correct (the default's 66–87%). Logged end-to-end runs
    reproduce the offline numbers.
  - What it settled:
    - Fusion's marker rule refused 14–25 Mb of genuine pieces per site.
    - Plain depth cannot see strains; EM depth can.
    - The calibration's false accepts are poorly covered bins, not strain
      pairs, so grouped calibration lost.
    - **A linear softmax matched E062's network and was better calibrated:**
      the gain is discriminative training on the run's own bins, not depth.
      So no PyTorch in `src` (D042).

**The default (`configs/default.yaml`, D043):** v0 (D032), with:
- `dastool_tie_break: misfit`;
- `recruit: learned` and `recruit_fusion: union` (`configs/e063.yaml` holds
  the same settings).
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

| Dev site | `sam` (D039) | E062 (D041) | **E063, the default (D043)** | Taxonomy mode (D032 settings) |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal | 175 | 182 | **188** | 181 |
| Oral | 225 | 237 | **244** | 211 |
| Skin | 203 | 213 | **217** | 232 |
| **Three sites** | 603 (669 at ≥ 2 kb) | 632 (690) | **649 (694)** | 624 (702) |

- SemiBin2 gives 451 on the three dev sites (491 at ≥ 2 kb).
- *Published, for orientation (TaxVAMB 2026, at ≥ 2 kb, another
  evaluator):* GI 174, Oral 222–251, Skin 247. The default gives GI 196,
  Oral 264 and Skin 234 at ≥ 2 kb.
- *Test references (E052, M2):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216.

## Current best and in flight

- **Default runs (E063, label `E063-learned`, from commit `6d819d4`, clean):**
  GI `20261210T191952Z-a74ca6`, Skin `20261210T194025Z-2c6339`, Oral
  `20261210T211926Z-53f5b3` (649 NC; each equals the offline number).
  - D041's runs (632): GI `20261210T003819Z-c6103f`, Oral
    `20261210T012423Z-985434`, Skin `20261210T030855Z-9a160e`.
  - The `sam` runs (D039): GI `20261208T160347Z-6e755e`, Oral
    `20261208T220303Z-915f6f`, Skin `20261209T031447Z-1bf778`.
- E063's tools (`experiments/E063-learned-recruiter/`):
  - `base63.py` replays the recruiter step by step on S4's bins;
  - `arms63.py` holds the fusion and calibration arms;
  - `r2x.py` and `r2rules.py` are the PyTorch learned recruiter and its
    rules (`ml` environment);
  - `final63.py` runs the `src` recruiter on a logged run.
- Reference-assisted runs (D035): GI `20261205T133547Z-b76ad4`, Oral
  `20261205T134243Z-8e8524`, Skin `20261205T052636Z-07e846`.
- The test sites stay sealed until M3's milestone run. That job classifies
  them with Metabuli (D035; about $4) and makes their depth with `binner
  depth` (D039).
- **Nothing in flight.** The VM is TERMINATED, and no job disk is left.
- Bucket: `binner/runs/E060/` (4.4 GB); the `sam` tables are also under
  `binner/datasets/<site>/depth-sam.tsv.gz`.
- Local data, all ignored by Git (the Mac has about 12 GB free):
  - `data/`;
  - `scratch/E063/` (replay caches, fusion statistics, the PyTorch runs'
    outputs), `scratch/E062/` (universe caches, S4 bins), `scratch/E061/`,
    `scratch/E060/`, `scratch/E059/`, `scratch/E058/`, `scratch/E057/`.

  All can be regenerated.
- Rust tools build with `CARGO_HOME=scratch/E058/cargo
  CARGO_TARGET_DIR=scratch/E0NN/target pixi exec -s rust -- cargo build
  --release` in their folders (E062's `seqtools` is at
  `scratch/E062/target`; E063 uses it).
- Experiment scripts run from the repository root, with
  `.pixi/envs/default/bin/python` (or `.pixi/envs/ml/bin/python` for
  PyTorch); this avoids pixi's manifest warning.
- **Heavy jobs go to the VM (the owner, 2026-12-10).** Full dev-site runs,
  Oral-sized replays, trainings and end-to-end checks run as Spot VM jobs
  that stop themselves, not on the Mac. E063 spent about 9 hours on Mac runs
  (Oral swapped up to 18 GB), which made the Mac barely usable. The Mac is
  for code, tests and GI-sized checks.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; SSD quota 812 GB.
- The binner repo's VM jobs have used about $75 (E062 and E063: none; from
  E064 on, heavy steps run on the VM).
- Plan the remaining credits:
  - M3's milestone job: Metabuli, test-site mapping with `binner depth`,
    and runs; about $8–12;
  - a diverse dev site, if the owner approves. CAMI II marine is about 57 GB
    to download and about $12 of Spot time for preparation, depth, runs
    and the offline tools (estimated). Plant-associated is about 115 GB and about $15–20.
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 416 GB (about $8/month).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E064: a diverse dev site, CAMI II marine, then M3's milestone (plan.md
target 8). Every M3 gain was designed on three human CAMI II sites. Marine
stresses the binner differently. It needs the owner's approval for the
download and the VM time; sending the prompt below gives it.

> Start M3's next experiment in the binner repo: E064, a diverse dev site,
> CAMI II marine (plan.md target 8; D043, D042). By sending this prompt, the
> owner approves two things. First, downloading CAMI II marine's short-read
> data (10 samples: reads about 52 GB, per-sample gold-standard assemblies
> about 4.2 GB, setup about 0.9 GB, from
> frl.publisso.de/data/frl:6425521/marine/) to a Spot VM and the archive
> bucket. Second, about $12 of Spot VM time. Read STATE.md, AGENTS.md,
> docs/lessons.md (E060–E063), D039, D042 and D043 in docs/decisions.md,
> docs/benchmarks.md, docs/cloud.md, datasets/README.md and
> src/binbench/prepare.py.
>
> 1. Write `experiments/E064-...` with the question and a decision rule
>    before any run. Does E063's default beat SemiBin2 on marine? Does each
>    M3 mechanism keep its gain there: recruitment, union fusion, the
>    learned recruiter, and its linear-against-deep ablation? Marine
>    becomes a dev site (a card with `role: dev`).
> 2. Prepare it in one Spot VM job that stops itself, with a cost estimate
>    first:
>    - download and checksum the data;
>    - concatenate the per-sample assemblies and make split truth
>      (`binbench prepare`, extended for marine's file names);
>    - make the working depth with `binner depth` (D039);
>    - archive the results to the bucket.
> 3. On the VM (the same or a second Spot job), run v0 on the multi-split
>    protocol (E063's default, D041's and D032's) and SemiBin2 with its
>    recommended settings. Then run E063's offline tools on marine: the
>    step-by-step replay, the arms, and the learned recruiter, linear
>    against the network. Keep the Mac for code and small checks.
> 4. Apply the rule. Write the verdict, docs and STATE, commit, push, and
>    recommend the next prompt: M3's milestone on the sealed test sites,
>    or more work if marine shows a gap.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in
> `src/binner`, run ids for every number, Spot jobs that stop themselves,
> and ask before anything that costs real money beyond this approval.
