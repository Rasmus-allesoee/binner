# State — 2026-12-09

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Eight experiments are done.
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
  NC (564 → 580). It is M3's working depth on the multi-split dev sites.
- E059 (D038): a learned representation is dropped for now. Raw features'
  errors are strains. A follow-up (2026-12-08) found VAMB 5.0.4's latent
  space no better than raw features on Gastrointestinal either.
- **E060 (D039): the truth-free depth step keeps, on Gastrointestinal and
  Oral.**
  - `binner depth` streams stock strobealign 0.20's SAM (`-N -1 -M 200`)
    and keeps each pair's placements tied at the best alignment score. It
    writes the 1/n and per-assembly EM columns (the `sam` depth).
  - v0 gives Oral 225 NC against 207 and Gastrointestinal 175 against 175:
    H3₂ = +18 on the two sites, keep.
  - On Oral, strain neighbours fall by 9% and the other wrong neighbours by
    20%. Gastrointestinal's near-identical twins (99.5% shared 31-mers) do
    not move.
  - It maps 3–8× slower than `--aemb`; the alignment scores are the gain.
  - `binner depth` is the product's depth step and is merged.
  - The owner stopped Skin's mapping (2 of 10 samples done). Skin decides
    whether `sam` replaces D037's working depth.

**v0** (`configs/default.yaml`, D032, reference-free):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.
- *Working depth on the multi-split dev sites (D037):* the cards'
  `files.depth_card_asm_em`. Pass it with
  `binbench run --depth data/<site>/depth-card-asm-em.tsv.gz`.
- *The product's depth step (D039):* per sample, `strobealign -t T
  --use-index -r 150 -p -U -N -1 --st 1.0 -M 200 ref.fa reads | binner depth
  sample --name S --separator C --out-prefix S`, then `binner depth merge`.
  The GI and Oral tables are in the bucket
  (`binner/runs/E060/<site>/depth-sam.tsv.gz`).
- *Taxonomy mode* (`taxonomy_candidates: true`,
  `configs/e055-taxonomy.yaml`): reference-assisted, reported apart.

**Results so far** (NC on all contigs unless noted):

| Dev site | Reference-free (D032) | Working depth (D037) | `sam` depth (D039) | Taxonomy mode | Oracle depth (E057) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gastrointestinal | 168 | 175 | 175 | 181 | 182 |
| Oral | 202 | 207 | **225** | 211 | 229 |
| Skin | 194 | 198 | not run | 232 | 194 |
| **Three sites** | **564** (631 at ≥ 2 kb) | **580** (647) | — | **624** (702) | **605** (661) |

- SemiBin2 gives 451 on the three dev sites (491 at ≥ 2 kb). MAM targets:
  v0 114 against 87.
- *Published, for orientation (TaxVAMB, Nat. Biotechnol. 2026, at ≥ 2 kb,
  another evaluator):* GI 174, Oral 222–251, Skin 247. v0 with `sam` gives
  Oral 257 at ≥ 2 kb.
- *Test references (E052):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216.

**Where v0 loses now** (working depth, E060's `next_targets.py`): 375
reachable genomes are missed against 580 recovered. By class:
- short-contig 124;
- contaminated 110 (a candidate holds > 90% of the genome, mixed with a
  genome of different composition);
- twin 80;
- in pool, not selected 33;
- mid-contig 17, long-contig 11.

SemiBin2 recovers 37 of these 375, VAMB 23 and MetaBAT2 24. None of them
recovers a short-contig loss, and only VAMB one twin. What they recover
lies in "in pool, not selected" and "contaminated".

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  D032 dev runs: Oral `20261204T132329Z-b9b5db`, GI
  `20261204T130250Z-6a80b3`, Skin `20261204T130828Z-765515`.
- Working-depth runs (E058 beside): GI `20261206T135630Z-96eba0`, Oral
  `20261206T123118Z-145df8`, Skin `20261206T132519Z-a311b2`.
- `sam`-depth runs (E060): GI `20261208T160347Z-6e755e`, Oral
  `20261208T220303Z-915f6f`; `card+sam-em`: GI `20261208T162727Z-e2f17a`,
  Oral `20261208T222630Z-8cc1d2`.
- Reference-assisted: `configs/e055-taxonomy.yaml`; runs GI
  `20261205T133547Z-b76ad4`, Oral `20261205T134243Z-8e8524`, Skin
  `20261205T052636Z-07e846`.
- The test sites stay sealed until M3's milestone run. That job classifies
  them with Metabuli (D035; about $4) and makes their depth with `binner
  depth` (D039).
- **Nothing in flight.** The VM is TERMINATED, and no job disk is left.
- **Open decision (owner): Skin's `sam` depth.** Eight samples left to map
  plus one v0 run: about 4 hours, about $4. `vm-e060.sh rest BUDGET sam 200
  cami2-skin` resumes from the bucket. Skin's twins are the most distinct
  of the three sites (78% shared 31-mers), so it is the site most likely to
  gain. A Skin loss of no more than 3 against 198 makes `sam` the working
  depth (D039).
- Bucket additions: `binner/runs/E060/` (4.4 GB) holds per-sample classes
  and depth for GI and Oral, Skin's S1 and S13, the merged tables, and the
  v0 run folders.
- Local data, all ignored by Git (the Mac has about 12 GB free):
  - `data/`: contigs, depth and the kept depth tables of Skin, GI and Oral;
  - `scratch/E060/` (about 1.2 GB): GI's per-sample outputs and tables,
    Oral's tables and S6's classes, speed logs, a 1M-pair slice;
  - `scratch/E059/` (k-mer counts, loss classes, VAMB's GI run), plus
    `scratch/E058/` and `scratch/E057/`. All safe to delete.
- Rust tools build with `CARGO_HOME=scratch/E058/cargo
  CARGO_TARGET_DIR=scratch/E059/target pixi exec -s rust -- cargo build
  --release` in their folders.
- Experiment scripts needing PyTorch run in the `ml` environment.
- Download from the bucket through `scripts/gcp.sh gcloud storage ...`.
- E059's and E060's diagnostics must run from the repository root.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; SSD quota 812 GB.
- The binner repo's VM jobs have used about $72 (E060: about $5.10).
- Plan the remaining credits: Skin's `sam` depth if the owner wants it
  (about $4), M3's milestone job (Metabuli, test-site mapping with `binner
  depth` and runs, about $8–12), and E061's end-to-end check (about $2).
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 412 GB (about $8/month).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E061: recover the genomes v0's pool already holds, through selection and
candidate surgery (plan.md target 5). It works on the binning tool itself,
as the owner asked, and offline on logged pools first.

> Start M3's next experiment in the binner repo: E061, recover the genomes
> v0's candidate pool already holds — selection and candidate surgery
> (plan.md target 5; D022, D039). Read STATE.md, AGENTS.md,
> docs/lessons.md (E045, E050, E053, E059, E060), D022 and D039 in
> docs/decisions.md, `src/binner/select.py`, and E060's note ("Next") with
> its `next-targets.json`. Under the working depth, 375 reachable genomes
> are missed; 143 of them are already more than 90% together in some
> candidate (33 "in pool, not selected", 110 "contaminated"). SemiBin2,
> VAMB and MetaBAT2 recover none of the short-contig losses, and what they
> recover lies in these two classes.
> 1. Write `experiments/E061-...` with the question and a keep/change/drop
> rule before any run. Work offline on the logged pools of the
> working-depth runs, on the Mac (replaying selection on a run's pool
> reproduces its bins, E050). Code that wins goes to `src/binner` on a
> branch `exp/E061-...`.
> 2. Diagnose first (truth only in the experiment folder). For each "in
> pool, not selected" genome: what selection took instead, and why it
> ranked higher (marker quality of the winner against the NC candidate).
> Also each pool's truth-assisted selection ceiling (E045's `ceiling.py`).
> For each "contaminated" genome: its best candidate's partner (bp share,
> contig lengths, duplicated marker families), and whether an oracle split
> by TNF, depth or markers would leave an NC part.
> 3. Then truth-free mechanisms, each added beside the current pool and
> selection and measured offline on all three dev sites:
>    - selection: a score aimed at the NC thresholds, a CheckM2-based
>      estimate (as Binette; D022's revisit), and a global choice (an
>      integer program, for example HiGHS through scipy, or beam search)
>      against DAS Tool's greedy pick;
>    - candidate surgery, added as extra candidates: SemiBin2's
>      marker-seeded k-means split (k = the median family count; worth
>      44–80 NC per site to SemiBin2) in TNF-only, depth-only and combined
>      spaces; marker-driven recursive Leiden (resolution raised per
>      candidate until marker duplication falls, E023's idea rebuilt);
>      QuickBin-style leave-one-out purification; CompleteBin's rule that
>      drops short contigs carrying redundant markers.
>
>    Research newly released tools for further mechanisms first.
> 4. If a variant wins offline, confirm it end to end with logged runs
> (the Mac, or one Spot VM job with a cost estimate). Apply the rule (2%
> of the baseline), write the verdict, docs and STATE, commit, push, and
> recommend the next prompt.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in
> `src/binner`, run ids for every number, Spot jobs that stop themselves,
> and ask before anything that costs real money or downloads external
> data.
