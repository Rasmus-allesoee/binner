# State — 2026-12-09

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Nine experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054–E056 (D033–D035): a reference-assisted taxonomy mode (Metabuli,
  GTDB R226) keeps on every dev site. It is v0's reference-assisted
  configuration, reported apart, and joins M3's milestone run.
- E057–E058 (D036–D037): depth is the lever for twins; per-assembly EM
  beside the card's depth gave +16 NC (564 → 580).
- E059 (D038): no learned representation for now. Raw features' errors
  are strains, and VAMB's latent space is no better.
- **E060 (D039): `binner depth` is the product's depth step, and its
  `sam` depth is the working depth on all three dev sites.** Skin
  confirmed it on 2026-12-09 (203 NC against 198): 603 NC, +23 against
  580. It maps 3–8× slower than `--aemb`.
- **E061 (D040): change.** Selection and candidate surgery were measured
  offline on the `sam` runs' pools. The best truth-free variant gains +7
  NC (603 → 610; GI 0, Oral +2, Skin +5): SemiBin2's split in TNF plus S4,
  where exact marker ties go to the version that fits v0's kNN graph
  better. Purity rises on every site, but +7 is below the +12 keep bar,
  so nothing enters `src`. S4 alone gives +5 and gains on every site; it
  stays a candidate to bundle with a later change to bins. What it
  settled:
  - Selection is near its truth-free limit: what it loses are exact marker
    ties between versions of a genome. Ranking marker-estimated NC
    candidates first, greedily or by integer program, loses on Skin.
  - Cleaning has a +91 truth ceiling, but even true labels let v0's
    features separate only a quarter (Oral) to a tenth (Skin) of the
    contaminated mixtures. Recursive Leiden adds nothing, and marker-only
    purification collapses purity.
  - Read pairs do not link contigs on CAMI's gold-standard assemblies
    (0.01–0.04% of pairs, mostly across genomes).

**v0** (`configs/default.yaml`, D032, reference-free):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.
- *Working depth on the multi-split dev sites (D039):* the cards'
  `files.depth_sam`. Pass it with
  `binbench run --depth data/<site>/depth-sam.tsv.gz`.
- *The product's depth step (D039):* per sample, `strobealign -t T
  --use-index -r 150 -p -U -N -1 --st 1.0 -M 200 ref.fa reads | binner depth
  sample --name S --separator C --out-prefix S`, then `binner depth merge`.
- *Taxonomy mode* (`taxonomy_candidates: true`,
  `configs/e055-taxonomy.yaml`): reference-assisted, reported apart.

**Results so far** (NC on all contigs unless noted):

| Dev site | Reference-free (D032) | D037 depth | `sam` depth (D039) | E061 best, offline | Taxonomy mode | Oracle depth (E057) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gastrointestinal | 168 | 175 | 175 | 175 | 181 | 182 |
| Oral | 202 | 207 | **225** | 227 | 211 | 229 |
| Skin | 194 | 198 | **203** | 208 | 232 | 194 |
| **Three sites** | **564** (631 at ≥ 2 kb) | **580** (647) | **603** (669) | 610 (677) | **624** (702) | **605** (661) |

- SemiBin2 gives 451 on the three dev sites (491 at ≥ 2 kb). MAM targets:
  v0 114 against 87.
- *Published, for orientation (TaxVAMB, Nat. Biotechnol. 2026, at ≥ 2 kb,
  another evaluator):* GI 174, Oral 222–251, Skin 247. v0 with `sam` gives
  257 on Oral and 228 on Skin at ≥ 2 kb.
- *Test references (E052):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216.

**Where v0 loses now** (`sam` depth, E061's classes): 352 reachable
genomes are missed against 603 recovered. By class: short-contig 137,
contaminated 93, twin 62, "in pool, not selected" 34, mid-contig 18,
long-contig 8. Perfect recruitment of unbinned contigs would add +69 NC
(≥ 1 kb) or +100 (≥ 500 bp) (E059, on D037's runs).

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  D032 dev runs: Oral `20261204T132329Z-b9b5db`, GI
  `20261204T130250Z-6a80b3`, Skin `20261204T130828Z-765515`.
- **Working-depth runs (`sam`, D039):** GI `20261208T160347Z-6e755e`, Oral
  `20261208T220303Z-915f6f`, Skin `20261209T031447Z-1bf778`. D037's runs:
  GI `20261206T135630Z-96eba0`, Oral `20261206T123118Z-145df8`, Skin
  `20261206T132519Z-a311b2`.
- Reference-assisted: `configs/e055-taxonomy.yaml`; runs GI
  `20261205T133547Z-b76ad4`, Oral `20261205T134243Z-8e8524`, Skin
  `20261205T052636Z-07e846`.
- E061's offline tools (`experiments/E061-selection-surgery/`): `common.py`
  loads a run's pool, features and truth; `variants.py` replays any
  selector on any pool; `selection.py` holds S1–S5 and `Misfit`.
  Replaying DAS Tool reproduces every logged run exactly.
- The test sites stay sealed until M3's milestone run. That job classifies
  them with Metabuli (D035; about $4) and makes their depth with `binner
  depth` (D039).
- **Nothing in flight.** The VM is TERMINATED, and no job disk is left.
- Bucket: `binner/runs/E060/` (4.4 GB) holds per-sample classes and depth
  for all three sites and the v0 run folders. The `sam` tables are also
  under `binner/datasets/<site>/depth-sam.tsv.gz`.
- Local data, all ignored by Git (the Mac has about 19 GB free):
  - `data/`: contigs, truth and the depth tables, `depth-sam.tsv.gz`
    included;
  - `scratch/E061/` (1.8 GB): kNN graphs and loss classes per site;
  - `scratch/E060/` (1.5 GB): GI's per-sample classes and tables, Oral's
    tables and S6's classes, speed logs;
  - `scratch/E059/` (k-mer counts used by E061, loss classes, VAMB's GI
    run), plus `scratch/E058/` and `scratch/E057/`. All can be
    regenerated.
- Rust tools build with `CARGO_HOME=scratch/E058/cargo
  CARGO_TARGET_DIR=scratch/E059/target pixi exec -s rust -- cargo build
  --release` in their folders.
- Experiment scripts needing PyTorch run in the `ml` environment.
- Download from the bucket through `scripts/gcp.sh gcloud storage ...`.
- E059's, E060's and E061's scripts must run from the repository root.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; SSD quota 812 GB.
- The binner repo's VM jobs have used about $75 (E060: about $8.50; E061:
  none).
- Plan the remaining credits: M3's milestone job (Metabuli, test-site
  mapping with `binner depth`, and runs: about $8–12), and E062's
  end-to-end check if a recruiter wins (about $2).
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 416 GB (about $8/month).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E062: complete bins with short contigs, recruitment under the `sam` depth
(plan.md target 6, D040). It is the largest measured headroom, and it works
on the binning tool itself.

> Start M3's next experiment in the binner repo: E062, complete v0's bins
> with short contigs (recruitment) under the `sam` working depth (plan.md
> target 6; D038, D040). Read STATE.md, AGENTS.md, docs/lessons.md (E059,
> E060, E061), D038 and D040 in docs/decisions.md, E059's note (its
> recruitment ceiling and `recruit_oracle.py`, `recruit_check.py`) and
> E061's note and tools (`common.py`, `variants.py`). Under `sam`, 352
> reachable genomes are missed, and short-contig is the largest class
> (137). Perfect recruitment of unbinned contigs gave +69 NC (≥ 1 kb) and
> +100 (≥ 500 bp) on D037's runs, but E059's nearest-centre recruiter
> placed only 9–42% of its bp correctly, mostly into strains' bins.
> 1. Write `experiments/E062-...` with the question and a keep/change/drop
> rule before any run. Work offline on the logged `sam` runs, on the Mac.
> 2. Diagnose first (truth only in the experiment folder): the recruitment
> ceiling under `sam` (≥ 1 kb, and from 500 bp, which needs those contigs'
> depth and k-mers), and the old recruiter's precision under `sam`. Where
> do wrong recruits go: strains, same genus, other genomes, or genomes
> without a bin?
> 3. Then a truth-free likelihood recruiter. Each selected bin is a genome
> model: reads per sample proportional to contig length times the bin's
> abundance (Poisson or negative binomial over the ten samples), and the
> bin's 4-mer composition as a multinomial. A contig joins a bin only if
> that bin explains it far better than every other bin and an "unbinned
> genome" background, with calibrated rejection. Compare against the
> distance recruiter and against published recruiters (QuickBin's
> residue, CompleteBin v4's short-contig handling). Research newly released
> tools first. Use the
> [October 21, 2026 CompleteBin preprint](https://www.biorxiv.org/content/10.1101/2025.04.20.649691v4.full).
> 4. If a recruiter wins offline, put it in `src/binner` behind a config
> key on a branch `exp/E062-...`, together with E061's S4 tie-break if the
> two combine. Confirm end to end with logged runs (the Mac, or one Spot
> VM job with a cost estimate), apply the rule, write the verdict, docs and
> STATE, commit, push, and recommend the next prompt.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in
> `src/binner`, run ids for every number, Spot jobs that stop themselves,
> and ask before anything that costs real money or downloads external
> data.
