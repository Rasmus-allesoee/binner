# State — 2026-12-11

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Twelve experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054–E056 (D033–D035): a reference-assisted taxonomy mode (Metabuli,
  GTDB R226) keeps on every dev site. It is v0's reference-assisted
  configuration, reported apart.
- E057–E058 (D036–D037): depth is the lever for twins.
- E059 (D038): no learned representation.
- E060 (D039): `binner depth`'s `sam` depth is the working depth.
- E061 (D040): selection is near its truth-free limit (S4 kept).
- E062 (D041): recruitment after selection.
- E063 (D042, D043): strain-aware fusion and the learned recruiter (numpy),
  the default.
- **E064 (D044): keep.** CAMI II marine is a dev site.
  - **The decision suite is GI and Oral (design), with marine the
    holdout.** Skin left it at the owner's request: 51% of its genomes are
    Oral's by sequence. It stays dev data for confirming strain-related
    mechanisms.
  - The default stands: 163 NC on marine against SemiBin2's 122.
  - Every M3 mechanism held there (S4 0, recruitment +8, union fusion +1,
    learned recruiter +9).
  - The network recruiter lost 3 NC to the linear one there (160 against
    163), so D042 stands.
  - The loss diagnosis on all four sites puts **fragmented genomes** first:
    1,096 need contigs under 500 bp (GI 36, Oral 346, Skin 170, marine
    544), and 148 more are reachable only from 500 bp.
  - Most of those genomes have no bin, so recruitment into existing bins
    reaches few of them (+16 below 500 bp).
- **The owner moved M3's milestone run back (2026-12-11):** keep improving
  NC first.

**The default (`configs/default.yaml`, D043):** v0 (D032), with:
- `dastool_tie_break: misfit`;
- `recruit: learned` and `recruit_fusion: union`.
- *Working depth (D039):* the cards' `files.depth_sam` (marine's card
  `depth` is the same table); pass it with `binbench run --depth
  data/<site>/depth-sam.tsv.gz`.
- *The product's depth step:* per sample, `strobealign -t T --use-index -r
  150 -p -U -N -1 --st 1.0 -M 200 ref.fa reads | binner depth sample --name
  S --separator C --out-prefix S`, then `binner depth merge`.

**Results** (NC on all contigs, with NC at ≥ 2 kb in brackets):

| Dev site | E062 (D041) | **Default (D043)** | SemiBin2 | Perfect bins |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal (design) | 182 | **188** (196) | 153 | 265 |
| Oral (design) | 237 | **244** (264) | 156 | 758 |
| Marine (holdout) | 153 (offline) | **163** (199) | 122 (139) | 775 (327) |
| **The suite** | 572 | **595** | 431 | 1,798 |
| Skin (outside the suite) | 213 | 217 (234) | 142 | 595 |

- Marine's runs, commit `899faa5`:
  - D032: `20261211T155812Z-1434ea`, 145 NC;
  - the default: `20261211T174612Z-54f10c`;
  - SemiBin2: `20261211T211259Z-be3221`;
  - perfect bins: `20261211T194915Z-469689`.
- Human default runs (E063): GI `20261210T191952Z-a74ca6`, Skin
  `20261210T194025Z-2c6339`, Oral `20261210T211926Z-53f5b3`.
- *Test references (E052, M2):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216. The test sites stay sealed.

## Tools and data

- **E064's tools (`experiments/E064-marine-dev-site/`):**
  - `losses.py`: loss classes of any logged run, including the classes not
    reachable from 1 kb;
  - `ceiling_all.py`: perfect recruitment from 1 kb, 500 bp and any length;
  - `genomes.py`: marine's lineage, novelty and abundance;
  - `suite.py`: site overlaps;
  - `summary.py`: the rule's tables;
  - `vm-e064.sh`: the VM modes: prep, depth, runs, semibin2, offline.
- **E061–E063's offline tools accept marine.** E061's `label()` maps it to
  `E064-sam`, and records whose config moved are redirected to
  `configs/e053.yaml` or `e063.yaml`.
- **Bucket:**
  - marine's dataset is in `binner/datasets/cami2-marine/` (contigs,
    truth, depth-sam, split_depth, setup/, mappings/, sources/);
  - its reads are in `binner/reads/marine/`;
  - E064's runs, per-sample classes and offline outputs are in
    `binner/runs/E064/`;
  - the human runs used for loss classes are in `binner/runs/E064/human/`.
- **Locally:** only `data/cami2-marine/{prepare.json,setup/}`. The marine
  data stay on the VM side; scratch folders as before.
- **Rust tools** (E059's `kmers`, E062's `seqtools`) build on the VM with
  conda-forge's Rust and cc (`vm-e064.sh` `build_tools`).

## Cloud

- **Two VMs, both TERMINATED, no job disks left.**
  - `dl-binner-cpu` (N2/E2/C2D, GPUs, pd-standard boot);
  - **`dl-binner-c3d` (new, E064):** C3D Spot is about 2.7 times cheaper
    per vCPU. Use `BINNER_VM=c3d scripts/gcp.sh run ...`. Shapes up to 16
    vCPUs: C3D's own regional quota is 24, and a bigger shape needs a quota
    increase (the owner's call).

  Both count against the 32-vCPU quota.
- **Jobs now keep the user's systemd manager lingering.** A closed SSH
  session killed a job's `gcloud` once; `docs/cloud.md` has the details.
- **E064 used about $5.7 of Spot time** (approved $12; every VM is stopped). The binner repo's VM
  jobs total about $81.
- **Standing:** boot disks $1.20 + $3.00/month; bucket about 479 GB (about
  $9.6/month).
- **Credits until 2027-01-12. Owner, before then:** set a budget alert;
  decide on the bucket and both boot disks.

## Next step

E065: bins for fragmented genomes from short contigs (plan.md target 9,
D044). It needs VM time; the prompt below approves up to $10 of Spot.

> Start M3's next experiment in the binner repo: E065, bins for fragmented
> genomes from short contigs (plan.md target 9; D044). By sending this
> prompt, the owner approves up to $10 of Spot VM time (C3D, `BINNER_VM=c3d`).
> Read STATE.md, AGENTS.md, docs/lessons.md (E059–E064), D038–D044 in
> docs/decisions.md, E064's note and tools (losses.py, ceiling_all.py,
> vm-e064.sh), and E062's universe and recruiter code.
>
> On the four dev sites, the largest loss class is fragmented genomes:
> - 1,096 genomes need contigs under 500 bp to reach 90% (GI 36, Oral 346,
>   Skin 170, marine 544);
> - 148 more are reachable only from 500 bp.
>
> Most have no bin, so recruitment into existing bins reaches few (+16 NC
> below 500 bp, +33 from 500 bp to 1 kb). On marine, every genome below
> 0.01% abundance is missed.
>
> 1. Write experiments/E065-... with the question and a keep/change/drop
>    rule before any run: the suite's NC against D043's 595 (GI and Oral to
>    design on, marine the holdout; D044), with Skin reported apart, and the
>    purity guard.
> 2. Diagnose first (truth only in the experiment folder). For contigs of
>    150–499 bp, 500–999 bp and 1–2.5 kb, how well do depth (ten plain and
>    ten EM columns) and composition separate genomes?
>    - Measure the kNN same-genome share and a truth-seeded clustering
>      oracle, by abundance band and site.
>    - Which of the class's genomes would a perfect grouping of short
>      contigs make NC?
>    - Only if raw features fall short, compare a learned fragment encoder
>      (CompleteBin-style views).
> 3. Then truth-free arms, if the oracle shows a signal:
>    - v0's graph and pool from 500 bp;
>    - a second graph and Leiden over the short contigs that no bin
>      explains, giving new candidates for selection;
>    - the learned recruiter below 500 bp.
>
>    At marine's scale (4.4 M contigs ≥ 500 bp, 18 M in all), write the kNN
>    and table steps in Rust where Python is too slow.
> 4. Run heavy steps as self-stopping Spot jobs on the C3D VM. Confirm a
>    winner end to end with logged runs, then apply the rule. Write the
>    verdict, docs and STATE, commit, push, and recommend the next prompt.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in
> `src/binner`, run ids for every number, Spot jobs that stop themselves, and
> ask before anything that costs real money beyond this approval.
