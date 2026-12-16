# State — 2026-12-13

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**In flight (2026-12-16): E066, the virtual co-assembly on real assemblies**
(branch `exp/E066-real-assemblies`; note `experiments/E066-real-assemblies/README.md`,
whose "Plan after the diagnosis" fixes the arms before any NC run).
- Marine S0–S7 and Oral S6–S7 are assembled and labelled in the bucket
  (`vm-e066.sh` skips finished steps). The bulk job was preempted at marine S8.
- C3D Spot in us-central1-a was reclaimed nine times from 02:43 to 06:57 UTC on
  2026-12-16, every 25–30 minutes (shorter than one assembly). `dl-binner-c3d` was
  copied to **us-central1-f** (machine image `dl-binner-c3d-image`; `gcp.sh` and the
  ssh alias point there; docs/cloud.md). The old VM is stopped in us-central1-a;
  delete it and the image once the copy has finished jobs (ask the owner).
- Running: `20261216t060547z-e066-oral-prep` on the cpu VM as t2d-standard-16 Spot
  (Oral S8, S13–S15 done by 09:17 UTC, about 50 min per assembly on T2D; then concat, depth,
  split, ava, diag; done about 14:30 UTC), and `20261216t080634z-e066-marine-prep`
  on C3D in us-central1-f (c3d-highmem-16: marine S8, S9 asm and label, concat,
  depth, ava, diag; no `split`, as SemiBin2 on marine is dropped). A scratch loop
  relaunches each after a preemption (`scratchpad/retry.sh`, not committed).
- Order from here (all on C3D, one job after another; E066's "Scope and budget"):
  marine card (`card.py marine "<asm jobs>" MARINE_PREP_JOB`), then marine's
  `run:cami2-marine-megahit:e063:E066-d043` and `pass` exact as soon as marine's
  prep ends; Oral card, then Oral's arms on c3d-standard-16 (`run` D043, `pass`
  exact, `tolerant/autoA/10/nosr` for A = 2, 3, 5, 8, `auto3` with sample rules);
  freeze A by the rule; marine's tolerant pass; Oral's `semibin2` last.
- Budget: the owner left the cap to Claude (2026-12-16); it is **$12**. About
  $3.5 spent before the preps, about $4.8 for the preps (T2D costs about 2.5
  times C3D per assembly), about $2.3 for the arms. Dropped: SemiBin2 on marine
  and the co-assembly (reasons in the note).
- Found so far: exact linking reaches 1–2 more genome copies on real contigs
  (oracle: +25 Oral, +232 marine, subsets); a tolerant linker with own-sample
  contigs voting reaches part of it (marine 4 samples: 114 → 271 at ε 0.08; Oral
  2 samples: 30 → 41, capped by strains).

E065 is finished and merged into `main`.

## Where we are

**M3 is open (plan.md, D031).** Thirteen experiments are done.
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
- E063 (D042, D043): strain-aware fusion and the learned recruiter (numpy).
- E064 (D044): CAMI II marine is a dev site. The decision suite is GI and
  Oral (design), with marine the holdout; Skin is reported apart.
- **E065 (D045): keep. The virtual co-assembly joined the default.**
  - The contigs of all samples are merged into *pieces* along unambiguous
    exact overlaps (`src/binner/link.py`). v0 runs once more on the pieces,
    and each sample keeps the better version of a genome by marker quality
    (`src/binner/pooled.py`).
  - **The suite: 742 NC against 595** (GI 190, Oral 253, marine 299 against
    163). No genome lost; purity within 0.0044 or better. Skin +2. By the
    "real" count (one copy 90% sequenced) it is 627 against 595. End-to-end
    runs confirm every count on all four sites.
  - It adds half to four fifths of the run time (marine: 73 minutes on top of
    132 on 16 vCPUs).
  - Marine was a holdout for the settings, not for the idea: its truth had
    shown that perfect linking would help there.
  - *Contigs under 500 bp are not a target in their own right.* Genomes that
    need them were never 90% sequenced in any one sample (0 of 552 on the
    human sites, 9 of marine's 544). Only pooling samples makes them whole:
    289 of marine's 299 are, across their recovered copies.
  - **Marine's gain is a best case.** Gold-standard contigs have no errors. In
    simulation, one wrong base per 10 kb cuts linked pieces from 316 kb to 8
    kb, and one per kb to about 1 kb. Real assemblies are the next test.
- **The owner moved M3's milestone run back (2026-12-11):** keep improving
  NC first.

**The default (`configs/default.yaml` = `configs/e065.yaml`, D045):** v0 with:
- `dastool_tie_break: misfit`; `recruit: learned`; `recruit_fusion: union`;
- `pooled: joint`, `pooled_min_overlap: 31`, `pooled_single_min_bp: 2500`.
  It needs a multi-split input; with one sample the pass is skipped.
- *Working depth (D039):* the cards' `files.depth_sam`; pass it with
  `binbench run --depth data/<site>/depth-sam.tsv.gz`.
- *The product's depth step:* per sample, `strobealign -t T --use-index -r
  150 -p -U -N -1 --st 1.0 -M 200 ref.fa reads | binner depth sample --name
  S --separator C --out-prefix S`, then `binner depth merge`.

**Results** (NC on all contigs, with NC at ≥ 2 kb in brackets):

| Dev site | D043 | **Default (D045)** | SemiBin2 | Perfect bins |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal (design) | 188 (196) | **190** (196) | 153 | 265 |
| Oral (design) | 244 (264) | **253** (269) | 156 | 758 |
| Marine (holdout) | 163 (199) | **299** (254) | 122 (139) | 775 (327) |
| **The suite** | 595 | **742** | 431 | 1,798 |
| Skin (outside the suite) | 217 (234) | **219** (236) | 142 | 595 |

- End-to-end runs of the default (E065): GI `20261212T225611Z-73ae0d`, Oral
  `20261212T231000Z-b726e0`, Skin `20261213T000508Z-547525`, marine `20261212T232303Z-f2291a`.
- *Test references (E052, M2):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216. The test sites stay sealed.

## Tools and data

- **E065's tools (`experiments/E065-short-contig-bins/`):**
  - `common65.py`: loads a whole site at every length, and each genome copy's
    real coverage from its contig lengths;
  - `gains.py`: genomes won and lost against a run, by class, with the
    "real" counts (use it for every NC gain from now on);
  - `separability.py`, `report.py`: the neighbour and genome-model oracles;
  - `diagnose_marine.py`, `error_test.py`, `link_eval.py`: perfect linking,
    contig errors, link precision;
  - `pass_src.py`: the product's pooled pass on a logged run's bins;
  - `vm-e065.sh`: VM steps `sep`, `linker`, `pass`, `dry`, `score`, `run`,
    `residual`; `linker/`: the Rust prototype.
- E064's `losses.py`, `ceiling_all.py`, `summary.py` and E061–E063's offline
  tools were written for per-sample bins and are not tested with pooled bins,
  which span samples; `gains.py` splits them by sample.
- **Bucket:** E065's runs and bins in `binner/runs/E065/`; marine's dataset in
  `binner/datasets/cami2-marine/`; all sites' reads in `binner/reads/`;
  read classes in `binner/runs/E060/` and `E064/`.
- **Locally:** GI, Oral and Skin data; marine only as `prepare.json` and
  `setup/`.

## Cloud

- **Two VMs, both TERMINATED, no job disks left:** `dl-binner-cpu` (N2, E2,
  C2D, GPUs) and `dl-binner-c3d` (C3D, about 2.7 times cheaper per vCPU; at
  most 16 vCPUs per job). Use `BINNER_VM=c3d scripts/gcp.sh run ...`.
- **E065 used about $5 of Spot time** (approved $10). The binner repo's
  VM jobs total about $86.
- **Standing:** boot disks $1.20 + $3.00/month; bucket about 480 GB (about
  $9.6/month).
- **Credits until 2027-01-12. Owner, before then:** set a budget alert;
  decide on the bucket and both boot disks.

## Next step

E066: the virtual co-assembly on real assemblies (plan.md target 10, D045).

> Start M3's next experiment in the binner repo: E066, the virtual
> co-assembly on real assemblies (plan.md target 10; D045). By sending this
> prompt, the owner approves up to $10 of Spot VM time (C3D,
> `BINNER_VM=c3d`). No new downloads: the reads are mirrored in our bucket.
> Read STATE.md, AGENTS.md, docs/lessons.md (E060–E065), D039 and D043–D045
> in docs/decisions.md, E065's note and tools, `src/binner/link.py` and
> `src/binner/pooled.py`.
>
> E065's pooled pass took the suite from 595 to 742 NC, 136 of the 147 on
> marine. But CAMI's gold-standard contigs have no errors and exist from 1x
> coverage. In simulation, one wrong base per 10 kb already cuts linked
> pieces from 316 kb to 8 kb. Find out what the pass gives on contigs a real
> assembler makes, and make the linker tolerate what it meets there.
>
> 1. Write experiments/E066-... with the question and a keep/change/drop rule
>    before any run. The measure: NC against truth on the assembled contigs,
>    with the "real" counts (`gains.py`), purity, and runtime.
> 2. Prepare real assemblies on the VM from the mirrored reads: MEGAHIT per
>    sample for marine and for one human site (GI, or Oral if strains matter
>    more). Label each contig by aligning it to the gold-standard contigs
>    (genome, or unknown if chimeric or ambiguous), as a new dev card kind.
>    Make the `sam` depth. Start with two samples to time it.
> 3. Diagnose first: how often do real contigs of one genome from two samples
>    disagree, and how (substitutions, indels, ends, chimeras)? How many
>    genomes would perfect, exact and tolerant linking make reachable?
> 4. Then an error-tolerant linker: overlaps that allow a calibrated mismatch
>    rate, ends that are ambiguous only when the disagreement exceeds it, and
>    strains still kept apart. Compare no linking (D043), exact linking
>    (D045), tolerant linking, SemiBin2, and a real co-assembly of the pooled
>    reads, the standard alternative. Keep the gold-standard suite (742) as a
>    regression check.
> 5. Heavy steps as self-stopping Spot jobs. Apply the rule, write the
>    verdict, docs and STATE, commit, push, and recommend the next prompt
>    (likely a real cohort with CheckM2).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in
> `src/binner`, run ids for every number, Spot jobs that stop themselves, and
> ask before anything that costs real money beyond this approval.
