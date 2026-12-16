# State — 2026-12-13

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E066 status (2026-12-16, end of session — usage limit):** every run is done and logged;
the rule says **keep** (Oral real 60 → 73 NC, marine real 55 → 88, none lost, purity equal
or up, suite 742 by construction; SemiBin2 on Oral real 41, run `20261216T223434Z-2b970d`).
`configs/default.yaml` = `configs/e066.yaml` (`pooled_tolerance: 8`) on the branch.
**Left to do:** E066's verdict section, D046 in docs/decisions.md, the INDEX line, this
file's rewrite with the next prompt (a modern-read check on 3–4 marine samples, then a
real cohort with CheckM2; a learned linker using abundance as the DL candidate), then
`pixi run check`, merge into `main`, push. Optional: binbench's SemiBin2 runs 2 samples
at once on 16 vCPUs (`threads // 6`); memory allows 4 with staggered starts (~1.5 h saved).
All VMs are TERMINATED with no job disks. Spend about $11 of the $12 cap.

**Earlier in flight (2026-12-16): E066, the virtual co-assembly on real assemblies**
(branch `exp/E066-real-assemblies`; note `experiments/E066-real-assemblies/README.md`,
whose "Plan after the diagnosis" fixes the arms before any NC run).
- Both real assemblies are done, with cards: `cami2-marine-megahit` and
  `cami2-oral-megahit` (dev; truth by alignment; `sam` depth; Oral also split depth).
  Full-site diagnosis is in the note: exact linking reaches 4 (Oral) and 7 (marine)
  more genome copies than none, the oracle 290 and 924 more.
- C3D Spot in us-central1-a was reclaimed nine times from 02:43 to 06:57 UTC on
  2026-12-16, every 25–30 minutes (shorter than one assembly). `dl-binner-c3d` was
  copied to **us-central1-f** (machine image `dl-binner-c3d-image`; `gcp.sh` and the
  ssh alias point there; docs/cloud.md). The old VM is stopped in us-central1-a;
  delete it and the image once the copy has finished jobs (ask the owner).
- Running (a scratch loop relaunches each after a preemption, `scratchpad/retry.sh`):
  - `20261216t124058z-e066-marine-arms` on C3D (c3d-standard-16, us-central1-f; a
    c3d-highmem-16 try was reclaimed after an hour and the shape then stocked out):
    marine `run` D043 (`E066-d043`), then `pass` exact (`E066-exact`).
  - `20261216t135256z-e066-oral-arms` on the cpu VM (c2d-standard-16, in parallel to
    save about 3 hours; C3D is half the price per vCPU, billing catalog 2026-12-16):
    Oral `run` D043, `pass` exact, `tolerant/autoA/10/nosr` for A = 3, 5, 2, 8
    (`E066-a3` ...), and `auto3` with sample rules (`E066-a3sr`).
- Next: freeze A by the rule (most NC on Oral with purity ≥ exact − 0.01; ties to
  the smaller A); marine's tolerant pass (`pass:cami2-marine-megahit:E066-d043:aA:
  tolerant/autoA/10/nosr`); Oral's `semibin2`; gains66 on both sites; verdict.
- Budget: the owner left the cap to Claude (2026-12-16); it is **$12**. About $8.6
  spent when both preps ended; the arms add about $2.5. Dropped: SemiBin2 on marine
  and the co-assembly (reasons in the note).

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
