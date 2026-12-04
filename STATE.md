# State — 2026-12-04

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M2 is closed (D031): v0's lead over tier 1 holds on the sealed test
sites. M3 is open (plan.md).**
- *v0* (`configs/default.yaml`, D030): marker genes (SemiBin2's 107-family
  panel), z-scored TNF plus 4× log depth, per-sample split-and-cluster
  (kNN graph, 96-run Leiden grid, fixed seeds), contigs ≥ 200 kb and groups
  of long contigs (marker cannot-links) as candidates, DAS Tool selection
  with the size tie-break.
- *Dev (E051), multi-split Oral, GI, Skin:* 543 NC on all contigs against
  SemiBin2's 451; 611 against 491 at ≥ 2 kb; fragment-required 367 against
  323. MAM targets: 113 against 87.
- **E052** ([note](experiments/E052-m2-milestone/README.md)): the test
  sites Airways and Urogenital opened once (ten logged accesses, commit
  `8a9e91f`).
  - v0 250 NC on all contigs (125 + 125) against SemiBin2's 216 (116%;
    dev 120%); 299 against 228 at ≥ 2 kb; fragment-required 147 against
    136; purity 96% against 81–92%. VAMB 183, MetaBAT2 156, ceiling 1,043.
  - Every sanity check passed; our baselines land within 5–10% of their
    published numbers there.
  - NC from multi-contig bins is level (156 against 154): on unseen sites
    the lead is long contigs and purity, not grouping.
  - v0 is ahead of every published tool without taxonomy (its ratio to
    SemiBin2 equals GenomeFace's), but **TaxVAMB reports 238 on Airways
    at ≥ 2 kb against v0's 163**, and 247 on Skin (dev) against 212.
  - Runtime: v0 29 + 8 minutes alone on 32 vCPUs; SemiBin2 163 + 125
    sharing the machine.
- **M3's order** (plan.md, D031), each measured offline on the dev pools
  first:
  1. a combined SC + CS pool (+14 offline);
  2. cannot-links tolerating a few duplicated marker families (70 of 100
     lost long-contig pairs);
  3. composition twins (99) and short contigs (119): a better
     representation;
  4. the taxonomy question: a dev-only headroom diagnostic first (perfect
     species labels), then perhaps a real classifier. The reference
     database is the owner's decision. dl_binner's taxonomy post-processing
     gained almost nothing (E035–E040); the open question is labels
     inside clustering.

## Current best and in flight

- `configs/default.yaml` = `configs/e051-sc.yaml` (digest `d45935f0fe6d`).
  Dev runs: Oral `20261203T161907Z-62548f`, GI `20261203T144742Z-d165f6`,
  Skin `20261203T151254Z-9bbd47`. Test references (E052): run ids in the
  note and in both cards' history.
- The test sites stay sealed until M3's milestone run. Their bins and
  pools are in the bucket only (`binner/runs/E052/`, `binner/baselines/`);
  nothing local analyses them.
- Nothing in flight. The VM is stopped; E052's job disk is deleted.
- Local data: Skin, GI and Oral contigs (and Skin's depth) in `data/`,
  about 2.6 GB; `scratch/E050/` and `scratch/E051/` hold caches (safe to
  delete).
- Maintenance: pixi now warns that `pixi.toml`'s `system-requirements`
  table (line 61) is deprecated in favour of per-platform entries; it still
  works, but should be fixed with a lockfile check.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU. The binner repo's VM jobs
  have used about $46 (E052 about $3.3). D026: credits go to our binner,
  Spot for every job, external tools only when a claim needs them.
- Bucket about 398 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of E051 and
  E052.
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

M3's first experiment: v0's pool upgrade (M3 targets 1 and 2).

> Start M3's first experiment in the binner repo: E053, v0's pool upgrade on
> the multi-split dev sites: a combined split-and-cluster + cluster-and-split
> pool, and marker cannot-links that tolerate a few duplicated families
> (plan.md M3 targets 1–2, D031). First read STATE.md, AGENTS.md,
> docs/lessons.md (E049–E052 sections), docs/plan.md (M3), docs/decisions.md
> (D029–D031), the E050, E051 and E052 notes, and src/binner (pool, groups,
> cannot-links, selection).
> 1. Write experiments/E053 with the question, the mechanisms and the decision
> rule before any run: keep, change or drop on summed NC on all contigs over
> multi-split Oral, GI and Skin, with fragment-required at least D030's and
> no large loss at ≥ 2 kb or on any site or MAM target.
> 2. Measure offline first, on the Mac where the data allow (Skin's contigs and
> depth are local; E051's pools are in the bucket under binner/runs/E051/):
> (a) DAS Tool on the SC ∪ CS pools, to confirm the +14; (b) E050's long-contig
> groups rebuilt with cannot-links that allow up to t shared marker families
> (try a few t, absolute or relative to the group's markers): how many of the
> 100 lost long-contig pairs return, and what selection then recovers. Truth
> only in experiments/, never in src/binner.
> 3. Put the winners in src/binner on a branch exp/E053-slug, with config keys
> whose defaults keep D030's behaviour, tests, and `pixi run check` passing.
> Keep the cost of CS down (share features and markers with SC).
> 4. One Spot VM job on the three multi-split dev sites (and the MAM targets on
> the Mac), with a cost estimate first (docs/cloud.md).
> 5. Verdict, docs, STATE; commit, merge if kept, push; recommend the next
> prompt (M3's taxonomy headroom diagnostic, or twins and short contigs).
