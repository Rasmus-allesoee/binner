# State — 2026-12-04

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031). Its first experiment, E053, is done (D032):
tolerant long-contig cannot-links joined the default, and cluster-and-split
was deleted.**
- *v0* (`configs/default.yaml`, D032): marker genes (SemiBin2's 107-family
  panel), z-scored TNF plus 4× log depth, per-sample split-and-cluster
  (kNN graph, 96-run Leiden grid, fixed seeds), contigs ≥ 200 kb and groups
  of long contigs as candidates (strict cannot-links and, beside them,
  cannot-links tolerating 4 duplicated marker families), DAS Tool selection
  with the size tie-break.
- *Dev, multi-split Oral, GI, Skin (E053):* 564 NC on all contigs (202,
  168, 194) against D030's 543 and SemiBin2's 451; 631 against 611 (and
  SemiBin2 491) at ≥ 2 kb; fragment-required 393 against 367 (SemiBin2
  323). MAM targets: 114 against 113 (SemiBin2 87). No extra runtime.
- **E053** ([note](experiments/E053-pool-upgrade/README.md)):
  - tolerant groups bring back 56 of the 70 long-contig genome–sample pairs
    the strict rule blocked; added beside the strict groups they beat
    replacing them;
  - CS candidates add only 3–4 NC on top (14 on the strict pool) for +102
    minutes on Oral (SC 30), so cluster-and-split is gone from `src/`;
  - still lost: 42 long-contig pairs (20 not kNN neighbours, 21 joined to
    another genome's group first by single linkage).
- *Test references (E052, D030's default):* v0 250 NC on all contigs on
  Airways + Urogenital against SemiBin2's 216; TaxVAMB reports 238 on
  Airways at ≥ 2 kb against v0's 163, and 247 on Skin (dev) against 212.
- **M3's remaining targets** (plan.md): composition twins (99) and short
  contigs (119), a better representation; the taxonomy question, first as
  a dev-only headroom diagnostic (perfect species labels); the reference
  database is the owner's decision.

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  Dev runs (VM job `20261204t130040z-e053`, commit `57f3e35`): Oral
  `20261204T132329Z-b9b5db`, GI `20261204T130250Z-6a80b3`, Skin
  `20261204T130828Z-765515`. MAM runs: `20261204T130213Z-4ba9f1`,
  `20261204T130303Z-3fe28e`, `20261204T130830Z-a975c0`.
- The test sites stay sealed until M3's milestone run. Their bins and pools
  are in the bucket only (`binner/runs/E052/`, `binner/baselines/`).
- Nothing in flight. The VM is stopped; E053's job disk is deleted.
- Local data: contigs and depth of Skin, GI and Oral in `data/` (about 3
  GB); `scratch/E050/`, `scratch/E051/` and `scratch/E053/` hold caches
  (safe to delete; E053's long-long kNN edges are there).
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  (line 61) is deprecated in favour of per-platform entries; it still
  works, but should be fixed with a lockfile check.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU. The binner repo's VM jobs
  have used about $47 (E053 about $0.8). D026: credits go to our binner,
  Spot for every job, external tools only when a claim needs them.
- Bucket about 398 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of E051–E053.
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

M3's taxonomy headroom diagnostic (M3 target 4). It is cheap and dev-only,
and it decides whether a reference database is worth its disk and cost
before anything else is built. Twins and short contigs (target 3) follow,
informed by it.

> Start M3's next experiment in the binner repo: E054, the taxonomy headroom
> diagnostic on the multi-split dev sites (plan.md M3 target 4, D031). First
> read STATE.md, AGENTS.md, docs/lessons.md (E051–E053 sections), docs/plan.md
> (M3), docs/decisions.md (D031–D032), the E051 and E053 notes, and src/binner
> (graph, pool, groups, selection).
> 1. Write experiments/E054 with the question and the decision rule before any
> run: how many more NC genomes (all contigs, summed over Oral, GI and Skin)
> could v0 (D032) recover with perfect species labels, and how large must
> that be to justify a real classifier (keep, change or drop)?
> 2. Find the species of every CAMI II genome (the datasets' metadata or the
> CAMI II taxonomy files; ask before any download outside our bucket). Truth
> and labels stay in experiments/, never in src/binner.
> 3. Measure offline on E053's logged dev runs, Mac first: oracle labels used
> (a) as cannot-links between kNN neighbours of different species before
> Leiden, (b) to split candidates by species, (c) to group long contigs. Also
> model a realistic classifier: labels only on contigs above a length, or only
> at genus level. Report which loss classes (twins 99, short-contig 119,
> contaminated 113, long-contig) each recovers.
> 4. Research what a real classifier would cost (for example MMseqs2 taxonomy
> with GTDB, as TaxVAMB uses, Kraken2 or Metabuli): index size, runtime,
> memory, and overlap of its references with the CAMI II genomes. The
> database choice is the owner's decision.
> 5. Verdict, docs, STATE; commit, push; recommend the next prompt (a real
> classifier on one dev site, or twins and short contigs).
