# State — 2026-12-04

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Two experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054 (D033): taxonomy has a large headroom, so M3 builds a
  reference-assisted taxonomy mode.

**v0** (`configs/default.yaml`, D032):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.

**Results so far:**
- *Dev, multi-split Oral, GI, Skin:* 564 NC on all contigs (202, 168, 194)
  against SemiBin2's 451; 631 against 491 at ≥ 2 kb; fragment-required 393
  against 323. MAM targets: 114 against 87.
- *Test references (E052, D030's default):* v0 250 NC on all contigs on
  Airways + Urogenital against SemiBin2's 216. TaxVAMB reports 238 on
  Airways at ≥ 2 kb against v0's 163, and 247 on Skin (dev) against 220.

**E054** ([note](experiments/E054-taxonomy-headroom/README.md)): perfect
labels from the truth, dev only.
- *Gains over 564:*
  - species labels on contigs ≥ 2 kb: +63 (Skin +34; Skin at ≥ 2 kb 220 →
    288);
  - genus labels on contigs ≥ 2 kb: +26;
  - species labels on every contig: +116.
  - The robust use is dropping kNN edges between different labels before
    Leiden. Label candidates and splits add at species level.
- *Twins:* 160 of the 167 missed twin pairs are same-species strains with
  near-identical depth (likely cross-mapping). Taxonomy fixes 2–4 of them;
  they need a strain-aware depth.
- *Reference leak:* labelling contigs with their genome's own NCBI taxid
  (what RefSeq-based classifiers can return on CAMI II) gives +245.
  - Taxonomy is therefore a separately reported, reference-assisted mode.
  - Prefer a GTDB species-representative database.
- *Research:*
  - Metabuli GTDB R226 species representatives: 378 GB.
  - RefSeq standard indexes: about 110 GB.
  - Kraken2 GTDB index: 644 GB.
  - No evidence that DNA language models separate strains.

**M3's remaining targets** (plan.md):
- the taxonomy mode (a real classifier next);
- twins via strain-aware depth;
- short contigs via label propagation or a better representation;
- the last 42 long-contig pairs (join order, kNN reach).

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  - Dev runs: Oral `20261204T132329Z-b9b5db`, GI `20261204T130250Z-6a80b3`,
    Skin `20261204T130828Z-765515`.
  - MAM runs: `20261204T130213Z-4ba9f1`, `20261204T130303Z-3fe28e`,
    `20261204T130830Z-a975c0`.
- The test sites stay sealed until M3's milestone run. Their bins and pools
  are in the bucket only (`binner/runs/E052/`, `binner/baselines/`).
- Nothing in flight. The VM is stopped, and every E054 job disk is deleted.
- Local data, all ignored by Git:
  - contigs and depth of Skin, GI and Oral in `data/` (about 3 GB);
  - `data/cami2-taxonomy/`: CAMI's metadata and taxdump, and the
    genome-taxonomy table, which is truth (about 425 MB);
  - caches in `scratch/E050/`, `E051/`, `E053/`, `E054/` (safe to delete).
- Unresolved: spawned Leiden workers hung on the VM when started from E054's
  script (not from the pipeline). Experiment scripts use fork workers there,
  with per-phase timeouts.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  (line 61) is deprecated; fix it with a lockfile check.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU.
- The binner repo's VM jobs have used about $53. E054 cost about $5.7, of
  which $3.1 went to three jobs that hung.
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 398 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of E051–E054,
  and CAMI's taxonomy files (93 MB).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E055: a real taxonomic classifier on Skin (M3 target 4, D033). **The owner
first chooses the database.** My recommendation is Metabuli with GTDB R226
species representatives (378 GB, on a temporary VM disk, not kept in the
bucket). The alternative is strain-aware depth for twins (M3 target 3).

> Start M3's next experiment in the binner repo: E055, a real taxonomic
> classifier on the Skin dev site, as a reference-assisted mode (D033). First
> read STATE.md, AGENTS.md, docs/lessons.md (E053–E054 sections), docs/plan.md
> (M3), docs/decisions.md (D032–D033), the E054 note and its headroom.py, and
> src/binner (graph, pipeline, selection).
> 1. Ask the owner to choose the reference database before any download
> (recommended: Metabuli with GTDB R226 species representatives, 378 GB, on a
> temporary VM disk; give size, cost and the overlap caveat), then write
> experiments/E055 with the question and the keep/change/drop rule before any
> run: real labels must recover most of E054's oracle gain on Skin (S2k: +34
> NC on all contigs).
> 2. On one Spot VM job (cost estimate first): classify Skin's contigs;
> measure label accuracy against CAMI's taxonomy (data/cami2-taxonomy) by rank
> and contig length; rerun E054's uses with the real labels, plus a label
> propagation from labelled to unlabelled contigs (kNN majority, as a
> Taxometer stand-in). Truth stays in experiments/.
> 3. If it keeps, design the src change: an optional labels input (a
> declared classifier output file) and a config key whose default keeps v0
> reference-free; report its numbers apart from the headline.
> 4. Verdict, docs, STATE; commit, push; recommend the next prompt
> (the taxonomy mode on all dev sites, or strain-aware depth for twins).
