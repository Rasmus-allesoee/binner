# State — 2026-12-05

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Four experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054 (D033): perfect taxonomy has a large headroom, so M3 builds a
  reference-assisted taxonomy mode.
- E055 (D034): a real classifier keeps on Skin. v0 has that mode, off by
  default.
- E056 (D035): the mode keeps on Gastrointestinal and Oral, whose labels
  were never inspected. It is v0's reference-assisted configuration and
  joins M3's milestone run.

**v0** (`configs/default.yaml`, D032, reference-free):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.
- *Taxonomy mode* (`taxonomy_candidates: true`,
  `configs/e055-taxonomy.yaml`): one extra candidate per species and sample
  from a taxa file (`binner run --taxonomy`; the card's `taxonomy` file in
  the harness; `binner taxa --metabuli` writes it). Reference-assisted:
  reported apart, never the headline.

**Results so far** (NC on all contigs unless noted):

| Dev site | Reference-free (D032) | Taxonomy mode | Oracle species candidates (E054) |
| --- | ---: | ---: | ---: |
| Gastrointestinal | 168 | 181 (+13) | +21 |
| Oral | 202 | 211 (+9) | +16 |
| Skin | 194 | 232 (+38) | +79 |
| **Three sites** | **564** (631 at ≥ 2 kb) | **624** (702 at ≥ 2 kb) | |

- SemiBin2 gives 451 on the three dev sites (491 at ≥ 2 kb). MAM targets:
  v0 114 against 87.
- *Published, for orientation (TaxVAMB, at ≥ 2 kb, another evaluator):* GI
  174, Oral 222–251, Skin 247. The mode gives 189, 246 and 267.
- *Test references (E052, D030's default):* v0 250 NC on Airways +
  Urogenital against SemiBin2's 216. TaxVAMB reports 238 on Airways at
  ≥ 2 kb against v0's 163.

**E056** ([note](experiments/E056-taxonomy-all-sites/README.md)):
- *Rule:* H2 = +22 (keep needs 9), and neither site loses NC. Every
  secondary metric rises with it (MQ, multi-contig, fragment-required,
  assigned), and purity holds.
- *Labels:* 97.2–97.9% of species-labelled bp is consistent with the truth
  on all three sites (genus 99.2–99.9%). Split genome copies: GI 6%, Skin
  12%, Oral 21%, from strain-rich species (*N. meningitidis* 84 on Oral).
  Median species score 0.93–0.98: high reference overlap.
- *What it recovers:* mostly contaminated candidates and candidates that
  selection had passed over. Twins are untouched (1 of 167). Oral's misses
  are mostly twins (106 of 259).
- *Exploratory:* genus candidates gain on all three sites (+12 NC; +16 at
  ≥ 2 kb), so they need their own experiment before `src`. Label × cluster
  crossings (up to 345,000 extra candidates per site) and merging GTDB's
  split species add nothing.

**M3's remaining targets** (plan.md):
- twins via strain-aware depth (next);
- short contigs via recruitment or a better representation (CompleteBin
  was best at short contigs in the owner's thesis);
- genus candidates (small, cheap; own experiment);
- the last 42 long-contig pairs (join order, kNN reach).

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  - Dev runs: Oral `20261204T132329Z-b9b5db`, GI `20261204T130250Z-6a80b3`,
    Skin `20261204T130828Z-765515`.
  - MAM runs: `20261204T130213Z-4ba9f1`, `20261204T130303Z-3fe28e`,
    `20261204T130830Z-a975c0`.
- Reference-assisted: `configs/e055-taxonomy.yaml` (digest `7be186b74c51`).
  Runs: GI `20261205T133547Z-b76ad4`, Oral `20261205T134243Z-8e8524`, Skin
  `20261205T052636Z-07e846`.
- The test sites stay sealed until M3's milestone run. Their bins and pools
  are in the bucket only (`binner/runs/E052/`, `binner/baselines/`). The
  milestone job will also classify them with Metabuli (D035; about $4).
- Nothing in flight. The VM is stopped, and E056's job disk is deleted.
- Taxonomy files (classification, report, taxa file) of all three dev
  sites are in the bucket (`binner/datasets/<site>/taxonomy/`) and in
  `data/<site>/taxonomy/`. The cards name the taxa files with their sha256.
- Local data, all ignored by Git:
  - contigs and depth of Skin, GI and Oral in `data/` (about 3 GB);
  - `data/cami2-taxonomy/`: CAMI's metadata and taxdump, and the
    genome-taxonomy table, which is truth (about 425 MB);
  - caches and logs in `scratch/E050/`–`E056/` (safe to delete).
- Unresolved: spawned Leiden workers hung on the VM when started from
  experiment scripts (not from the pipeline). Experiment scripts use fork
  workers there, with per-phase timeouts.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated; fix it with a lockfile check.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; the region's SSD quota
  is 812 GB.
- The binner repo's VM jobs have used about $61. E056 cost about $3.80
  (Spot n2-highmem-32 at $1.26/hour for 2.6 h, plus the 800 GB job disk).
- Prices now come from Google's billing catalog API (docs/cloud.md), since
  the Spot price page is too large to fetch.
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 398 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of
  E051–E056, CAMI's taxonomy files (93 MB), the dev sites' taxonomy files
  (28 MB).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E057: strain-aware depth for composition twins (M3 target 3), the owner's
next upgrade after taxonomy. Twins are now the largest class of reachable
misses that taxonomy cannot reach. Measure the ceiling before building.

> Start M3's next experiment in the binner repo: E057, strain-aware depth
> for composition twins (M3 target 3). First read STATE.md, AGENTS.md,
> docs/lessons.md (E054–E056 sections), docs/plan.md (M3),
> docs/decisions.md (D033–D035), the E054 note with its twins.py and
> twins-<site>.json, and the E056 note.
> 1. Write experiments/E057 with the question and a keep/change/drop rule
> before any run. Twins are D032's largest class of reachable misses: 167
> pairs (106 on Oral), and the taxonomy mode recovered 1. E054 found them to
> be same-species strains with nearly identical depth profiles, likely from
> cross-mapping, since CAMI simulated each strain's abundance independently.
> 2. Measure the ceiling first, on the Mac where possible: do the twins'
> true per-sample abundances differ enough to separate them? Find a truth
> source in CAMI's store (CAMISIM's per-sample read-to-genome mappings, or
> abundance profiles), give sizes and ask me before downloading. Compare
> each missed twin pair's true and measured depth separation, as twins.py
> does.
> 3. If the ceiling is real: one Spot VM job (cost estimate first) that maps
> the mirrored reads (binner/reads/) of the three dev sites with full
> alignments and computes depths that resist cross-mapping: unique
> placements only (MAPQ), high-identity alignments only, and
> abundance-aware reassignment of multi-mapped reads (as Mora does). Score
> each on the twin diagnostic and on non-twin pairs (no harm), then put the
> best into v0 offline on the logged pools (replacing or beside the depth
> columns) and measure NC.
> 4. Verdict, docs, STATE; commit, push; recommend the next prompt.
> Research recent strain-resolution tools (for example StrainPGC, PanTax,
> Mora) for ideas.
