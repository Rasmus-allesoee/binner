# E056 — The taxonomy mode on all three dev sites: Metabuli on Gastrointestinal and Oral

Status: running · Verdict: —
Branch: none (no src change) · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

## Question

Does v0's reference-assisted taxonomy mode (D034) gain on Gastrointestinal
and Oral, whose labels were never inspected? The mode adds species
candidates from Metabuli with GTDB R226, with `configs/e055-taxonomy.yaml`
unchanged.

E055 chose the mode on Skin as the best of 18 combinations, after
inspecting Skin's labels against the truth. Its +38 NC therefore favours
Skin, and E055's rule named this experiment as the check.

What to expect, from E054's oracle (species candidates on every contig,
perfect labels):

| Site | D032 NC (all contigs) | Oracle species candidates |
| --- | ---: | ---: |
| Gastrointestinal | 168 | +21 |
| Oral | 202 | +16 |
| Skin | 194 | +79 (real labels in E055: +38) |

If real labels reach the same share as on Skin (48%), Gastrointestinal and
Oral together would gain about 18. Oral shares 313 of Skin's 610 genomes,
but Oral's contigs were never classified or inspected.

## Plan

Written before any classification (2026-12-05).

**Classification.** As E055 (`vm-e055.sh`), with two changes:
- **Database.** Metabuli 1.2.0, database `gtdb226`: 378 GB, fetched once
  for both sites onto a temporary pd-ssd job disk, deleted with it and
  never stored in the bucket.
- **Command.** `classify --seq-mode 3 --lineage 1` with defaults
  otherwise, plus:
  - `--match-per-kmer 8` from the start. On Skin, Metabuli's first chunk
    overflowed its match buffer and it raised the setting to 8 itself,
    which wasted part of a pass. Setting it from the start gives every
    site the same effective setting.
  - `--max-ram` from the VM's memory: 88% of it, which was 110 GiB on
    E055's VM.
- **Machine: n2-highmem-32** (32 vCPUs, 256 GB) rather than
  n2-standard-32 (128 GB).
  - Each pass reads the whole database (about 10.5 minutes on Skin, the
    disk's speed), so the runtime is set by the number of passes. Twice
    the RAM halves them.
  - If no Spot n2-highmem-32 is available, the job runs on n2-standard-32,
    and `--max-ram` follows the machine.
- **Query:** each site's eligible contigs (≥ 1 kb, v0's floor):
  - Gastrointestinal: 154,716 contigs, 1.82 Gbp;
  - Oral: 541,954 contigs, 2.40 Gbp.
- **Outputs, per site:**
  - the classification and Metabuli's report, as on Skin;
  - the taxa file from `binner taxa --metabuli`;
  - all three go to `binner/datasets/<site>/taxonomy/`, and the cards name
    the taxa file.

**Runs.** `binbench run --config configs/e055-taxonomy.yaml --label
E056-taxa` on Gastrointestinal and Oral, in the same job. They are compared
with D032's logged runs, which use the same pool without species
candidates:
- Gastrointestinal: `20261204T130250Z-6a80b3`, 168 NC;
- Oral: `20261204T132329Z-b9b5db`, 202 NC.

The job is resumable after a Spot preemption: a site whose classification
or run is already in the bucket is skipped, and the database is fetched
only if a classification is still missing.

**Label quality** (Mac, `quality.py`; truth used here only), per site, as
in E055:
- coverage by rank and contig length;
- consistency with CAMI's taxonomy by rank and length (by name, and
  majority-mapped);
- genome consistency (split genome copies), and what the splits are;
- Metabuli's score over species-labelled bp (reference overlap).

The mode cuts no edges, so there are no graph cuts to measure.

**Exploratory** (Mac, offline, on each site's logged pool; reported apart,
never part of the decision). These are E055's ideas for the other half of
the oracle's gain. Each adds candidates on top of the mode's pool (D032's
pool plus species candidates), since E055 found that labels work as
proposals, not as constraints. Offline DAS Tool per sample, as in
E054–E055, then the harness's evaluator. Defined now:
- **`+genus`:** one candidate per genus and sample (genus labels with the
  floors), with a marker gene.
- **`+clusters by species`:** every Leiden cluster of the pool whose
  contigs carry two or more species, split by species. Unlabelled contigs
  go with the part holding most labelled bp. This is E054's split (b), but
  the parts are added beside the cluster instead of replacing it.
- **`+species by clusters`:** every species candidate split by each Leiden
  run's clusters. Parts with a marker gene are kept, and identical parts
  are counted once. They can separate strains that one species candidate
  merges.
- **`+species groups`:** species candidates with GTDB's split species
  merged by dropping the letter suffix (`Haemophilus influenzae_I` →
  `Haemophilus influenzae`). E055 traced most split genome copies to such
  splits.
- **`+all`:** all four together.
- *Checks:* the base pool must reproduce D032's runs, and base plus
  species candidates must reproduce the E056-taxa runs (Skin: E055's
  `20261205T052636Z-07e846`).

An exploratory variant that gains on all three sites gets its own
experiment before it enters `src/`.

**Decision rule** (written before any classification). H2 is the NC gain on
all contigs of the logged E056-taxa runs on Gastrointestinal and Oral
together, over D032's 370 (168 + 202).
- **Keep:** H2 ≥ 9, about a quarter of the oracle's +37 on these sites
  (Skin reached half), and neither site loses more than 2 NC.
  - The mode becomes our reference-assisted configuration on the dev suite.
  - At M3's milestone, it is also run on the test sites, beside the
    reference-free headline.
- **Change:** 1 ≤ H2 < 9; or H2 ≥ 9 while one site loses 3 or more NC.
  - The mode helps outside Skin, but little or not everywhere.
  - It stays in `src` as it is, reported per site, and the note says
    where it fails.
- **Drop:** H2 ≤ 0. Skin's gain does not carry over. Revisit D034, and
  delete the mode from `src` (Git keeps it).

Either way, M3 then turns to strain-aware depth for the twins (target 3),
the owner's next upgrade after taxonomy.

*Secondary* (reported, never decisive): NC at ≥ 2 kb, MQ, bp-weighted
purity, assigned bp, runtime, and the three sites' total against D032's
564.

**Cost** (Spot prices from docs/cloud.md: n2-standard-32 $0.93/hour, 60%
of on-demand). n2-highmem-32 is about $1.25/hour, assuming the same
discount on its $2.10/hour on-demand price. The 800 GB pd-ssd costs about
$0.19/hour.

| Step | n2-highmem-32 | n2-standard-32 |
| --- | ---: | ---: |
| Setup: environments, contigs, eligible FASTAs | 8 min | 8 min |
| Database: `aria2c` 13 min, `rapidgzip` → `tar` 10 min | 23 min | 23 min |
| Gastrointestinal: about 1.9 billion query k-mers | 3 passes, 35 min | 6 passes, 70 min |
| Oral: about 2.5 billion query k-mers | 4 passes, 46 min | 7 passes, 80 min |
| Taxa files, uploads | 3 min | 3 min |
| `binbench run` on Gastrointestinal and Oral (E053: 5 and 21 min) | 30 min | 30 min |
| **Total** | **about 2.4 h, about $3.50** | **about 3.6 h, about $4.00** |

- Pass counts scale Skin's: 358 million query k-mers per pass at
  `--max-ram 110`.
- Cap: 4 hours on n2-highmem-32, at most $5.80. On n2-standard-32 the cap
  is 5 hours, at most $5.60.
- The prompt's estimate (3.2 h, $3.60) left out the two runs.

## Results

## Verdict and next
