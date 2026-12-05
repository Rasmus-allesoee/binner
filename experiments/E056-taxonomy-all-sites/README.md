# E056 — The taxonomy mode on all three dev sites: Metabuli on Gastrointestinal and Oral

Status: done · Verdict: keep (D035)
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

**The job** `20261205t113526z-e056` (commit `2cf4eb6`, Spot n2-highmem-32,
800 GB pd-ssd): exit 0 in 2 h 35 min, with no preemption.

| Step | Planned | Measured |
| --- | ---: | ---: |
| Setup: environments, contigs, eligible FASTAs | 8 min | 2 min |
| Database: `aria2c` (298 GiB, 304 MiB/s on average) | 13 min | 17 min |
| Database: `rapidgzip` → `tar` (378 GB) | 10 min | 10 min |
| Gastrointestinal: 154,716 contigs, 1.82 Gbp; 1.87 billion query k-mers | 3 passes, 35 min | 3 passes, 37 min |
| Oral: 541,954 contigs, 2.40 Gbp; 2.45 billion query k-mers | 4 passes, 46 min | 4 passes, 52 min |
| Taxa files, uploads | 3 min | 0.5 min |
| `binbench run`, Gastrointestinal and Oral | 30 min | 7 and 29 min |
| **Total** | **about 2.4 h** | **2.6 h** |

- **Metabuli.** With `--max-ram 218` (87% of 251 GiB) each pass took 724
  million query k-mers, against 358 million at 110 on Skin: twice the RAM
  halves the passes. Each pass read the database in 8.8–10.5 minutes. The
  VM's memory peaked at 211 GiB. `--match-per-kmer 8` was set from the
  start, so no chunk overflowed. Every eligible contig has a call, and no
  contig is written twice.
- **The database** is the same as E055's: `db.parameters` matches (9-mers
  over a reduced amino-acid alphabet, 327 Gbp of references, built
  2026-04-01), and the archive unpacks to `gtdb+human+virus/`.
- **Taxa files** (`binner taxa --metabuli`):
  - Gastrointestinal: 152,384 contigs with taxa;
  - Oral: 534,168 contigs with taxa.

  Both files are in the bucket and in `data/<site>/taxonomy/` with the
  classification and report. Their sha256s match the job log and are on
  the cards.
- **Cost** (Google's billing catalog, 2026-12-05: n2-highmem-32 Spot
  $1.26/hour, pd-ssd $0.17 per GiB-month): VM about 2.6 h × $1.26 = $3.30,
  job disk about $0.50. **About $3.80** in total, against the plan's $3.50
  for 2.4 h. The VM is `TERMINATED` and the job disk is deleted.

**Label quality** (`quality.py`, `quality-<site>.json`; truth used here
only). Skin is E055's site, rerun with this script.

| | Gastrointestinal | Oral | Skin |
| --- | ---: | ---: | ---: |
| Eligible bp with a species (floored) | 97.6% | 94.1% | 95.6% |
| … on 1–2 kb contigs | 94.2% | 91.2% | 92.1% |
| Eligible bp with a genus | 99.4% | 99.2% | 98.9% |
| Species consistency (majority-mapped) | 97.2% | 97.5% | 97.9% |
| Genus consistency (majority-mapped) | 99.7% | 99.2% | 99.9% |
| Species names agreeing with NCBI's | 70.3% | 73.2% | 80.2% |
| Median species score (reference overlap) | 0.98 | 0.93 | 0.94 |
| Genome copies with a species label | 517 | 1,616 | 923 |
| … split (< 90% of their bp under one species) | 33 (6%) | 336 (21%) | 108 (12%) |

- **The labels are as consistent everywhere as on Skin.** The species
  labels are 97.2–97.9% consistent with the truth on all three sites, and
  the share of bp they cover differs by under 4 points. So E055's choice
  did not ride on unusually good labels on Skin.
- **Names undercount even more on Gastrointestinal.** Only 65% of its
  family names agree with NCBI's, but 96.6% are consistent. GTDB renames
  many gut families and genera.
- **Splits follow strain-rich species:**
  - *Oral:* *Neisseria meningitidis* 84 copies, *Streptococcus suis* 31,
    *Campylobacter jejuni* 30, *Haemophilus influenzae* 23, *Burkholderia
    pseudomallei* 15, *S. pneumoniae* 14;
  - *Gastrointestinal:* *Clostridium botulinum* 6, *Bordetella
    parapertussis* 4, *Erysipelothrix rhusiopathiae* 4, *Escherichia coli* 3;
  - *Skin:* *N. meningitidis* 37 (E055's note said 38; this count is 37),
    *H. influenzae* 10.

  Oral holds the most strains per species, so it has the most split
  copies.

**The logged runs** (`binbench table`; D032's runs use the same pool
without species candidates):

| Site | Run | NC | NC ≥ 2 kb | NC pairs | NC multi | NC frag | MQ | Purity | Assigned | Bins |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gastrointestinal | D032 `20261204T130250Z-6a80b3` | 168 | 177 | 324 | 121 | 114 | 201 | 98.3% | 81.3% | 431 |
| | E056-taxa `20261205T133547Z-b76ad4` | **181** | 189 | 337 | 134 | 126 | 206 | 98.2% | 82.4% | 435 |
| Oral | D032 `20261204T132329Z-b9b5db` | 202 | 234 | 457 | 153 | 150 | 261 | 96.1% | 46.5% | 704 |
| | E056-taxa `20261205T134243Z-8e8524` | **211** | 246 | 467 | 164 | 160 | 272 | 96.1% | 47.3% | 716 |
| Skin | D032 `20261204T130828Z-765515` | 194 | 220 | 350 | 133 | 129 | 258 | 95.8% | 57.9% | 509 |
| | E055-taxa `20261205T052636Z-07e846` | **232** | 267 | 387 | 173 | 169 | 305 | 97.1% | 60.7% | 539 |
| **Three sites** | D032 | 564 | 631 | 1,131 | 407 | 393 | 720 | | | |
| | taxonomy mode | **624** | 702 | 1,191 | 471 | 455 | 783 | | | |

- **The rule's H2 is +22** (GI +13, Oral +9), above the keep threshold of 9.
  Neither site loses NC.
- **Against the oracle** (E054, the same use with perfect labels): GI +13 of
  +21 (62%), Oral +9 of +16 (56%), Skin +38 of +79 (48%). The sites whose
  labels were never inspected reach a larger share than Skin did.
- **Every secondary metric moves the same way.** On both new sites, NC rises
  at ≥ 2 kb (+12 each), and so do MQ, multi-contig and fragment-required
  NC, assigned bp and NC pairs. Purity holds.
- **Runtime.** The mode adds 8 s (GI) and 46 s (Oral) to selection. The whole
  runs took 391 s and 1,672 s, against D032's 317 s and 1,258 s, but the
  Leiden grid, which the mode does not touch, also took 31–39% longer. So the
  rest of the difference is the VM, not the mode. Peak memory is unchanged
  (8.9 and 11.2 GB).
- **Candidates.** GI: 789 species, 417 candidates (species and sample with a
  marker gene). Oral: 2,056 species, 1,171 candidates. Skin: 1,883 and 664.
- *For orientation only* (TaxVAMB 2026, published, HQ assemblies at > 2 kb,
  another evaluator, which gives the same tool 90–99% of its count):
  TaxVAMB reports 174 on GI, 222–251 on Oral (four classifiers) and 247 on
  Skin. The mode gives 189, 246 and 267.

**What the mode recovers** (`explore.py`; D032's missed but reachable
genome-sample pairs, classed as in E051 and E054):

| Class (D032 misses) | GI | Oral | Skin | Mode recovers (GI / Oral / Skin) |
| --- | ---: | ---: | ---: | --- |
| contaminated | 20 | 56 | 72 | 6 / 3 / 24 |
| in the pool, not selected | 28 | 18 | 20 | 4 / 5 / 8 |
| short-contig | 5 | 55 | 133 | 0 / 1 / 9 |
| twin | 19 | 106 | 42 | 0 / 1 / 0 |
| mid- and long-contig | 26 | 24 | 28 | 6 / 3 / 2 |
| **Total** | 98 | 259 | 295 | **16 / 13 / 43** (lost: 3 / 3 / 6) |

- As on Skin, species candidates mostly clean candidates that mix two
  genomes, and let selection take candidates it had passed over.
- Oral has the fewest of those and the most twins (106 of its 259 misses).
  Species candidates merge a species' strains, so they cannot reach twins:
  1 of 167 twin pairs over the three sites. This is why Oral gains least.

**Exploratory label candidates** (reported apart, never part of the
decision). They were defined before GI's and Oral's labels existed, so
those two sites are an untuned check for them too. Each adds candidates to
the mode's pool. Offline selection on base plus species candidates
reproduces both logged E056-taxa runs and E055's Skin run exactly. NC on
all contigs (change against the mode); pairs gained / lost against the
mode:

| Variant | Gastrointestinal | Oral | Skin | Three sites | NC ≥ 2 kb, three sites | Pairs gained / lost |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| the mode (species candidates) | 181 | 211 | 232 | 624 | 702 | |
| `+genus` | 184 (+3) | 212 (+1) | 240 (+8) | **636 (+12)** | 718 | +16 / −6 |
| `+clusters by species` | 182 (+1) | 210 (−1) | 232 (0) | 624 (0) | 704 | +4 / −4 |
| `+species by clusters` | 181 (0) | 210 (−1) | 231 (−1) | 622 (−2) | 702 | +2 / −2 |
| `+species groups` | 181 (0) | 211 (0) | 232 (0) | 624 (0) | 704 | +1 / −1 |
| `+all` | 184 (+3) | 211 (0) | 239 (+7) | 634 (+10) | 719 | +21 / −10 |

- **Only genus candidates gain on every site,** and only a little: +12 NC
  over the three sites, +16 at ≥ 2 kb. They help where Metabuli spreads a
  genome over sibling species of one genus and the sample holds that
  genus once. On Skin the ten pairs they gain are ten different species,
  none of them *Neisseria*.
- **Crossing labels with the graph's clusters adds nothing.** Between
  37,000 and 345,000 extra candidates per site (Oral's `+all`: 604,000)
  move NC by −1 to +1. Selection already finds the good crossings, so the
  rest of the oracle's gain is not hidden in recombinations of labels and
  clusters.
- **Merging GTDB's split species adds nothing.** Most split genome copies
  are not split along GTDB's letter suffixes.
- **Purity** stays within 0.3 points of the mode in every variant.
- *Cost on the Mac:* GI 13 minutes and Skin 12, with six selection workers.
  Oral took 45 minutes by the script's clock and 79 of wall time, with four
  workers and 5.1 GB peak memory. The clock does not count the Mac's sleep,
  so the Mac likely slept in between.

## Verdict and next

**Keep**, by the rule written before any classification: H2 = +22 (GI +13,
Oral +9) ≥ 9, and neither site loses NC.
- **The mode is v0's reference-assisted configuration on the dev suite
  (D035).** `configs/e055-taxonomy.yaml` stays as it is. Over the three dev
  sites it gives 624 NC on all contigs against the reference-free 564, and
  702 against 631 at ≥ 2 kb. Every dev card names its taxa file.
- **At M3's milestone run,** Metabuli also classifies the test sites
  (Airways and Urogenital, in the same job, about $4 more), and the mode
  runs there beside the reference-free headline.
- **Limitation:** the reference overlap stays. Median species scores of
  0.93–0.98 mean GTDB holds these genomes or close relatives, so real
  samples with novel genomes will gain less. This is why the headline stays
  reference-free (D033).
- **Exploratory:** genus candidates are the only extra that gains on all
  three sites, +12 NC (+16 at ≥ 2 kb). By the plan, that earns them their
  own experiment before `src`. It is cheap, because the taxa files already
  hold genus labels, but small. Crossing labels with clusters and merging
  GTDB's split species add nothing; drop them.

**Next: strain-aware depth for composition twins (M3 target 3),** the
owner's next upgrade after taxonomy.
- Twins are now the largest class of reachable misses: 167 pairs (106 on
  Oral). Taxonomy cannot reach them (the mode recovered 1 of 167).
- E054 found that 160 of them are same-species strains whose depth
  profiles are nearly identical. CAMI simulated each strain's abundance
  independently, so the likely cause is cross-mapping: reads from either
  strain align about equally well to both.
- **Measure the ceiling first:** do the twins' true per-sample abundances
  differ enough to separate them? If they do, test depths that resist
  cross-mapping (unique placements only, high-identity alignments only, or
  abundance-aware reassignment of multi-mapped reads, as Mora does for
  reference strains) on the mirrored reads. If they do not, depth cannot
  help, and twins need sequence-level signals (SNVs, read pairs).
