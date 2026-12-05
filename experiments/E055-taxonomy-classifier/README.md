# E055 — A real taxonomic classifier inside v0: Metabuli with GTDB R226 on Skin

Status: running · Verdict: —
Branch: none yet (`exp/E055-taxonomy-mode` if it keeps) · Datasets: `cami2-skin` (multi-split, dev)

## Question

How much of E054's oracle gain on Skin do a real classifier's labels recover
inside v0, and is that enough to build a reference-assisted taxonomy mode
(D033)?

E054 gave v0 perfect labels from the truth. On Skin (D032: 194 NC on all
contigs, 220 at ≥ 2 kb) they added:
- species on contigs ≥ 2 kb (`S2k`): +34 (all uses together);
- species on every contig (`S`): +81 (graph cannot-links);
- genus on contigs ≥ 2 kb (`G2k`): +17.

A real classifier labels fewer contigs and makes mistakes. A wrong label
becomes a false cannot-link that can cut a genome apart, so the gain may
shrink or turn into a loss. Skin is the dev site with most of the headroom
and the one where TaxVAMB leads (247 NC at ≥ 2 kb, published, against v0's
220).

## Plan

Written before any classification (2026-12-05).

**Classifier and database.**
- Metabuli 1.2.0 (Kim and Steinegger, Nat. Methods 2024), from bioconda in
  the pixi environment `metabuli`. It matches amino-acid k-mers and scores
  them on DNA; version 1.2.0 adds spaced, reduced-alphabet k-mers and
  syncmers.
- Database `gtdb226`, the owner's choice (2026-12-05):
  - GTDB R226 species representatives with CheckM2 completeness > 90% and
    contamination < 5% (90,791 of 143,614 species), plus the human genome
    (T2T) and RefSeq viruses;
  - a 320 GB archive (378 GB unpacked) from Metabuli's public store;
  - streamed onto a temporary job disk and deleted with it; never stored in
    the bucket.
- Command: `metabuli classify --seq-mode 3 --lineage 1 --threads 32
  --max-ram 110 <contigs> gtdb226 <out> skin`, with Metabuli's defaults
  otherwise (no score thresholds). Sequence mode 3 (long sequences) differs
  from mode 1 only in the matches needed for a call below species, which we
  do not use.
- Query: Skin's 330,931 eligible contigs (≥ 1 kb, 2.02 Gbp), the contigs of
  E053's run.
- The classification is truth-free, so it is stored like depth, as a
  dataset-derived input: `binner/datasets/cami2-skin/taxonomy/` in the
  bucket, and `data/cami2-skin/` locally.

**Labels** (`labels.py`).
- A contig's taxon at a rank is the taxon its lineage holds at that rank.
  Calls below species count as species.
- Only Bacteria and Archaea give labels. Contigs assigned to viruses, the
  human genome or only the root are unlabelled: a prophage or host call
  says nothing about which genome a contig belongs to.

**Label models.** Fixed before any classification; each mirrors one of
E054's oracle models.
- *Precision floors:* a call keeps no taxon below Metabuli score 0.07 and
  no species below 0.3. These are Metabuli's own precision preset for its
  longest documented sequences (`--precise 2`, HiFi reads). They are applied
  after the run, so one run with Metabuli's defaults gives both versions.
  A call that loses its species keeps its genus and family.
- `M`: species on every eligible contig with a floored species call (mirrors
  `S`).
- `M2k`: the same on contigs ≥ 2 kb (mirrors `S2k`).
- `MG2k`: genus on contigs ≥ 2 kb (mirrors `G2k`).
- `MH2k`: hierarchical, contigs ≥ 2 kb. Family, genus and species are all
  kept; two contigs conflict if both have a taxon at some rank and the taxa
  differ. A contig assigned only to a genus can then still be separated from
  another genus. Used for (a) only.
- `MP`: `M2k`, propagated to the eligible contigs without an `M2k` label, as
  a stand-in for Taxometer's refinement.
  - In each sample's kNN graph (v0's edges), such a contig takes the most
    frequent `M2k` label among its neighbours.
  - It needs at least 3 labelled neighbours, and that label must hold more
    than half of them.
  - One round, so labels do not cascade.
- `M2k-raw`: `M2k` without the floors (Metabuli's defaults). Used for (a)
  only, to show what the floors do.

*Why the floors* (added 2026-12-05, after `smoke.py` and before any real
classification). The smoke test built a toy database from 4 Skin genomes
and classified Skin contigs with Metabuli's defaults.
- Contigs of genomes in the database got their species with scores of
  0.97 or more (10th percentile).
- Contigs of genomes not in it still got a species, mostly a wrong one,
  with scores of 0.16 or less (90th percentile). One absent genome's
  contigs were spread over four wrong species, which would cut that
  genome apart.
- The toy exaggerates: a database of 90,791 species usually holds a close
  relative. But a wrong species label is a false cannot-link, so precision
  comes first.

**Uses.** E054's code (`headroom.py`, imported) on E053's Skin run:
- (a) graph cannot-links: drop kNN edges between conflicting labels, then
  rebuild v0's Leiden grid, pool and long-contig groups;
- (b) split mixed candidates by label;
- (d) one candidate per label and sample, added;
- *all*: (a)'s pool with (b) and (d), plus v0's pool.

E054's (c) is left out (it added +0 to +2 under every model). That makes
six Leiden grids plus the reproduction grid, run on the Mac.

**Label quality** (truth used here only, on a dev site).
- *Coverage:* the share of eligible contigs and bp labelled at species,
  genus and family, by contig length (1–2, 2–5, 5–10, 10–50, ≥ 50 kb).
- *Accuracy* against CAMI's NCBI taxonomy (`data/cami2-taxonomy`), by rank,
  length and Metabuli score:
  1. *by name:* the GTDB name, without its rank prefix and GTDB's letter
     suffixes (`_A`), equals the truth genome's NCBI name. This undercounts
     renamed taxa and GTDB's placeholder species;
  2. *majority-mapped:* each predicted taxon is mapped to the truth taxon
     that holds most of its bp, and we count the share of labelled bp that
     agrees. This ignores names and measures what binning uses:
     consistency.
- *Graph cuts:* among each sample's kNN edges, the edges a model cuts. Of
  those, the share between contigs of one truth genome (harmful) and between
  different truth species (helpful); and the share of all
  different-species edges that are cut.
- *Reference overlap:* the distribution of Metabuli's DNA identity score
  over labelled bp. CAMI II's genomes are 2017 RefSeq genomes, and some may
  be GTDB's species representatives themselves.

**Decision rule** (written before any classification).

H is the best NC gain on Skin (all contigs) over D032's 194 among the
pre-registered combinations: `M`, `M2k`, `MG2k` and `MP` with (a), (b), (d)
and *all*, plus `MH2k` and `M2k-raw` with (a). That is 18 combinations.
- **Keep:** H ≥ 18, more than half of the oracle `S2k`'s +34, and that
  combination keeps at least D032's 220 NC at ≥ 2 kb.
  - Then build the taxonomy mode in `src/` on a branch: an optional labels
    file and a config key whose default keeps v0 reference-free.
  - Then E056: Metabuli on Gastrointestinal and Oral, and the mode on all
    dev sites.
- **Change:** 9 ≤ H < 18. Real labels help but lose most of the oracle's
  gain. Improve the labels first, on this offline setup (score thresholds,
  a learned refinement, another database).
- **Drop:** H < 9 (under 5% of Skin's 194). A 378 GB reference is not worth
  it for v0; M3 goes to strain-aware depth for the twins.

Taking the best of 18 combinations favours this site. E056, on two sites
these labels have not been tuned on, is the check.

**Cost.** One Spot VM job on an n2-standard-32 ($0.93/hour) with an 800 GB
pd-ssd job disk (the region's SSD quota is 812 GB; about $0.19/hour).

| Step | Estimate |
| --- | --- |
| Setup: environment, Skin's contigs | about 10 min |
| Database: `aria2c` (32 parallel connections) to the disk, then `rapidgzip` (parallel gzip decompression) → `tar` | 30–40 min |
| Classification | 45–75 min |
| **Total** | **1.5–2.5 h, about $1.7–2.8; capped at 5 h (at most $5.6)**; the disk costs only while the job runs and is deleted after it |

- *Why the classification takes that long:*
  - Metabuli keeps about 144 bytes per query k-mer in RAM (the k-mer plus 4
    matches of 32 bytes).
  - Skin's contigs give about 2.4 billion query k-mers (6 frames, syncmer
    ratio 0.6).
  - So it needs 3–4 passes over the 378 GB database. At about 400–600 MB/s
    from the disk, each pass takes about 11–16 min.
- Gastrointestinal and Oral are not classified now. Their 9 extra passes
  (about 2.5 h) are only worth paying if E055 keeps.
- The analysis was planned for the Mac, but one Skin Leiden grid took 53
  minutes there (the reproduction grid, 2026-12-05), so six model grids
  would take about 6 hours. It runs instead as a second Spot job
  (`vm-e055-headroom.sh`; about 10 minutes per grid on 32 vCPUs): about
  1.5 h, about $1.40. Label quality (`quality.py`) runs on the Mac.

## Results

**Runs and costs** (Spot n2-standard-32, 800 GB pd-ssd; about $1.12/hour together).
- `20261205t011800z-e055` (commit `9e0c5be`): stopped by hand after about 8
  minutes. `s5cmd cat --concurrency 16` streamed the archive at about 1 MB/s
  with one core busy, while one plain range request got 31 MB/s and `aria2c`
  more than 400 MB/s. About $0.15.
- `20261205t012916z-e055` (`4f68aac`): `aria2c` fetched the 298 GiB archive in
  14 minutes (358 MiB/s); `pigz` then unpacked at about 120 MB/s on one core,
  and Google preempted the Spot VM after 29 minutes. About $0.55.
- `20261205t020241z-e055` (`328a755`): exit 0 in 1 h 41 min, about $1.90.
  - Download 13 minutes; unpacking with `rapidgzip` (32 threads) 10 minutes;
    the disk then read at 659 MB/s.
  - Metabuli 1.2.0 classified the 330,931 contigs (2.02 Gbp) in 1 h 16 min.
    Its first chunk overflowed the match buffer, so Metabuli raised
    `--match-per-kmer` to 8 and halved its chunks: five passes over the
    database of about 10 minutes each.
  - The database (`db.parameters`): 9-mers over a reduced amino-acid
    alphabet, spaced mask `11101110111`, syncmers (s = 6), 327 Gbp of
    references, built 2026-04-01.
  - One contig (`S16C2182`, 2.7 Mb) is written twice, with the same call (a
    chunk-boundary quirk); every eligible contig has a call.
- `20261205t034751z-e055-headroom` (`c903a8f`): stopped after 42 s, because
  E054's `taxonomy.py` reads every dev site's truth and the job fetched only
  Skin's. About $0.02.

**Label quality** (`quality.py`, `quality-cami2-skin.json`; truth used here
only).
- *Coverage.* Metabuli classifies 99.9% of Skin's eligible bp. With the
  precision floors, 95.6% of the bp carries a species, 98.9% a genus; on
  1–2 kb contigs 92% and 97.5%.
- *Accuracy* (share of labelled bp; floored):

  | Rank | By name | Majority-mapped | 1–2 kb (name / mapped) | ≥ 50 kb (name / mapped) |
  | --- | ---: | ---: | --- | --- |
  | species | 80.2% | 97.9% | 76.6% / 97.1% | 82.0% / 98.8% |
  | genus | 94.2% | 99.9% | 93.4% / 99.7% | 95.0% / 100% |
  | family | 88.3% | 96.9% | 81.9% / 97.3% | 91.8% / 98.8% |

  Names undercount: GTDB renames families and genera and splits NCBI species
  (`Campylobacter_D jejuni`, `Haemophilus influenzae_I`). The mapped numbers
  measure what binning uses, consistency.
- *Reference overlap.* Metabuli's score over species-labelled bp: median 0.94,
  10th percentile 0.72. 63% of that bp scores at least 0.9. Most CAMI II
  Skin genomes, or close relatives, are in GTDB R226.
- *Genome consistency* (`M`): within a genome copy, the majority species holds
  96.6% of its labelled bp. But 108 of 923 copies are below 90%, and only 386
  carry a single species.
- *Graph cuts* (Skin's kNN graphs: 27.8 million edges; 15.0 million within one
  genome, 7.9 million between strains of one species, 4.9 million between
  species):

  | Labels | Edges cut | Within one genome (harmful) | Between strains | Between species | Within-genome edges cut | Between-species edges cut |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: |
  | oracle `S` | 4.9 M | 0% | 0% | 100% | 0% | 100% |
  | oracle `S2k` | 1.8 M | 0% | 0% | 100% | 0% | 37.5% |
  | `M` | 5.5 M | 16.9% | 11.3% | 71.9% | 6.2% | 81.2% |
  | `M2k` | 2.1 M | 19.9% | 11.0% | 69.1% | 2.9% | 30.3% |
  | `MG2k` | 1.0 M | 5.4% | 1.9% | 92.7% | 0.36% | 18.7% |
  | `MH2k` | 2.3 M | 19.6% | 10.5% | 69.9% | 3.0% | 33.1% |
  | `MP` | 3.4 M | 21.8% | 12.0% | 66.2% | 5.0% | 46.3% |
  | `M2k-raw` | 2.4 M | 21.7% | 11.1% | 67.2% | 3.4% | 32.3% |

- *Where the harmful cuts come from.* The 21,861 contigs whose species differs
  from their genome copy's majority are short (median 1,974 bp, half under
  2 kb) and score lower (median 0.74, against 0.98 for majority-label
  contigs). Of the 108 split copies:
  - 38 are *Neisseria meningitidis* strains, whose contigs are spread over
    *N. gonorrhoeae*, *N. polysaccharea*, *N. lactamica* and *N. viridiae*:
    the toy test's failure, a species the classifier places badly;
  - most others are split along GTDB's finer species, for example
    *Haemophilus influenzae* and *H. influenzae_I*, *Streptococcus suis* and
    *S. suis_AF*, or *S. gordonii* and *S. gordonii_A*.

## Verdict and next
