# E054 — Taxonomy headroom: what perfect species labels would add to v0

Status: done (2026-12-04) · Verdict: keep (species labels on contigs ≥ 2 kb: +63 NC; genus: +26); build a reference-assisted taxonomy mode, starting with a real classifier on Skin
Branch: none (experiments only; nothing in `src/`) · Datasets: `cami2-oral`, `cami2-gastrointestinal`, `cami2-skin` (multi-split)

## Question

How many more NC genomes (all contigs, summed over the three multi-split dev
sites) could v0 (D032: 564) recover if it knew every contig's species, and
is that enough to justify building a real taxonomic classifier into v0?

Why now (D031, plan.md M3 target 4). TaxVAMB, which trains VAMB with
MMseqs2/GTDB contig labels, reports the best published numbers on CAMI II:
247 NC on Skin at ≥ 2 kb against v0's 220, and 238 on Airways (test)
against v0's 163. dl_binner's taxonomy *post-processing* (E035–E040) gained
almost nothing for a 170 GB index. Whether labels help *inside* v0's
clustering is open. A reference database costs disk, time and a
reference-overlap caveat, so we first measure the headroom with perfect
labels taken from the truth, on dev data only.

One structural limit is known before any run. CAMI II's dev sites are
strain-rich. Within one sample, 248 of Gastrointestinal's 536 genome copies
of at least 200 kb share their species with another genome in that sample
(Skin 606 of 948, Oral 1,199 of 1,690). Species labels cannot separate
those strains: only marker genes, depth and composition can.

## Plan

Written before any headroom measurement (2026-12-04).

**Labels** (`taxonomy.py`). CAMI's `metadata.tsv` gives every genome's NCBI
taxid. The taxonomy CAMI used (`taxdump_cami2_toy.tar.gz`) maps it to
species, genus and family. Both were downloaded from CAMI's store with the
owner's approval. Every truth genome of the three sites resolves; every
genome has a species and all but four a genus. A contig's label is its
genome's; contigs of no genome stay unlabelled. Labels and truth stay in
`experiments/` and `data/`, never in `src/binner`.

**Label models.** Five, fixed now:
- `S`: the species of every eligible contig (≥ 1 kb): the oracle;
- `S2k`, `S5k`: species only on contigs ≥ 2 kb or ≥ 5 kb. `S2k` is roughly
  what an MMseqs2/GTDB annotation gives when the genomes are in the reference
  (TaxVAMB annotates contigs ≥ 2 kb);
- `G`, `G2k`: the genus instead, on every contig or on contigs ≥ 2 kb. This
  is the case of novel species, where a classifier reaches only genus.

Added on 2026-12-04, after reading TaxVAMB's methods and before any headroom
result: `N`, every contig labelled with its genome's own NCBI taxid. CAMI
lists a strain-level taxid for many genomes, and TaxVAMB's Kraken2 and
Centrifuge runs used an NCBI database (release 229) that holds CAMI II's
2017 RefSeq genomes with those taxids. `N` sizes what that reference overlap
can give; within one sample, 115 of Gastrointestinal's 536 genome copies
share their taxid with another genome (Skin 342 of 948, Oral 542 of 1,690),
against 248, 606 and 1,199 at species. `N` is for interpretation only; it
does not change the rule.

**Label uses.** Each is something a real classifier could do inside v0.
1. **(a) Graph cannot-links:** in each sample's kNN graph, drop every edge
   between two contigs with different labels, then rebuild v0's Leiden grid,
   pool and long-contig groups from that graph.
2. **(b) Split:** split every pool candidate whose labelled contigs carry
   more than one label into one candidate per label. Unlabelled contigs go
   with the part holding most of the labelled bp. The splits replace the
   mixed candidate.
3. **(c) Label-constrained groups:** v0's long-contig groups (tolerances 0
   and 4) also refuse any join that would put two labels in one group; they
   are added beside v0's groups.
4. **(d) Label candidates:** per sample, all contigs of one label as one
   candidate, added to the pool.
5. **All:** (a)'s pool with (b), (c) and (d) applied to it, plus v0's own
   pool (D032) added, so selection can always fall back.

Each pool goes through v0's DAS Tool per sample, scored by the harness's
evaluator. Uses (b)–(d) run under all five models. Use (a) and *All* need a
new Leiden grid per model, so they run under `S`, `S2k` and `G2k`, the
models the rule uses, and `N`.

**How it is measured** (`headroom.py`, on E053's logged VM runs).
- *Reproduction:* rebuilding E053's graph and Leiden grid without labels must
  give exactly the run's labels and bins.
- *Loss classes:* the reachable genome–sample pairs D032 does not select,
  classed as in E051 on D032's pool: twin, contaminated, short-contig,
  long-contig, mid-contig, plus "in the pool but not selected". For twins:
  is the twin of the same species?
- *Per model and use:* distinct NC genomes on all contigs and at ≥ 2 kb,
  fragment-required, pairs, purity; gained and lost pairs, by loss class.

**Decision rule** (written before measuring). H is the NC gain over D032's
564 (all contigs, summed over the three sites), for the best use (1–5)
under a label model.
- **Keep:** H(`S2k`) ≥ 28 (5%) *and* H(`G2k`) ≥ 11 (2%). The gain holds both
  when the genomes are in the reference and when they are novel species.
  Next: a real classifier on one dev site.
- **Change:** H(`S2k`) ≥ 28 but H(`G2k`) < 11. On CAMI II the gain would come
  from species-level reference overlap. A classifier is then built only
  after the representation work, as an optional mode reported with that
  caveat.
- **Drop (for M3):** H(`S2k`) < 28. Taxonomy cannot close the gap on these
  sites; M3 goes to composition twins and short contigs.

The oracle `S` and the other models are reported for interpretation, not
decision.

**Cost.**
- The Mac: labels, the loss classes and a pilot of every use on
  Gastrointestinal, including the reproduction check.
- One Spot VM job (n2-standard-32) for (a) and all uses on the three sites:
  - per site, the features and kNN graphs once (about 10 minutes in all);
  - the Leiden grid once per label model that (a) uses (`S`, `S2k`, `G2k`,
    `N`; about 27 minutes each for all three sites);
  - selections run in parallel.
  - About 2.5–3 VM-hours, about $3; capped at 5 hours.

## Research: what a real classifier would cost, and what DNA language models offer

Read 2026-12-04. Sizes are as each tool's own page states them; nothing here
was run.

**What TaxVAMB used** (Kutuzova et al. 2026, Nat. Biotechnol.; local copy
`agent_context/papers/bin_tools/taxvamb_2026_paper.md`, methods):
- Four classifiers, each refined with Taxometer: MMseqs2 (17.b804f) and
  Metabuli (1.1.0) on GTDB R220; Kraken2 (2.1.3) and Centrifuge (1.0.4.2) on
  NCBI release 229.
- On CAMI II, Centrifuge gave the most HQ genomes on three of five sites.
  The authors recommend MMseqs2 with GTDB.
- A VAE given *only* taxonomic labels beat VAMB on three of five CAMI II
  sites (Airways +33%, Skin +43%).
- The paper discusses bias toward well-studied taxa. It does not discuss
  that CAMI II's genomes (NCBI RefSeq complete genomes of 2017-08-07, per
  CAMI's dataset description) are inside NCBI release 229.

**Database sizes** (from each tool's own pages):

| Tool | Database | Size | Labels it can give on CAMI II |
| --- | --- | ---: | --- |
| Metabuli | `gtdb226`: GTDB R226 species representatives (90,791 species) | 378 GB | species (one genome per species) |
| Metabuli | `refseq_standard`: a port of Kraken2's PlusPF, RefSeq | 111 GB | the genome's own taxid |
| Metabuli | `hrgm2` (human gut, 4,824 species) / `hrom` (human oral, 3,426 species) | 85 / 42 GB | species, human-associated |
| Kraken2 | GTDB v226 index | 644 GB (archive 501) | species |
| Kraken2 | Standard (RefSeq), or capped at 16 / 8 GB | 109 / 15 / 7.5 GB | the genome's own taxid; the capped indexes lose sensitivity |
| MMseqs2 | `mmseqs databases GTDB` (protein) | not stated on the wiki | species |

- Metabuli classifies contigs and keeps within a RAM cap you set (its docs
  say 8 GiB suffices for most analyses).
- Kraken2 holds its index in RAM unless memory-mapped.
- MMseqs2's prefilter can split its index to fit memory, at a runtime cost.
- None of the pages gives a contig-classification runtime for GTDB.

**Reference overlap.** Any classifier built on RefSeq (Kraken2 Standard,
Metabuli `refseq_standard`, Centrifuge on NCBI) contains CAMI II's exact
genomes with their own taxids. That is model `N`, not `S`.
A GTDB species-representative database gives species labels (models `S`,
`S2k`), but most CAMI II species are still in it. Only `G2k` approximates
novel species.

**DNA and genome language models** (DNABERT-S, Bioinformatics 2025; the k-mer
revisit, NeurIPS 2024, arXiv 2411.02125; CompleteBin, bioRxiv 2025;
GenomeOcean, bioRxiv 2025):
- DNABERT-S roughly doubles TNF's adjusted Rand index for *species*
  clustering. It is trained with same-species pairs as positives, and no
  paper evaluates strains or composition twins.
- The k-mer paper finds small k-mer models comparable to genome foundation
  models for binning, at orders of magnitude lower cost.
- CompleteBin's gains (+40% NC on simulated CAMI II marine/plant, against
  the best other tool) come from a transformer over TNF patches,
  taxonomy-pretrained with one genome per species, plus depth and a 900 bp
  floor. It is not a nucleotide-token language model, and it reports no
  strain results.
- GenomeOcean (4B parameters) has no binning benchmark yet.
- So the documented strength of these models is separating species. Perfect
  species labels (`S`) bound from above what species-level separation can
  add to v0.

## Results

**Runs.**
- *VM job* `20261204t191828z-e054` (commit `fdb2fe5`, Spot n2-standard-32), 19:20–22:03 UTC. All three sites exited 0; the VM stopped itself and its disk was deleted.
- *Inputs:* E053's logged runs of the D032 default: GI `20261204T130250Z-6a80b3`, Skin `20261204T130828Z-765515`, Oral `20261204T132329Z-b9b5db`.
- *Reproduction:* on every site, offline DAS Tool gives exactly the run's bins, and the rebuilt Leiden grid exactly the run's labels.
- *The Mac pilot on GI* (`pilot-mac-cami2-gastrointestinal.json`, models without `N`) gives the same numbers as the VM, use for use.
- The numbers below are offline evaluations by the harness's evaluator, not logged binner runs.

**Headroom.** Distinct NC genomes on all contigs, per site and summed; H is the gain over D032's 564; the ≥ 2 kb column is summed.

| Labels | Use | GI | Skin | Oral | Sum | H | ≥ 2 kb | Fragment-req. |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| none (D032) | — | 168 | 194 | 202 | 564 | — | 631 | 393 |
| `S` species, all | (d) label candidates | 189 | 273 | 218 | 680 | +116 | 756 | 512 |
| `S` | (a) graph | 185 | 275 | 215 | 675 | +111 | 761 | 505 |
| `S` | (b) split | 182 | 240 | 218 | 640 | +76 | 741 | 471 |
| **`S2k` species ≥ 2 kb** | **all** | **185** | **228** | **214** | **627** | **+63** | **734** | **459** |
| `S2k` | (a) graph | 184 | 225 | 212 | 621 | +57 | 709 | 453 |
| `S2k` | (d) label candidates | 182 | 215 | 213 | 610 | +46 | 712 | 442 |
| `S2k` | (b) split | 179 | 213 | 214 | 606 | +42 | 720 | 437 |
| `S5k` species ≥ 5 kb | (b) split / (d) | 174 / 180 | 205 / 203 | 211 / 207 | 590 | +26 | 657 | 421 |
| `G` genus, all | (d) label candidates | 174 | 216 | 205 | 595 | +31 | 667 | 425 |
| **`G2k` genus ≥ 2 kb** | **(a) graph** | **172** | **211** | **207** | **590** | **+26** | **664** | **420** |
| `G2k` | all | 173 | 206 | 205 | 584 | +20 | 667 | 413 |
| `N` genome's taxid | (d) label candidates | 195 | 344 | 270 | 809 | +245 | 932 | 655 |
| `N` | (a) graph | 190 | 326 | 260 | 776 | +212 | 914 | 616 |

- **(c) label-constrained groups add nothing** (+0 to +2 under every model):
  the long-contig groups already rarely join two species.
- **No site loses.** `S2k` all gains +17, +34 and +12 (GI, Skin, Oral); `G2k`
  (a) gains +4, +17 and +5. Both lose at most 4 pairs per site. Purity rises
  slightly (97% against 96.7%).
- **Skin has most of the headroom.** At ≥ 2 kb, Skin goes from 220 to 288
  with `S2k` and to 243 with `G2k`. TaxVAMB reports 247 there (published;
  our evaluator gives the same tool 90–99% of its count).
- **Where the gains come from.** These are the genome–sample pairs D032
  misses, by loss class:

  | Class (D032 misses) | Pairs | `S` (a) | `S2k` all | `G2k` (a) | `N` (d) |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | contaminated (mixed with another genome) | 148 | 66 | 33 | 11 | 103 |
  | in the pool, not selected | 66 | 35 | 21 | 20 | 35 |
  | short-contig | 193 | 27 | 9 | 4 | 108 |
  | twin | 167 | 4 | 2 | 1 | 77 |
  | mid- and long-contig | 78 | 3 | 16 | 0 | 37 |

  Species labels mostly clean candidates that mix two species, which also
  lets selection take better candidates. Short contigs gain only when they
  are themselves labelled (`S`, not `S2k`).

**Twins are strains of one species** (`twins.py`, `twins-<site>.json`).
- Of the 167 twin pairs D032 misses, 160 mix two genomes of the same species
  (they come from different CAMI OTUs), and 70 of those share their NCBI
  taxid. Species labels fix 2–4 of them.
- Their depth profiles are almost identical too. The distance between the
  two copies' log-depth centres is a median 0.8, 0.9 and 1.2 times the
  missed copy's own depth spread (GI, Skin, Oral). For random pairs of
  different species it is 27–270 times. Only about half the twins exceed
  1.0 and 0–27% exceed 2.0.
- Since the strains' abundances were simulated independently, the likely
  cause is cross-mapping: reads of either strain align almost equally well
  to both, so both get the pair's summed depth.

**Reference overlap.** `N` labels each contig with its genome's own NCBI
taxid. That is what a classifier built on NCBI RefSeq can return on CAMI
II, whose genomes are 2017 RefSeq genomes. `N` more than doubles the
species gain (+245, 43%) and fixes 77 twin pairs; at ≥ 2 kb Skin reaches
382. Published CAMI II numbers from NCBI-based annotation (TaxVAMB's
Kraken2 and Centrifuge runs) can draw on this.

**Costs and an incident.**
- The three earlier VM jobs hung at their first Leiden grid. A spawned
  worker could not reopen its pool's semaphore (`FileNotFoundError` in
  `SemLock._rebuild`), and the main process then waited idle.
  - It happened with fork selection pools before the grid (job
    `20261204t151319z-e054`, stopped by hand after 1 h 14 min), with spawn
    pools (`20261204t163309z-e054`, 40 min), and with the grid alone in its
    own process (`20261204t172816z-e054`, ended by its 90-minute timeout
    after 1 h 31 min).
  - The pipeline's own spawn Leiden pools work on the same VM.
  - `spawncheck.py` started a spawn Leiden pool from a light and from a
    heavy main module in the fourth job: both passed (7 and 11 s).
  - So the cause is specific to `headroom.py`'s real inputs and remains
    unexplained. The fourth job used fork workers for the grid.
- In all, about 6.1 VM-hours (about $5.7, of which $3.1 for the hung
  jobs), against the plan's $2.5–3. The Mac pilot took 70 minutes.

## Verdict and next

**Keep: taxonomy is worth building, as a separately reported,
reference-assisted mode.** Under the rule written before measuring:
- H(`S2k`) = 63 ≥ 28, with every site gaining (+17, +34, +12);
- H(`G2k`) = 26 ≥ 11, so the gain holds even for genus-only labels.

What the oracle says about building it:
- **Uses:** graph cannot-links (a) are the robust core: +57 with species
  labels on contigs ≥ 2 kb, +26 with genus labels. Label candidates (d) and
  splits (b) add to it at species level (*all*: +63).
- **Short contigs** gain only if they are labelled. Labels propagated from
  the ≥ 2 kb contigs, as TaxVAMB's Taxometer does, are the way to reach
  them (the `S` model, +116, bounds it).
- **Taxonomy does not solve twins.** 160 of 167 are same-species strains
  with near-identical depth. They need a strain-aware signal, most likely
  depth that is not blurred by cross-mapping. They are M3's largest class
  that labels cannot reach.
- **Report it honestly.** On CAMI II any classifier overlaps the reference:
  GTDB holds the species, and RefSeq holds the exact genomes (`N`: +245). A
  taxonomy mode is therefore *reference-assisted*. It is compared only with
  reference-assisted tools (TaxVAMB), never folded into v0's
  reference-free headline. Use a GTDB species-representative database,
  which cannot return strain taxids.

**Next (owner's decision on the database):** E055, a real classifier on
Skin, the dev site with most of the headroom and where TaxVAMB leads.
- Classify its contigs, and measure label accuracy against the truth by
  rank and contig length.
- Rerun this note's uses with the real labels, plus a label propagation to
  short contigs.
- Recommended database: Metabuli with GTDB R226 species representatives
  (378 GB, species-level labels, runs within a set RAM cap), on a temporary
  VM disk; it is not stored in the bucket.
- The alternative is MMseqs2 taxonomy with GTDB (TaxVAMB's recommendation;
  size not stated, protein searches are slower).
- Avoid RefSeq-based indexes as the headline: they return CAMI's own strain
  taxids.
