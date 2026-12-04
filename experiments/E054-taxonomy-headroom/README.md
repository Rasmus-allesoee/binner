# E054 — Taxonomy headroom: what perfect species labels would add to v0

Status: running (2026-12-04) · Verdict: —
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

(after the measurements)

## Verdict and next

(after the measurements)
