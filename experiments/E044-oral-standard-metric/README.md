# E044 — Our old best versus SemiBin2 on the standard metric

Status: done (2026-11-27) · Verdict: modify (rebuild selectively, not wholesale)
Branch: none (no `src/binner` change) · Datasets: `dlbinner-oral-pooled`

## Question

On the standard AMBER-style metric, where do dl_binner's best Oral bins stand
against native SemiBin2? Is the gap in representation or in grouping? This
decides what milestone 2 rebuilds (D020; lessons 1 and 3).

## Plan

Written before any score was seen (2026-11-27).

**Data.** `dlbinner-oral-pooled`: CAMI II Oral pooled gold-standard assembly as
dl_binner used it. It has 1,286,547 contigs, 1.670 Gbp and 797 genomes, with
10-sample measured depth. `prepare.py` builds the truth from dl_binner's
evaluator-only join. It checks every contig against CAMI's
`gsa_pooled_mapping_fixed.tsv`, and every input against its recorded SHA-256.

**Outputs scored**, all on the same assembly and contig ids:

| Label | Output | Contigs binned | Bins |
| --- | --- | ---: | ---: |
| `E044-e032-post` | dl_binner E032 post partition (E031 learner → E023 → E032 selection, no taxonomy) | 108,734 | 3,294 |
| `E044-e040-tax-post` | dl_binner E040 taxonomy post partition (adds a GTDB taxonomy adapter; reference-assisted) | 124,068 | 3,329 |
| `E044-semibin2` | SemiBin2 2.6.1 `single_easy_bin`, 10 BAMs, self-supervised, defaults (2,500 bp cutoff chosen by its own rule) | 60,211 | 724 |

SemiBin2's `contig_bins.tsv` holds every contig it clustered. With the 200 kb
floor, the scored bins are exactly its 455 emitted FASTA bins (checked).

**Protocol** (card): genome size is assembly-conditional over all GSA contigs,
bins under 200 kb are discarded, and thresholds are strict. Pre-registered
sensitivities, applied identically to all three:
- **A:** no bin floor (`--min-bin-bp 0`);
- **B:** only contigs ≥ 2,500 bp are scored (`--min-contig-bp 2500`). This is
  the common eligible universe: SemiBin2 sees nothing shorter, dl_binner bins
  down to 500 bp.

**Reported:** NC; NC split by genome (`nc_fragment_required` out of
`genomes_fragment_required`, defined in commit 733d0e4 before scoring) and by
bin; MQ; bp-weighted purity; assigned fraction.

**Loss accounting** (diagnostic). For every fragment-required genome a tool does
not recover as NC, the failure is classified by where its bp went:
- *impure:* the best bin has completeness > 90% but contamination ≥ 5%;
- *split:* more than 90% of the genome is in scored bins, but no bin has > 90%;
- *unbinned:* at most 90% of the genome is in scored bins. Report how much of
  the missing bp lies in contigs under the tool's length cutoff (ineligible).

**Representation diagnostic.** k = 10 nearest neighbours (Euclidean)
- *Pool:* the 60,211 contigs ≥ 2,500 bp.
- *Queries:* all pool contigs, excluding self, plus up to 10,000 sampled
  contigs (seed 0) in each shorter band (500–999 and 1,000–2,499 bp).
- *Measures:* the mean fraction of neighbours from the query's genome, top-1
  accuracy, and the ceiling `min(k, n_genome − 1)/k`, by length band and for
  fragment-required versus other genomes.
- *Representations:*
  - dl_binner's E040 student embedding: 64-d unit sphere, the E031 learner
    plus the taxonomy adapter, under the E040 bins;
  - three raw-input references from the same features: tetranucleotide
    frequencies (z-scored), log depth (z-scored), and both with equal block
    weight.

  E032's exact E031 embedding (sha `08a4deb…`) is not retained locally.
  SemiBin2 never writes its embedding to disk.
- *Per-genome purity:* the mean same-genome neighbour fraction of a genome's
  pool contigs.

**How the results map to a verdict** (stated now):
- **Rebuild the old pipeline wholesale?** Only if a dl_binner output has NC ≥
  SemiBin2 under the primary protocol and is within 10% of SemiBin2 on
  `nc_fragment_required`. If its lead comes only from genomes that one contig
  can recover, rebuild only the parts that carry that lead (intact long
  contigs, marker selection). Take grouping of fragments from SemiBin2-style
  methods.
- **Representation or grouping?** Take the fragment-required genomes that
  SemiBin2 recovers as NC and E040 does not, and look up their per-genome
  purity in E040's embedding. Purity ≥ 0.8 for most of them means a grouping or
  selection failure. Purity < 0.5 for most means a representation failure.
  Anything else means both.
- **Does the learner add information?** It does only if the embedding's
  same-genome fraction on ≥ 2,500 bp queries beats the best raw-input
  reference by ≥ 0.05.

## Results

The protocol is the card's, with 200 kb bins, unless a column says otherwise.
Run ids are in `results/runs.jsonl`. Diagnostics are computed from the same
bins and truth by `diagnose.py`, and stored in `diagnostics.json`.

| Output | NC | NC, single-contig-capable (of 162) | NC, fragment-required (of 635) | MQ | Purity | Assigned | Run |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| E032 post | 221 | 162 | 59 | 299 | 93.3% | 53.8% | `20261127T215833Z-e3dcbb` |
| E040 taxonomy post | **222** | **162** | 60 | **300** | 93.1% | 55.2% | `20261127T215847Z-380f9f` |
| SemiBin2 | 150 | 77 | **73** | 211 | 81.3% | 59.9% | `20261127T215901Z-9824b7` |
| SemiBin2, pre-reclustering (post hoc) | 68 | 22 | 46 | 92 | 50.5% | 60.0% | `20261127T221138Z-bc1e8b` |

**Sensitivity A: no bin floor.** No output's NC or MQ changes. Runs:
`…215838Z-10968f`, `…215852Z-b52651`, `…215906Z-cb7c9b`.

**Sensitivity B: only contigs ≥ 2,500 bp scored.** 183 single-capable and 455
fragment-required genomes remain.

| Output | NC | Single-capable | Fragment-required | MQ | Run |
| --- | ---: | ---: | ---: | ---: | --- |
| E032 post | 234 | 162 | 72 | 303 | `…215842Z-4910b5` |
| E040 taxonomy post | **239** | **162** | 77 | 303 | `…215857Z-9c399b` |
| SemiBin2 | 184 | 77 | **107** | 235 | `…215910Z-8bc0e6` |
| SemiBin2, pre-reclustering | 101 | 22 | 79 | 116 | `…221142Z-445640` |

**The tools are complementary.**
- Primary protocol: the union of E040's and SemiBin2's NC genomes is 253,
  against 222 for E040 alone. SemiBin2 adds 31 fragmented genomes; E040 adds
  85 single-capable and 18 fragmented ones.
- ≥ 2,500 bp universe: the union is 280 against 239.

**Where the losses are.** These are the fragment-required genomes a tool does
not recover, in the primary universe:
- *dl_binner:* E040 leaves 534 unbinned, 41 split and 0 impure.
  - Of the unbinned genomes' 740 Mb gap, 54% is eligible but unassigned, 15%
    sits in bins under 200 kb, and 30% is below its 500 bp cutoff.
  - In the ≥ 2.5 kb universe, 66% of the gap sits in small bins.
- *SemiBin2:* 462 unbinned, 76 split and 24 impure.
  - 99% of its gap lies below its 2,500 bp cutoff; it assigns every eligible
    contig.
  - In the ≥ 2.5 kb universe its losses become 227 split and 79 impure.
  - All 85 single-capable genomes it misses sit in a bin with > 90% of the
    genome but ≥ 5% contamination: they were merged.
  - 45% of its bp is in bins under 90% purity, against 12% for E040.

**Representation.** k = 10 nearest neighbours among the 60,211 contigs ≥ 2.5 kb.
Each cell is the mean fraction of a query's neighbours from its own genome.

| Representation | 0.5–1 kb | 1–2.5 kb | 2.5–5 kb | 5–10 kb | 10–50 kb | ≥ 50 kb | ≥ 2.5 kb, fragment-required |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| E040 embedding (dl_binner) | **0.188** | **0.328** | 0.453 | 0.525 | 0.598 | 0.563 | 0.496 |
| Raw TNF + log depth (z-scored) | 0.147 | 0.287 | 0.442 | **0.541** | **0.621** | **0.609** | **0.497** |
| Raw TNF only | 0.050 | 0.118 | 0.220 | 0.288 | 0.358 | 0.373 | 0.261 |
| Raw log depth only | 0.035 | 0.090 | 0.196 | 0.300 | 0.375 | 0.477 | 0.254 |
| Ceiling | 0.605 | 0.867 | 0.996 | 1.000 | 0.998 | 0.821 | 0.996 |

Queries: 10,000 sampled contigs per short band, and every pool contig in the
≥ 2.5 kb bands. Of the 60,211 pool contigs, 60,012 belong to fragment-required
genomes. Top-1 accuracy gives the same picture (`diagnostics.json`).

**The 31 fragment-required genomes that SemiBin2 recovers and E040 does not.**
- They are small fragmented genomes, with a median of 5 contigs ≥ 2.5 kb.
- E040 binned a median of 100% of each one's bp (in bins of any size), but
  spread it over 2–6 bins; only one genome sits in a single bin.
- In E040's embedding, 21 of 31 have per-genome purity < 0.5 and 5 have
  purity ≥ 0.8 (median 0.39).
- Normalised by the reachable maximum, 23 have ≥ 0.8 and 5 have < 0.5 (median
  1.00): their other long contigs are usually all among the 10 nearest
  neighbours.
- The ≥ 2.5 kb universe tells the same story, with 41 genomes: 22 have raw
  purity < 0.5, and 29 have normalised purity ≥ 0.8.

**Runtime.** These were recorded by dl_binner on a 4-vCPU VM; this harness did
not measure them, and the setups differ.
- SemiBin2 fit: 147 min, 26.5 GB peak, plus about 35 min of BAM checks.
- E040: 5.7 h over all stages, including 1.5 h of taxonomy annotation (44 GB
  peak) and 1.6 h of learner training.

## Verdict and next

**Do not rebuild the old pipeline wholesale.**
- Under the pre-stated rule: E040 leads on NC (222 against 150). On
  fragment-required genomes it reaches 82% of SemiBin2 (60 against 73), short
  of the 90% the rule needs.
- Its whole lead is genomes a single contig can recover: 162 of 162 against 77.
- On the common ≥ 2.5 kb universe, SemiBin2 recovers 39% more fragmented
  genomes (107 against 77).
- This matches dl_binner's own count: SemiBin2's "genuinely fragment-required"
  T90 was 73.

**Grouping, not representation, is dl_binner's weak part.**
- The pre-stated rule used raw per-genome purity and would say
  "representation": 21 of 31 are below 0.5.
- That rule turned out to be confounded, which only became visible from the
  results. These genomes have about 5 long contigs, so raw purity cannot
  exceed about 0.4 with k = 10. I am revising the rule **post hoc** and saying
  so here.
- With purity normalised by its ceiling, 23 of 31 are ≥ 0.8. E040 had all of
  their DNA in bins, near each other in its embedding, yet split them across
  2–6 bins and never joined them.
- dl_binner's other loss is the same failure: about 400 Mb of eligible DNA left
  unassigned or in sub-200 kb bins.

**The old learner adds nothing on long contigs.**
- On contigs ≥ 2.5 kb, its embedding equals z-scored TNF + log depth (0.496
  against 0.497). The pre-stated bar was +0.05.
- It helps only below 2.5 kb (+0.04). Do not port it as it is.

**SemiBin2's weak part is purity.**
- It merges genomes: all 85 single-capable misses are merges, and 45% of its
  bp is in bins under 90% purity.
- Its marker-guided reclustering supplies much of its fragmented-genome
  recovery: from 46 to 73 genomes, and from 79 to 107 at ≥ 2.5 kb.

**What milestone 2 should rebuild:**
1. a simple representation (z-scored TNF + log depth to start), where a
   learned one must beat it on this kNN diagnostic by ≥ 0.05;
2. high-recall grouping that joins a genome's fragments (graph or density
   clustering);
3. marker-guided splitting of merged clusters, as SemiBin2's reclustering does;
4. intact long contigs as candidate bins, dl_binner's strength;
5. marker-based selection over the whole candidate pool, in the style of DAS
   Tool or Binette.

The 253-genome union shows the prize. Whether a truth-free selector can claim
it is lesson 2's open question, and the next experiment (E045).

**Limits.**
- This is one pooled, heavily inspected dataset, not the default multi-split
  protocol, so its numbers are not comparable with published CAMI II results.
- E040 is reference-assisted (GTDB taxonomy). E032, which has no taxonomy, is
  within 1 NC of it.
- The representation tested is E040's student embedding. E032's exact E031
  embedding is not retained.
- SemiBin2 never writes its embedding, so its representation is unmeasured.
- kNN purity is local and does not capture cluster-level separability.
