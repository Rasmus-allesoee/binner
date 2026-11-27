# E044 — Our old best versus SemiBin2 on the standard metric

Status: running · Verdict: — 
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

*(pending)*

## Verdict and next

*(pending)*
