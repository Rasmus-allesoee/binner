# E072 — The learned encoder as a fast product stage

Status: running (2026-12-21) · Branch: `exp/E072-encoder-stage`
Datasets: `prjna820119-megahit-s3` (probe), `prjna820119-megahit` (decides NC),
`cami2-oral-megahit` and `cami2-marine-megahit` (purity guard, D051); the gold-standard suite
at promotion (milestone, reported)

## Question

E071 (D053) showed that a contrastive encoder, SemiBin2's training reimplemented in
`enc71.py`, takes the real gut cohort from 221 to 312 NC. It is not a product: it reads split
depth (each contig's two halves per sample) from a second mapping to a FASTA of halves, and it
trains for 100 minutes per sample (2.5 hours on marine's ten samples, 16 vCPUs). Can it become
a `binner` stage that makes its own split depth and trains several times faster, without
losing what it gained?

## Plan

**Product changes** (all off by default until promotion):
- `binner depth sample --halves` also writes each contig's two halves' plain depth from the SAM
  it already reads: each mate's bases go to the half holding its alignment's midpoint, split
  1/n over tied placements as plain depth is. Halves are `len // 2` and the rest, as
  SemiBin2's `split_contigs`. The two halves' bases add up to the plain column exactly (a
  test). `binner depth merge --halves` makes one table, `binner run --split-depth`.
  No second mapping is needed.
- `features: encoder` (`binner.encoder`, PyTorch CPU in the default environment, D052): the
  E071 recipe, with its constants as config keys. Each sample's model gets the same seed,
  so its embedding does not depend on the other samples or the order they run in. Pairs are
  gathered batch by batch instead of materialized (E071 built two 4-million-row arrays per
  epoch, about 4.7 GB per training).
- **Equivalence check (Mac):** for one cohort sample, the same split depth and seed, the stage
  reproduces `enc71.py`'s embedding (same recipe).

**Probe** (job 1; `prjna820119-megahit-s3`, 3 samples, CheckM2; split depth from the product
on a fresh mapping of all eight samples, which also checks that the depth columns equal the
card's). Arms change one thing from A0 unless stated:

| Arm | Recipe | Work per sample vs A0 |
| --- | --- | ---: |
| A0 | E071's recipe: per-sample models, 15 epochs, up to 4 million random negatives per epoch | 1 |
| B | up to 1 million negatives | 1/4 |
| C | up to 400,000 negatives | 1/10 |
| D | C, 8 epochs | 1/19 |
| J | the best of B–D, one model trained on all samples' contigs | 1/(that x samples) |
| L | the chosen recipe with a third of the Leiden grid (percentile 100 only: 32 runs) | Leiden 1/3 |

**Rule, written before any run:**
- *Halves:* A0 must reach at least 121 NC (E071's 124 with the second mapping, less 3). If it
  does not, the product's halves are compared with the aemb halves before any speed arm counts.
- *Speed:* the chosen recipe is the fastest arm with NC ≥ A0 − 3 and Q ≥ 0.99 x A0's Q. It
  must hold the same with a second seed (the owner's worry: a fast recipe must not be brittle).
  J is chosen over per-sample models only if it also passes; L only if it passes on top.
- *Speed target:* on the cohort (8 samples, 16 vCPUs) the encoder's wall time is no longer than
  the binner's own stages without the pooled pass (E071: 40 minutes); the stretch goal is 15.
- *Validation* (job 2, once): the chosen recipe with the pooled pass, entirely through the
  product (`binner depth sample --halves`, `features: encoder`). **Keep and promote** if the
  cohort gives ≥ 309 NC with Q ≥ 398.8 and the five samples outside the probe ≥ 185 (E071: 188),
  and the purity guard holds on Oral and marine real against the current default (D051:
  purity not down by more than 0.01; an NC fall over 10% means *change*). If the fast recipe
  fails but A0 holds, promote A0 and record the speed as not reached (*change*). Then rebase
  `configs/taxonomy.yaml` on the new default and run the gold-standard suite (milestone,
  reported).

**Budget:** job 1 about 4 hours (mapping 8 samples, A0's training, five fast arms, CheckM2),
about $1; job 2 about 5 hours (mapping Oral and marine, three runs), about $1.5; the gold
suite about $2–3. Within the $8.

## Results

(pending)
