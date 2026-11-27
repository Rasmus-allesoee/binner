# Benchmarks

How we measure progress and compare with published binners. Status 2026-11-27:
this protocol is a **draft**. Milestone 1 ([plan.md](plan.md)) verifies the details
against the papers, then fixes the dev/test split. Items marked *verify* are not
yet checked.

## Metrics

Computed by `binbench` (`src/binbench/metrics.py`) from contig-to-genome truth,
in the style of AMBER, the CAMI evaluator:

- **purity** of a bin: bp of its majority genome / bin bp. Contamination is
  1 − purity.
- **completeness**: bp of the majority genome in the bin / that genome's size.
  By default the size is the genome's total bp in the assembly
  (assembly-conditional, as in AMBER). Pass reference genome sizes to score
  against the full genome instead.
- **NC genomes (headline)**: genomes with a bin of completeness > 90% and
  contamination < 5%. Each genome counts once per level. Gold-standard
  assemblies make single-contig genomes easy wins ([lessons.md](lessons.md)),
  so NC is also split two ways:
  - by the recovering bin (`nc_single_contig`, `nc_multi_contig`): does that
    bin hold one or several of the genome's contigs? A bin can hold several
    contigs of a genome whose longest contig alone would be NC.
  - by the genome (`nc_fragment_required` out of `genomes_fragment_required`):
    genomes whose longest contig is at most 90% of the genome size, so no
    single contig can be NC. This is the honest count of fragmented genomes
    recovered, and the main diagnostic for grouping quality.
- **MQ genomes**: completeness > 50% and contamination < 10%. The full grid is
  completeness 50/70/90 against contamination 5/10.
- **Secondary**: bp-weighted purity, assigned fraction of bp, per-genome best
  bin, runtime and peak memory.
- **Diagnostics, not headline**: single-contig versus multi-contig genomes,
  length strata, and where unrecovered bp went (unassigned, split, merged).
  These come from the per-bin and per-genome tables in `runs/<id>/metrics.json`.

The strict inequalities and the 200 kb minimum bin size used by many
comparisons are *verify* items. The dataset card sets them in `protocol`:
`min_bin_bp` (bins smaller than this are discarded), `min_contig_bp` (only
contigs at least this long are scored; shorter ones leave both the truth and
the bins, and assembly-conditional genome sizes shrink to match) and
`split_separator` (multi-split). Unknown protocol keys are errors.

Real data without truth will use CheckM2 completeness/contamination. Keep it
separate from truth-based numbers, because CheckM2 favours some error patterns
([lessons.md](lessons.md)).

## Protocol

The default is **multi-sample binning with multi-split** (introduced by VAMB and
used by SemiBin2 and COMEBin):
1. assemble each sample separately (or use per-sample gold-standard assemblies);
2. concatenate the assemblies with sample-prefixed contig ids (`S1C123`);
3. map every sample's reads to the concatenation to get a contig × sample depth
   table;
4. bin all contigs together;
5. split every bin by sample before scoring.

The card's `protocol.split_separator` tells `binbench` how to split.

*Verify in milestone 1:* the papers' exact steps, minimum contig length, minimum
bin size, which contigs are scored, whether NC counts are summed over samples,
the read mapper, and the depth definition. Our numbers are comparable to
published ones only when these match. Published numbers we cannot reproduce
under our own harness are reported as published only.

Other protocols are allowed when a dataset needs them (single-sample, or MAM from
the thesis), but each card must name its protocol.

**Concatenated versus multi-assembly mapping (owner's note, 2026-11-27).** The
thesis compared two multi-sample set-ups:
- **CSB** (concatenated sample binning): the multi-split protocol above.
- **MAM** (multi-against-multi): each sample's assembly is binned on its own,
  with every sample's reads mapped to it.

CSB's concatenated assembly makes mapping and binning much heavier in memory
and runtime. MAM allows working on one sample at a time, which suits fast dev
loops, at the cost of fewer genomes and less resolution per run. Milestone 1
step 3 decides the dev-loop protocol. Headline comparisons stay on
multi-split, where the published numbers are.

## Datasets (proposed roles)

The cards in `datasets/` are authoritative. Proposed roles, to confirm in
milestone 1:

| Dataset | Kind | Proposed role | Why |
| --- | --- | --- | --- |
| CAMI II toy human, Oral | simulated, GSA, 10 samples | dev | dl_binner's main dev set; heavily inspected |
| CAMI II toy human, Gastrointestinal | simulated, GSA | dev | used early in dl_binner (E001/E005) |
| CAMI II toy human, Skin | simulated, GSA | dev | prepared but never scored in dl_binner; 313/610 genomes identical to Oral |
| CAMI II toy human, Airways | simulated, GSA | **test** | untouched |
| CAMI II toy human, Urogenital | simulated, GSA | **test** | untouched |
| CAMI III toy human gut, subjects 2–10 | simulated reads, our own assemblies | **test** (realism) | untouched; read-assembled; subject 1 was E009 |
| CAMI III toy human gut, subject 1 | simulated, MEGAHIT | dev | dl_binner E009; assembly-limited |
| CAMI II Oral, pooled GSA as dl_binner used it (`dlbinner-oral-pooled`) | simulated, pooled GSA, 10-sample depth | dev (ready) | E044's legacy comparison; not the default protocol |
| Real human gut (to choose) | real, CheckM2 | later | real-data check |

The CAMI II toy human dataset (49 samples over five body sites) is at
https://cami-challenge.org/datasets/toy-human-microbiome-project/ (archive
`frl:6425518`). CAMI III toy human gut (20 samples, 10 subjects × 2 time
points, short and long reads) is at
https://cami-challenge.org/datasets/toy-human-gut/. The CAMI III *challenge*
data have restricted terms and stay out of scope unless a decision says
otherwise.

## Baselines

These are run in our harness with recommended settings, each in its own pixi
environment:
- SemiBin2, the strongest reference so far;
- COMEBin;
- VAMB, and TaxVAMB if feasible;
- MetaBAT2, a classic, fast floor;
- `configs/baseline-hdbscan.yaml`, our transparent floor.

GenomeFace is listed if it is runnable. These five were chosen because they are
among the strongest published binners and report CAMI II results, which lets us
validate the harness against their numbers. Newer tools are audited for ideas
and possible inclusion in milestone 1 step 3 ([plan.md](plan.md)):
CompleteBin, SCGBinner, DCVBin, QuickBin, LorBin, MetaCAT, REMAG and 2026
releases. Published numbers go in the table below with exact sources once
milestone 1 verifies them.

| Dataset | Tool | NC (published) | Source | NC (our harness) | Run id |
| --- | --- | ---: | --- | ---: | --- |
| *to fill in milestone 1* | | | | | |
