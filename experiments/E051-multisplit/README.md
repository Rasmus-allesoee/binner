# E051 — v0's multi-split mode and its first check on the multi-split dev sites

Status: running (2026-12-03) · Verdict: pending
Branch: exp/E051-multisplit · Datasets: `cami2-oral`, `cami2-gastrointestinal`, `cami2-skin` (multi-split); `cami2-oral-mam-s6`, `cami2-gastrointestinal-mam-s0`, `cami2-skin-mam-s1` (single-sample check)

## Question

v0 (D029) beats SemiBin2 on the three single-sample MAM targets: 113 NC on
all contigs against 87, and 65 against 53 on fragment-required genomes. M2's
gate and its milestone run are on multi-split data: per-sample assemblies
concatenated, each sample's reads mapped once to the concatenation, bins split
by sample before scoring. There SemiBin2 recovers 156 (Oral), 153
(Gastrointestinal) and 142 (Skin) NC on all contigs (E047, split depth).

1. **Can v0 bin multi-split sites at all, and how close does it get to
   SemiBin2?** As it is, v0 would cluster the whole concatenation. A genome
   present in three samples then carries three copies of every marker, which
   DAS Tool scores as contamination, so such a bin is never selected.
2. **Which multi-split architecture suits v0?** The owner's thesis compared
   two ways to bin a concatenation:
   - *cluster-and-split (CS)*: cluster all samples' contigs together, then
     split each cluster by sample. VAMB's multi-split mode works this way.
   - *split-and-cluster (SC)*: learn features over all samples, then cluster
     each sample's contigs on their own. SemiBin2's `multi_easy_bin` works
     this way.

   SC beat CS in 65% of decided per-genome contests, mostly on completeness.
   CS kept a niche in genomes present in few samples, where pooling samples
   gives a cluster enough contigs. The thesis measured other tools; this
   checks it for v0, with no learned representation.

## Plan

Written before any VM run (2026-12-03).

**What SC and CS mean for v0.** Both use the same marker table and the same
features, z-scored over every contig of the site (v0's equivalent of
"features learned over the whole pool"). Both split candidates by sample
before marker scoring, so a candidate never mixes samples. Both run DAS Tool
once per sample, so each sample is its own selection problem, as in MAM
binning.
- *SC:* one exact kNN graph per sample, its own 96-run Leiden grid, its own
  seed contigs (the sample's median marker family), and long-contig groups
  along that graph.
- *CS:* one kNN graph and one Leiden grid over the whole concatenation, then
  every cluster split by sample. Long-contig groups follow the graph's
  same-sample edges only.
- *No fixed seeds in CS.* v0 fixes the contigs of the median marker family
  in separate Leiden communities (COMEBin's rule). In a concatenation, every
  genome copy brings its own seed. Fixed seeds would hold a genome's copies
  in separate communities and spread its other contigs among them. That
  defeats the pooling CS exists for, so CS runs without fixed seeds.
- So three settings run:
  - *SC*, with seeds: the default's setting;
  - *SC without seeds*;
  - *CS*, without seeds.

  SC without seeds against CS is the clean architecture contrast. SC with
  and without seeds measures the seeds.

**Code** (`src/binner`, tests first):
- `binner run --separator C`, and `binbench run` passes the card's
  `split_separator`. The separator is a property of the input, as in
  SemiBin2 and VAMB, so one config serves single-sample and multi-split
  datasets.
- Config key `multisplit`, with three values:
  - `off`, the default: the input is binned as one sample, as before. The
    key is in `ADDED_KEYS`, so E049's and E050's digests do not change;
  - `split-and-cluster`;
  - `cluster-and-split`, which refuses `leiden_fix_seeds: true`.
- With one sample (no separator, as on the MAM targets) both modes are the
  old pipeline. *Check:* on the three MAM targets, `split-and-cluster` gives
  bins identical to E050's runs.
- `candidates.npz` gains each contig's sample, so `load_pool` still rebuilds
  the pool. Run stats gain peak memory per stage.

**Scaling on the Mac first.** Skin samples S1, S13 and S15: 99,472 contigs
≥ 1 kb, 30% of Skin; S1 is the Skin MAM target's assembly.
- Time and peak memory per stage (markers, features, kNN, Leiden per worker,
  selection) for SC and CS, extrapolated to the full sites.
- The full sites at ≥ 1 kb: Oral 541,954 contigs (largest sample 87,725),
  Gastrointestinal 154,716 (38,927), Skin 330,931 (107,457).
- Measured already: a Leiden worker needs about 145 bytes per graph edge at
  its peak. CS on Oral's whole graph (about 43 million edges) would need
  6–10 GB per worker, so 32 workers would not fit in 128 GB. Fix before the
  VM run: workers capped by memory, one graph cached per worker, edges added
  from NumPy.

**VM run.** One Spot job on n2-standard-32 (32 vCPUs, 128 GB): Gastrointestinal,
Skin, then Oral, three runs each (labels `E051-sc`, `E051-sc-noseeds`,
`E051-cs`). The marker table is cached per site and shared by its three
runs. Each run's folder and log line go to the bucket as soon as it ends, so
a preemption loses only the run in progress.

**Measured** (`binbench run`, multi-split scoring from the cards, as E047):
- NC on all contigs (headline) and at ≥ 2 kb;
- NC genome-sample pairs, MQ, bp-weighted purity, assigned fraction, wall
  time and peak memory;
- NC by genome class: multi-contig and fragment-required;
- against SemiBin2 (split depth; on Oral also from BAMs), VAMB and MetaBAT2
  (E046, E047). The floor does not scale to these sites.

**Diagnostics** (truth, after scoring, experiment folder only):
1. *Depth route.* Samples S6, S0 and S1 are the MAM targets' assemblies. Their
   NC pairs here, against E050 on the MAM targets (57, 28, 28), show what
   concatenation depth costs v0 compared with every-sample-to-each-assembly
   mapping (the thesis measured a mean depth ratio of 0.627).
2. *SC against CS by genome:* the genomes only one mode recovers, by genome
   class and by how many samples carry the genome.
3. *Union pool:* DAS Tool per sample on the union of the SC and CS pools,
   offline. It says whether a combined pool is worth building.
4. *Ceiling and loss classes* on the chosen setting's pool, per sample, as in
   E049 and E050: what the pool offers, what selection takes, and why
   reachable genomes are lost (long-contig, short-contig, twin,
   contaminated).
5. *Attribution:* the chosen pool without the long-contig groups, and with
   DAS Tool's N50 tie-break. Do E050's two changes still pay off here?

**Decision rule.**
1. *Architecture.* CS is chosen only if its summed NC on all contigs over
   the three sites beats SC without seeds by more than 1%. CS costs more,
   and the thesis favours SC. Otherwise SC.
2. *Seeds.* SC keeps its seeds unless SC without seeds beats SC with seeds by
   more than 1% overall and loses no site by more than 2 genomes.
3. *Readiness for M2's milestone run.* The chosen setting must reach both:
   - summed NC on all contigs of at least 406, 90% of SemiBin2's 451
     (156 + 153 + 142);
   - fragment-required NC of at least SemiBin2's 323 (123 + 108 + 92).
   - *Ready:* the next step is M2's first milestone run on Airways and
     Urogenital.
   - *Not ready:* the diagnostics name what E052 fixes.
4. *Default.* Either way, the chosen setting enters `configs/default.yaml`
   (D030). It changes nothing on single-sample inputs; the MAM check above
   shows that.

**Cost estimate** (credits, Spot n2-standard-32 at $0.93/hour). Provisional;
it is refined from the Mac measurements before the VM run.
- About 3–5 VM-hours for nine runs and their scoring, plus a 100 GB
  pd-balanced disk: about $3–5.
- Maximum-runtime cap 10 hours: at most about $10.
- The owner approved the spend in advance (2026-12-03).

## Results

Pending.

## Verdict and next

Pending.
