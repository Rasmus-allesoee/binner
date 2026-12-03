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

**Cost estimate** (credits, Spot n2-standard-32 at $0.93/hour). It was
provisional, then refined from the Mac measurements before the VM run (see
Results).
- First estimate: about 3–5 VM-hours for nine runs and their scoring, plus a
  job disk: about $3–5. Cap 10 hours, at most about $10.
- Refined: about 4.5 VM-hours, about $4–5. Cap 9 hours, at most about
  $8.5.
- The owner approved the spend in advance (2026-12-03).

## Results

**Single-sample check: passed** (commit `7313837`, `configs/e051-sc.yaml`,
label `E051-mam-check`).
- On each MAM target the SC config gives bins byte-identical to E050's runs:
  Oral s6 `20261203T134433Z-ace29d` (57 NC), Gastrointestinal s0
  `20261203T134514Z-19678e` (28) and Skin s1 `20261203T135107Z-7d507c` (28).
- So are `selection.tsv`, all 96 Leiden labellings, the seed contigs and the
  long-contig groups. This also checks the leaner Leiden workers (one graph
  at a time, edges added from NumPy, weights passed directly).
- The largest Leiden worker on Skin s1 (3.97 million edges) peaked at
  0.89 GB, about 175 bytes per edge with the interpreter. The memory cap
  assumes 200 bytes per edge plus 0.5 GB.
- kNN with OpenBLAS limited to one thread per chunk was no faster on the Mac
  (8.0 s against 8.7 s for 30,000 contigs), so kNN is unchanged.

**Scaling on the Mac** (`scaling.py`, Skin S1 + S13 + S15, 99,472 contigs,
497 Mbp; 8 threads; runs logged only in a scratch run log):

| Stage | SC | CS |
| --- | ---: | ---: |
| markers (once per input, then cached) | 384 s | (cached) |
| features | 42 s | 43 s |
| kNN | 43 s (3 graphs) | 120 s (1 graph) |
| graph edges | 8.28 million | 8.51 million |
| Leiden, 96 runs | 694 s, 8 workers | 1,073 s, 5 workers (memory cap) |
| selection | 24 s | 22 s |
| whole run | 20 min | 21 min |
| largest Leiden worker | 0.89 GB | 1.58 GB |
| summed peak, all processes | 5.1 GB | 5.5 GB |

- Leiden costs the same per edge in both modes: 6.6–7.0 µs per edge and
  run on one Mac thread. Per-sample graphs only make it more parallel,
  because each worker needs less memory.
- kNN grows with the square of the contigs in a graph: about 1.2 × 10⁻⁸ s
  per contig pair on 8 Mac threads.
- Markers run at about 1.3 Mbp/s on 8 Mac threads.
- A Leiden worker peaks at about 186 bytes per edge including the
  interpreter. The cap's 200 bytes plus 0.5 GB holds.
- The subset was scored ad hoc as a sanity check only (it chooses nothing):
  SC 62 NC distinct (81 pairs, purity 96.9%), CS 58 (79, 94.8%).

**Extrapolated to the full sites on n2-standard-32** (32 vCPUs, 128 GB,
taken as 4× the Mac's 8 threads; edges about 83 per contig):

| Site | Contigs ≥ 1 kb | Edges | Markers | SC Leiden | CS kNN | CS Leiden workers | CS Leiden |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gastrointestinal | 154,716 | 13 M | 6 min | 5 min | 1 min | 28 | 5 min |
| Skin | 330,931 | 28 M | 7 min | 10 min | 6 min | 14 | 23 min |
| Oral | 541,954 | 46 M | 8 min | 16 min | 15 min | 9 | 50–60 min |

- Everything fits in 128 GB. The largest is CS on Oral: 9 workers of about
  9 GB, plus the main process, about 85 GB.
- Features (single-threaded, 2.5–3.5 min per run), reading the assembly,
  selection and scoring add about 6–10 minutes per run.
- Per site, three runs: Gastrointestinal about 40 minutes, Skin about 80,
  Oral about 140. With setup, **about 4.5 VM-hours**.
- *Cost:* Spot n2-standard-32 at $0.93/hour, plus a 50 GB pd-balanced job
  disk (under $0.10). **About $4–5; at most about $8.5 at the 9-hour cap.**

## Verdict and next

Pending.
