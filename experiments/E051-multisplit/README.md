# E051 — v0's multi-split mode and its first check on the multi-split dev sites

Status: done (2026-12-03) · Verdict: keep (split-and-cluster joins `configs/default.yaml`, D030; v0 is ready for M2's milestone run)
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

**VM job** `20261203t144457z-e051` (commit `daa5b0a`, Spot n2-standard-32,
50 GB pd-balanced): 4 h 14 min, exit 0, all nine runs exit 0, no
preemption, about $4. The machine peaked at 55 GB of 128 GB (Skin CS).
Oral's CS run took 106 minutes: its Leiden grid on one 46-million-edge
graph ran 87 minutes on 9 workers, against the 50–60 estimated (kNN took
15.5 minutes, as estimated).

**Scored runs** (`binbench run`, multi-split scoring; NC pairs, multi,
fragment-required, MQ, assigned and purity on all contigs; wall = binner
stages, the first run of a site includes its marker search; peak = main
process):

| Site | Method | NC | NC ≥ 2 kb | NC pairs | NC multi | NC frag | MQ | Assigned | Purity | Wall (min) | Peak (GB) | Run |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Oral | v0 SC | 196 | 228 | 446 | 146 | 143 | 261 | 46.2% | 96.1% | 30 | 13.4 | `20261203T161907Z-62548f` |
| | v0 SC, no seeds | 196 | 225 | 446 | 146 | 143 | 258 | 45.7% | 96.2% | 22 | 11.3 | `20261203T165001Z-4385f9` |
| | v0 CS | 193 | 222 | 450 | 141 | 139 | 259 | 46.2% | 95.8% | 106 | 11.6 | `20261203T171304Z-8af6c6` |
| | SemiBin2 | 156 | 167 | 298 | 126 | 123 | 213 | 52.6% | 84.3% | 197 | | `20261130T070744Z-2ea7ca` |
| | SemiBin2, BAMs | 163 | 172 | 323 | 136 | 133 | 213 | 52.6% | 84.0% | 140 | | `20261129T165018Z-089711` |
| | VAMB | 146 | 181 | 305 | 117 | 113 | 191 | 50.3% | 78.6% | 77 | | `20261129T153917Z-faf99f` |
| | MetaBAT2 | 111 | 121 | 241 | 82 | 82 | 150 | 45.8% | 73.7% | 5 | | `20261129T142728Z-3bab50` |
| Gastrointestinal | v0 SC | 161 | 171 | 296 | 112 | 105 | 196 | 78.6% | 98.2% | 10 | 11.7 | `20261203T144742Z-d165f6` |
| | v0 SC, no seeds | 161 | 171 | 297 | 111 | 104 | 197 | 79.3% | 97.9% | 5 | 9.0 | `20261203T145834Z-a7f402` |
| | v0 CS | 161 | 169 | 315 | 113 | 106 | 193 | 81.1% | 97.6% | 8 | 9.3 | `20261203T150413Z-638eea` |
| | SemiBin2 | 153 | 159 | 271 | 116 | 108 | 181 | 85.6% | 89.6% | 148 | | `20261130T120351Z-ddeff6` |
| | VAMB | 125 | 140 | 233 | 98 | 92 | 151 | 85.4% | 79.6% | 26 | | `20261130T041644Z-114207` |
| | MetaBAT2 | 111 | 114 | 200 | 74 | 70 | 149 | 82.4% | 80.4% | 7 | | `20261130T042405Z-30b16d` |
| Skin | v0 SC | 186 | 212 | 337 | 123 | 119 | 255 | 57.2% | 95.7% | 21 | 12.6 | `20261203T151254Z-9bbd47` |
| | v0 SC, no seeds | 187 | 215 | 341 | 125 | 121 | 253 | 57.6% | 95.3% | 15 | 10.4 | `20261203T153434Z-3b0657` |
| | v0 CS | 185 | 210 | 339 | 124 | 120 | 251 | 56.5% | 95.4% | 28 | 10.3 | `20261203T155032Z-3515f7` |
| | SemiBin2 | 142 | 165 | 214 | 98 | 92 | 249 | 71.0% | 80.9% | 146 | | `20261130T120413Z-0656dd` |
| | VAMB | 109 | 122 | 181 | 76 | 74 | 175 | 63.0% | 70.2% | 83 | | `20261130T054737Z-4361ea` |
| | MetaBAT2 | 88 | 93 | 145 | 64 | 62 | 152 | 60.5% | 62.1% | 25 | | `20261130T061137Z-7b58bd` |

Summed over the three sites (`summary.py`):

| Method | NC | NC ≥ 2 kb | NC pairs | NC fragment-required | MQ |
| --- | ---: | ---: | ---: | ---: | ---: |
| v0 SC | **543** | **611** | 1,079 | **367** | 712 |
| v0 SC, no seeds | 544 | 611 | 1,084 | 368 | 708 |
| v0 CS | 539 | 601 | 1,104 | 365 | 703 |
| SemiBin2 | 451 | 491 | 783 | 323 | 643 |
| VAMB | 380 | 443 | 719 | 279 | 517 |
| MetaBAT2 | 310 | 328 | 586 | 214 | 451 |

**Against the decision rule.**
1. *Architecture: SC.* CS has 539 NC against SC without seeds' 544, so it
   does not beat SC by more than 1%.
2. *Seeds: kept.* SC without seeds has 544 against 543 with seeds, 0.2%
   ahead (no site lower), well under the 1% the rule asks for.
3. *Readiness: ready.* SC has 543 NC on all contigs (rule: at least 406,
   90% of SemiBin2's 451; it is 120%) and 367 fragment-required (rule: at
   least SemiBin2's 323).
4. *Default:* `multisplit: split-and-cluster` enters
   `configs/default.yaml` (D030).

**What else the numbers show.**
- *v0 leads on every site in both universes:* Oral +40 against SemiBin2's
  split-depth run (+33 against its BAM run), Gastrointestinal +8, Skin +44.
  At ≥ 2 kb, v0 has 611 against SemiBin2's 491 and VAMB's 443.
- *Purer, but less assigned.* Purity is 95.7–98.2% against SemiBin2's
  80.9–89.6%. The assigned fraction is lower (46–79% against 53–86%): v0
  leaves contigs unbinned rather than binning them wrongly.
- *Genome-sample pairs:* 1,079 against SemiBin2's 783. CS finds the most
  pairs (1,104), mostly on Gastrointestinal (315 against 296).
- *Runtime:* SC takes 10–30 minutes per site on 32 vCPUs, marker search
  included. SemiBin2 took 146–197 minutes per site (E047, also 32 vCPUs).
  CS is slower because one graph over all samples limits the Leiden workers
  by memory (9 on Oral).
- *Seeds:* fixing the median-family contigs as Leiden seeds changes at most
  2 genomes per site (E049 had taken them over from COMEBin untested).

**Diagnostics** (`diagnostics.py`, truth after scoring; `diagnostics.json`).
Every setting's offline selection reproduced its run's bins exactly.

| | Oral | Gastrointestinal | Skin | Sum |
| --- | ---: | ---: | ---: | ---: |
| *Depth route:* NC in sample S6 / S0 / S1, SC | 57 | 26 | 32 | 115 |
| the same assembly as a MAM target (E050) | 57 | 28 | 28 | 113 |
| *By genome:* both SC (no seeds) and CS | 185 | 150 | 178 | |
| only SC / only CS | 11 / 8 | 11 / 11 | 9 / 7 | |
| *Offline:* DAS Tool on the SC ∪ CS pools | 200 | 166 | 191 | 557 |
| SC pool without long-contig groups | 183 | 146 | 166 | 495 |
| SC pool with DAS Tool's N50 tie-break | 196 | 160 | 181 | 537 |
| *Ceiling:* genomes with an NC candidate in SC's pool | 206 | 170 | 195 | 571 |
| most that disjoint whole candidates recover | 206 | 169 | 195 | 570 |
| selected (SC) | 196 | 161 | 186 | 543 |
| *Against SemiBin2:* both | 143 | 127 | 129 | 399 |
| only v0 (SC) / only SemiBin2 | 53 / 13 | 34 / 26 | 57 / 13 | 144 / 52 |

- *Depth route.* On the three samples that are also MAM targets, v0 gets
  115 NC from concatenation depth against 113 from mapping every sample to
  each assembly. The coverage dilution the thesis measured does not cost v0
  genomes here.
- *SC against CS.* CS's extra genomes lean a little toward genomes that
  only one sample holds at ≥ 200 kb (18 of its 26, against 14 of SC's 31),
  in line with the thesis's CS niche: pooling adds the small pieces other
  samples hold. They are too few to make CS win. The two pools complement
  each other: selection on their union gains 4–5 genomes per site (557
  against 543).
- *E050's changes carry over.* Without the long-contig groups SC loses 48
  genomes (13–20 per site); the N50 tie-break would cost 6.
- *Selection* takes 543 of the pools' 570-genome ceiling (95%).
- *Against SemiBin2,* every one of the 52 genomes only SemiBin2 recovers is
  fragment-required, most of them present in one sample.
- *Pool losses by distinct genome:* reachable genomes (some sample's
  eligible contigs hold over 90% of its copy) that no candidate recovers as
  NC, classed by their best-covered copy:

  | Class | Oral | Gastrointestinal | Skin | Sum |
  | --- | ---: | ---: | ---: | ---: |
  | short-contig (never together, median contig < 10 kb) | 28 | 2 | 89 | 119 |
  | contaminated (together, mixed, not with a twin) | 29 | 14 | 70 | 113 |
  | twin (together, mixed with a composition twin) | 58 | 10 | 31 | 99 |
  | long-contig (never together, median ≥ 100 kb) | 12 | 13 | 14 | 39 |
  | mid-contig | 5 | 4 | 5 | 14 |
  | reachable genomes, all | 338 | 213 | 404 | |

- *Strict cannot-links.* Of the long-contig genome-sample pairs lost (21,
  51, 28), 13, 43 and 14 have long contigs that share a marker family, so
  E050's groups refuse to join them. Example: OTU_97.326.0 has 105
  families on its main contig, 3 of them twice, and one family on its
  second contig that the main contig also carries. Real genomes carry a few
  duplicated "single-copy" markers.

## Verdict and next

**Keep.** Split-and-cluster is v0's multi-split mode and joins
`configs/default.yaml` (D030). v0 meets M2's gate on every dev dataset:
543 NC on all contigs on the multi-split sites against SemiBin2's 451,
fragment-required 367 against 323, and on the MAM targets 113 against 87.
- *Cluster-and-split* stays an option, not the default: it ties on distinct
  genomes (539), costs more, and its pool adds 4–5 genomes per site when
  pooled with SC's. If a combined pool is not adopted in M3, CS is deleted.
- *Fixed seeds* stay; they change at most 2 genomes per site.
- *Next: M2's first milestone run* on the sealed test sites Airways and
  Urogenital (the prompt is in STATE.md).
- *Then M3,* in the order the diagnostics give, each measured offline on the
  logged pools first:
  1. the combined SC + CS pool (+14 offline, no new idea needed);
  2. cannot-links that tolerate a few shared families (70 of the 100 lost
     long-contig pairs);
  3. composition twins (99 genomes) and short contigs (119), which need a
     better representation.

**Cost.** The VM job: 4 h 14 min on Spot n2-standard-32, about $4,
inside the $4–5 estimate. Downloads to the Mac for the diagnostics (Skin,
GI and Oral contigs, Skin's depth; 2.6 GB) cost cents.
