# E064 — A diverse dev site: CAMI II marine

Status: done (2026-12-11) · Verdict: keep (D044): marine replaces Skin in the decision suite (GI, Oral; marine the holdout); the default stands (163 NC against SemiBin2's 122); M3's mechanisms hold there; next, fragmented genomes
Branch: none planned (harness and operations code on `main`; offline tools in this folder) · Datasets: `cami2-marine` (new, dev); `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` for the loss-class comparison

## Question

Every M3 gain was designed on three human CAMI II sites, and the owner is
right to worry that this tunes v0 to one kind of data. CAMI II marine
stresses a binner differently. E064 makes it a dev site and asks:

1. **Does E063's default (D043) beat SemiBin2 on marine?** On the human dev
   sites it gives 649 NC against SemiBin2's 451 (GI 188/153, Oral 244/156,
   Skin 217/142).
2. **Does each M3 mechanism keep its gain on marine?** Each was frozen on
   the human sites, so marine is a pure holdout for all of them:
   - S4, the misfit tie-break (D040; +5 on the human sites);
   - recruitment after selection: fusion and the likelihood recruiter
     (D041; +24 on top of S4);
   - union fusion with the 4-mer typicality gate (E063; +8);
   - the learned recruiter (D042, D043; +9);
   - its linear-against-deep ablation (E063: equal on GI and Oral).
3. **Where does v0 lose marine's genomes?** Every missed genome gets its
   loss class from E050, E051 and E054: in the pool but not selected, twin,
   contaminated, short-contig, mid-contig, long-contig. Genomes that are
   not reachable from contigs ≥ 1 kb get their own classes. The same
   classes are measured under the default on the three human sites, so the
   next architecture upgrade comes from evidence, not a guess.
4. **Which dev suite next?** The owner suggested replacing the least
   useful, or most redundant, human site with marine.

The owner has decided that M3's milestone on the sealed test sites does
not come next. The work continues on recovering more NC genomes.

## What marine is (before any run)

These facts come from CAMI's setup files (`metadata.tsv`, the ten
`taxonomic_profile_*.txt`, `config.ini`). They were read from the first
6 MB of the setup archive, plus a 20 MB peek at sample 0's assembly. Both
are pieces of the approved download, not stored data.

- **977 entries.** These are 777 genomes and 200 circular elements: 108
  plasmids, 4 viruses and 88 "unknown". Each sample has 5 Gbp of 2 × 150 bp
  reads (ART, mbarc profile, 270 bp inserts).
- **Novelty against the references:**
  - 601 genomes are known strains and 116 new strains;
  - 47 are new species;
  - 13 are a new genus, family or order.
- **Strain-rich.** 60 species hold more than one genome, 557 genomes in
  all. 39 of 93 OTUs hold several genomes.
- **Uneven presence.** All 977 are listed in every sample, but abundance
  varies a lot (log-normal, σ = 2).
  - 220 have abundance > 0 in all ten samples, and 47 in only one.
  - In the multi-split concatenation, most genomes have several copies.
    That gives more tied placements per read than on the human sites.
- **Large and short-contig heavy.** Sample 0's first 87,000 contigs (a
  random-looking slice of about 6% of it):
  - median length 293 bp;
  - 25% of the contigs are ≥ 500 bp, holding 67% of the bp;
  - 8% are ≥ 1 kb, holding 49% of the bp.

  Scaled to all ten samples, that gives about **16 million contigs and
  10.5 Gbp**. About **1.4 million contigs are ≥ 1 kb**, 2.5 times Oral's
  542,000, which is the multi-split size that sets v0's cost. About 4.2
  million are ≥ 500 bp.

**Published marine numbers do not transfer.** They use other protocols,
so they are context, not targets:
- CompleteBin v4 sums per-sample counts and also uses the pooled
  gold-standard co-assembly (355 NC);
- COMEBin uses the pooled GSA (337 NC against 285 for the second-best
  tool).

Our protocol is multi-split on per-sample gold-standard assemblies,
counting distinct genomes, as on the human sites.

## Plan

### Data (job A: a small Spot VM)

Source: PUBLISSO `frl:6425521/marine/short_read/`, with CAMI's
`md5sums.txt` (one MD5 per tarball). The owner approved the download
(about 57 GB) to a Spot VM and the bucket.

`binbench prepare --site marine` is extended for this archive's layout:
- *Inputs.* Per-sample tarballs: `marmgCAMI2_sample_<n>_contigs.tar.gz`
  holds `anonymous_gsa.fasta.gz` and `gsa_mapping.tsv.gz`, and
  `..._reads.tar.gz` holds `anonymous_reads.fq.gz`. There is also the
  setup tarball.
- *Checks.* Every tarball is MD5-checked against CAMI's list while it
  streams. The truth checks are the same as for the human sites: the
  mapping lists exactly the assembly's contigs, at their lengths, each
  with its own sample's prefix.
- *Outputs:*
  - the dataset folder (`contigs.fna.gz`, `truth.tsv`, `prepare.json`) in
    `binner/datasets/cami2-marine/`;
  - the reads, mirrored as `binner/reads/marine/S<n>.fq.gz` with their
    record;
  - the checked contigs and setup tarballs, kept as sources.

The marine bucket data are about 62 GB, about $1.25/month.

### Depth (job B1)

The working depth is D039's product step, as on the human sites. Per
sample, `strobealign -t 15 --use-index -r 150 -p -U -N -1 --st 1.0 -M 200`
against the concatenation, piped into `binner depth sample --separator C`;
then `binner depth merge`. Two samples run at once.
- *A timing slice first:* 1 M pairs of S0. The job stops before mapping
  if the projected mapping time breaks the budget below.
- *Then SemiBin2's split-contig depth* (`--aemb -R 6` on the contig
  halves, as E047), from the mirror.

The card's `depth` is the `sam` table (no `--aemb` table is made; nothing
here needs one).

### Runs (job B2)

Two lanes on one VM:
- **SemiBin2:** `binbench baseline --tool semibin2`, its recommended
  multi-sample route (`multi_easy_bin` steps, self-supervised,
  split-contig depth), then scored with `binbench eval`.
- **v0, logged:**
  - `E064-sam`: `configs/e053.yaml` (D032) on the `sam` depth. This is
    the pool every offline arm starts from, as the human sites' `E060-sam`
    runs are.
  - `E064-default`: `configs/default.yaml` (D043), the headline.

### Offline analyses (job B3)

E063's tools, generalised to take `cami2-marine`. Truth is used only
here, to score and diagnose.
- **Replay check.** S4, then union fusion, then the learned recruiter, on
  `E064-sam`'s pool, must equal `E064-default` exactly. Only then do the
  arms count.
- **Arms,** each on `E064-sam`'s pool:
  1. `sam`;
  2. + S4;
  3. + fusion (d0) + R1 (D041);
  4. union fusion + R1 with the 4-mer typicality gate at α_c 0.05 (E063's
     frozen non-learned configuration);
  5. union fusion + the learned recruiter (the default).
- **Linear against deep.** E063's PyTorch recruiter (`r2x.py`), the
  two-hidden-layer network against `--linear`, on the union fusion's
  components. Both use the frozen rule: logit gap, agreement and
  typicality gates, α = 0.02.
- **Ceilings:** perfect bins on all contigs, and perfect recruitment into
  the default's bins (≥ 1 kb, ≥ 500 bp; E062's `ceiling.py`).
- **Loss classes** (E061's `loss_classes`) under the default's bins, on
  marine and on the human sites' E063 runs. On marine, each missed genome
  is also broken down:
  - by novelty category;
  - by mean abundance;
  - by whether its species has other genomes.

  Unreachable genomes are split three ways:
  - reachable from 500 bp;
  - under 200 kb in every sample;
  - other.

### Cheaper compute: a C3D VM

The owner asked for less than the $12 first estimated.

**Spot prices from Google's billing catalog (2026-12-11):**

| Family | Per vCPU-hour | Per GB-hour |
| --- | ---: | ---: |
| N2 | $0.0190 | $0.00254 |
| C2D | $0.0142 | $0.00190 |
| **C3D** (AMD Genoa) | **$0.0071** | **$0.00095** |

- **C3D is about 2.7 times cheaper than N2** and faster per vCPU. A
  c3d-highmem-30 (30 vCPUs, 240 GB) costs about $0.44/hour, against $1.26
  for an n2-highmem-32.
- **C3D needs its own VM.** It needs gVNIC networking and cannot boot from
  pd-standard, so `dl-binner-cpu` cannot switch to it.
- **The fix:** a second VM, `dl-binner-c3d`. It has the same network,
  service account, IAP tag, OS Login and shielded boot as the first, with
  gVNIC and a 30 GB pd-balanced boot disk ($3/month). `scripts/gcp.sh`
  chooses the VM with `BINNER_VM=c3d`. Job disks are pd-balanced.

**Estimate (Spot; pd-balanced job disks at $0.10/GB-month):**

| Job | Machine | Estimated work | Estimate | Cap (`--max-hours`) |
| --- | --- | --- | ---: | ---: |
| A: download, checks, prepare | c3d-standard-4 + 200 GB | set by PUBLISSO's speed, 2–4 h | $0.15–0.30 | 6 h, $0.43 |
| B1: index, slice, `sam` depth, split depth | c3d-highmem-30 + 300 GB | 0.3 + 3–4.5 + 1–1.5 h | $2.2–3.1 | 9 h, $4.3 |
| B2: SemiBin2 beside the two v0 runs | c3d-highmem-30 + 300 GB | 4–6 h | $2.0–2.9 | 9 h, $4.3 |
| B3: offline tools | c3d-highmem-16 or -30 + 200 GB | 2–3 h | $0.5–1.4 | 5 h, $2.3 |
| **Total** | | | **about $5–8** | **$11.3** |

The same plan on n2-standard-32 or n2-highmem-32 would cost about $15–20.
Mapping is the uncertain part: marine's concatenation is three times
Oral's (9 min per sample at `-M 200` in E060), and its tie sets are larger.
Job B1's slice re-estimates it before any mapping. If the projected total
passes $12, the job stops and the owner is asked.

## Decision rule

Written 2026-12-11, before any marine data exist on our side and before
any run. Marine is not used to tune anything in E064. Every mechanism is
frozen as promoted.

**Q1. The default against SemiBin2** (NC on all contigs, distinct genomes;
NC ≥ 2 kb, MQ, purity and assigned fraction also reported):
- The default **beats** SemiBin2 if its NC is higher.
- Its lead is **kept** if the ratio is at least 1.2. GI's 1.23 is the
  smallest human ratio; the three-site ratio is 1.44.
- A lead below 1.2, or a loss, is **a gap**. The next experiment then
  targets it, before anything else.

**Q2. Each mechanism**, measured as the difference between its arm and
the arm before it on marine (all offline on `E064-sam`'s pool, after the
replay check):
- **transfers:** ΔNC ≥ +3, and purity falls by at most 0.01;
- **neutral:** −2 ≤ ΔNC ≤ +2, and purity falls by at most 0.01;
- **fails:** ΔNC ≤ −3, or purity falls by more than 0.01 (E063's guard).

±2 is the size of per-site differences that tiny changes cause (E051: fixed
Leiden seeds ±2 per site).
- A failing mechanism stays in the default only if the default still wins
  on the new four-site suite. That means the promotion rule (AGENTS.md):
  more NC overall than D041's configuration, and no large loss on any dev
  site. The failure then becomes a named gap for a later experiment.
- *The linear-against-deep arm:*
  - if the network beats the linear softmax by ≥ 3 NC (purity falling by
    at most 0.01), depth matters on marine and D042 is reopened;
  - within ±2, D042 stands;
  - below −2, D042 stands with more evidence.

**Q3. The next upgrade** is chosen from the loss diagnosis by this order,
fixed now:
1. a Q1 gap;
2. otherwise, the loss class with the most missed genomes summed over the
   four sites (distinct genomes per site; marine's count as measured),
   provided the measured truth-labelled ceiling for that class is at least
   10 NC;
3. otherwise the next class.

Marine's classes are reported side by side with the human sites'. A class
that is large on marine but small on the human sites is named as
something only the diverse site shows.

**Q4. The dev suite.** A human site is dropped from the decision suite
only if both hold:
- it shares at least half its genomes (by CAMI genome id or species
  taxid) with another dev site;
- over E060–E064 its per-mechanism verdicts never differed from that
  site's in a way that changed a decision.

Otherwise all four stay. A dropped site keeps `role: dev` as an optional
smoke test. Marine itself is a holdout in E064. Whether it serves as a
design or holdout site later is decided in the verdict.

## Results

### The data, as prepared

Job A (`20261211t131758z-e064-prep` finished it; dataset from
`20261211t124203z-e064-prep`) MD5-checked every tarball against CAMI's
list.

| What | Value |
| --- | --- |
| Contigs | 18,057,427 (1.48–2.22 million per sample) |
| bp | 10,389,109,998 (0.91–1.20 Gbp per sample) |
| Genomes with contigs | 976 of 977 |
| Contigs ≥ 1 kb (v0's eligible) | 1,384,190, 2.6 times Oral's 541,954 |

- **Read mirror:** 51.7 GB, sha256 per file.
- **Mapping speed:** 9.2–9.5 minutes per sample on c3d-highmem-16, with
  strobealign's mapping taking about 360 s of each. That beats the slice's
  137-minute projection for ten samples.

**Overlap with the human sites (`suite.py`).** Marine's species are 2.1%
(GI), 6.5% (Oral) and 5.0% (Skin) shared with the human sites, and no
genome id is shared. The human sites overlap as follows:

| Pair | Shared genome ids | Shared species |
| --- | ---: | ---: |
| Skin and Oral | 7.2% | 48.4% |
| Oral and Skin | 5.5% | 48.0% |
| GI and Skin | 6.3% | 35.0% |

(dl_binner found 313 of Skin's genomes sequence-identical to Oral's, under
other ids.)

### The human sites under the default, for comparison

Loss classes (`losses.py`, job `20261211t141334z-e064-human`, on the E063
runs). Missed genomes by their most recoverable copy:

| Class | GI (268) | Oral (799) | Skin (610) | Three sites |
| --- | ---: | ---: | ---: | ---: |
| NC (the default) | 188 | 244 | 217 | 649 |
| In the pool, not selected | 5 | 7 | 5 | 17 |
| Twin | 2 | 34 | 24 | 60 |
| Contaminated | 9 | 21 | 61 | 91 |
| Short-contig | 6 | 34 | 92 | 132 |
| Mid-contig | 4 | 5 | 4 | 13 |
| Long-contig | 0 | 1 | 2 | 3 |
| Not reachable from 1 kb, reachable from 500 bp | 15 | 66 | 20 | 101 |
| Needs contigs under 500 bp | 36 | 346 | 170 | 552 |
| Under 200 kb in every sample | 3 | 41 | 15 | 59 |

Perfect recruitment of unbinned contigs into the default's bins
(`ceiling_all.py`, local):

| Floor | GI | Oral | Skin | Three sites |
| --- | ---: | ---: | ---: | ---: |
| From 1 kb | +8 | +17 | +21 | +46 |
| From 500 bp | +12 | +26 | +28 | +66 |
| Any length | +13 | +34 | +33 | +80 |

So contigs under 500 bp add only +14 to existing bins. Most genomes in
that class have no bin to recruit into.

### Marine: logged runs (commit `899faa5`, clean)

v0 ran in job `20261211t155614z-e064-runs` (c2d-highmem-16) and SemiBin2
in job `20261211t164759z-e064-semibin2` (c3d-highmem-16).

| Run | Id | NC | NC ≥ 2 kb | MQ | Purity | Assigned | NC pairs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Perfect bins (E064-oracle) | `20261211T194915Z-469689` | 775 | 327 | 775 | 1.0 | 0.995 | 4,657 |
| **v0, the default (D043)** | `20261211T174612Z-54f10c` | **163** | **199** | 198 | 0.9767 | 0.3228 | 683 |
| v0, D032's config (`sam`) | `20261211T155812Z-1434ea` | 145 | 198 | 202 | 0.9807 | 0.3078 | 584 |
| SemiBin2 | `20261211T211259Z-be3221` | 122 | 139 | 173 | 0.9615 | 0.2782 | 414 |
| SemiBin2, before reclustering | `20261211T211403Z-e219dd` | 116 | 132 | 162 | 0.8786 | 0.2783 | 304 |

- **Runtimes on 16 vCPUs:**
  - v0's D032 run took 1 h 48 min; the default took 1 h 57 min, 27 min of
    it the learned recruiter.
  - SemiBin2 took 4 h 21 min.
- **Marine is hard in the all-contigs universe.** 971 of its 976 genomes
  need more than one contig. 56% of its bp sit in contigs under 1 kb, which
  v0's graph never sees, so v0 assigns only 31–32% of the bp. Perfect bins
  give 775 NC on all contigs but only 327 at ≥ 2 kb.

### Marine: M3's mechanisms, one at a time

These are offline, on E064-sam's pool, through `src`; job
`20261211t155614z-e064-runs`. The `src` arm with every mechanism equals
the logged default exactly (163 NC, MQ 198, purity 0.9767, assigned
0.3228).

| Arm | NC | NC ≥ 2 kb | Purity | ΔNC | Rule |
| --- | ---: | ---: | ---: | ---: | --- |
| `sam` (D032) | 145 | 198 | 0.9807 | | |
| + S4 (D040) | 145 | 198 | 0.9824 | 0 | neutral |
| + fusion and the likelihood recruiter (D041) | 153 | 198 | 0.9789 | +8 | transfers |
| union fusion, likelihood recruiter, 4-mer gate (E063) | 154 | 199 | 0.9783 | +1 | neutral |
| union fusion, learned recruiter (D043) | 163 | 199 | 0.9767 | +9 | transfers |

**Recruitment precision (bp of recruited contigs that belong to the bin's
genome; `final63.py`) is about as on the human sites:** 0.879 (D041),
0.879 (E063's likelihood recruiter with the gate) and 0.865 (learned).
The learned recruiter had 0.936 on GI, 0.873 on Oral and 0.847 on Skin.
- *The wrong bp are a different kind:* 15.0 of the learned recruiter's
  22 Mb of wrong bp come from distant genomes without a bin. Only 3.8 Mb
  are strains.
- *Marine's outsiders are fragmented genomes.* Its many unbinned genomes are
  fragmented low-abundance ones, not the strains that dominated the human
  sites' errors.
- *Precision by length band* is 0.79 (500–750 bp) and 0.88 (750–1000 bp),
  where most recruited bp sit.

**Network against linear (Q2b).** E063's PyTorch recruiter (`r2x.py`) ran
on the union fusion's components in job `20261211t212654z-e064-r2`
(c3d-highmem-16, 48 min for the network, 23 for the linear model).

| Recruiter, rule | NC | MQ | Purity | Recruited contigs | Precision (bp) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Network (157 → 384 → 384), logit gap, agree + typ, α 0.02 | 160 | 201 | 0.9784 | 153,689 | 0.893 |
| Linear softmax, same rule | 163 | 198 | 0.9768 | 176,420 | 0.866 |
| Network, MSP, no gate, α 0.1 (E062's rule) | 148 | 202 | 0.9824 | 0 | — |
| Linear, MSP, no gate, α 0.1 | 160 | 193 | 0.9653 | 254,124 | 0.727 |

- **The network is 3 NC behind the linear model.** It is more cautious: it
  recruits 13% fewer contigs at higher precision, and keeps 4.4 Mb fewer
  wrong bp from distant genomes without a bin.
- **The PyTorch linear model gives the numpy product's 163** (purity
  0.9768 against 0.9767). The port holds on a new site.
- **Without the generative gates, the network's softmax again accepts
  nothing** at α 0.1, the overconfidence E063 found on Oral.

### Marine: where the genomes are lost

Loss classes under the default (`losses.py`): of 976 genomes, 163 are NC
and 813 missed. The ≥ 1 kb-reachable classes:

| Class | Missed genomes |
| --- | ---: |
| In the pool, not selected | 13 |
| Twin | 0 |
| Contaminated | 4 |
| Short-contig | 4 |
| Mid-contig | 0 |
| Long-contig | 0 |

So v0 recovers 163 of the 184 genomes that contigs ≥ 1 kb make reachable
(89%; Oral about 70%). The remaining 792 missed genomes are not reachable
from 1 kb:

| Not reachable from 1 kb | Missed genomes |
| --- | ---: |
| Reachable from 500 bp | 47 |
| Needs contigs under 500 bp | 544 |
| Under 200 kb in every sample | 201 (107 plasmids, 87 "unknown" circular elements, 3 viruses, 4 genomes) |

**Abundance decides it.**

| Mean abundance | Genomes | NC | Needs contigs < 500 bp |
| --- | ---: | ---: | ---: |
| < 0.01% | 343 | 0 | 332 |
| 0.01–0.05% | 359 | 46 | 212 |
| 0.05–0.2% | 179 | 89 | — |
| ≥ 0.2% | 95 | 28 (most of the rest are plasmids and other elements) | — |

**Novelty barely matters, once abundance is set.**

| Novelty | NC rate |
| --- | ---: |
| New species | 11 of 47 |
| New strains | 15 of 116 |
| Known strains | 136 of 600 |

Most misses are fragmented.

**Strain-rich species are missed through fragmentation too, not strain
mixing.**

| Genomes in the species | NC rate |
| --- | ---: |
| One | 125 of 530 |
| More than five | 18 of 325, most of them plasmids |

There is no twin loss at all.

**Recruitment ceilings into the default's bins:**

| Floor | NC gained |
| --- | ---: |
| From 1 kb | +7 |
| From 500 bp | +20 |
| Any length | +22 |

Into E064-sam's bins (E062's `ceiling.py`) they are +10 from 1 kb, +50 from
500 bp and +51 at any length. The default took 18 of the 50.
- **Most unbinned bp belong to copies with no bin.** That is 1.2 Gb in
  500–750 bp contigs alone, against 82 Mb for copies with a bin.

### The four sites side by side

Missed genomes by class, under the default:

| Class | GI | Oral | Skin | Marine | Four sites |
| --- | ---: | ---: | ---: | ---: | ---: |
| In the pool, not selected | 5 | 7 | 5 | 13 | 30 |
| Twin | 2 | 34 | 24 | 0 | 60 |
| Contaminated | 9 | 21 | 61 | 4 | 95 |
| Short-contig | 6 | 34 | 92 | 4 | 136 |
| Mid- or long-contig | 4 | 6 | 6 | 0 | 16 |
| Reachable from 500 bp | 15 | 66 | 20 | 47 | 148 |
| **Needs contigs under 500 bp** | 36 | 346 | 170 | 544 | **1,096** |
| Under 200 kb (unreachable) | 3 | 41 | 15 | 201 | 260 |

| Recruitment ceiling into the default's bins | GI | Oral | Skin | Marine | Four sites |
| --- | ---: | ---: | ---: | ---: | ---: |
| From 1 kb | +8 | +17 | +21 | +7 | +53 |
| From 500 bp | +12 | +26 | +28 | +20 | +86 |
| Any length | +13 | +34 | +33 | +22 | +102 |

## Verdict

**Keep: marine is a dev site, and the default stands (D044).** The
pre-registered rule, applied:

- **Q1: the default beats SemiBin2 on marine,** 163 NC against 122 (ratio
  1.34 ≥ 1.2, so the lead is kept). The ≥ 2 kb universe gives 199 against
  139, and purity is 0.977 against 0.962. Four-site totals: 812 against
  573.
- **Q2: no M3 mechanism fails on marine:**
  - S4 is neutral (0 NC, purity +0.0017);
  - recruitment (D041) transfers (+8, purity −0.0035);
  - union fusion with the 4-mer gate is neutral (+1, −0.0006);
  - the learned recruiter transfers (+9, −0.0016).

  The default needs no change.
- **Q2b: the network is −3 NC against the linear softmax** (160 against
  163, purity +0.0016), so D042 stands, with more evidence. On a site with
  other genomes, depth again bought caution, not genomes.
- **Q3: the next upgrade targets fragmented genomes.**
  - Q1 shows no gap. The largest loss class over the four sites is the
    genomes that need contigs under 500 bp: 1,096 (GI 36, Oral 346, Skin
    170, marine 544).
  - Its measured recruitment ceiling into existing bins is +16 NC (+1, +8,
    +5, +2), over the bar of 10.
  - Perfect bins make every one of these genomes NC, but most have no bin
    to recruit into. So the upgrade must build bins, not only recruit.
  - The genomes reachable only from 500 bp (148) are part of the same
    problem.
  - E065 starts with an oracle that measures whether contigs of 150–999 bp
    carry a separable signal.
- **Q4: Skin leaves the decision suite.** The suite is GI and Oral for
  design, with marine as the holdout. This is a revision, made after the
  results at the owner's request (2026-12-11).
  - *As pre-registered, the rule kept all four sites.* By genome id, Skin
    and Oral share 5.5–7.2% of their genomes; by species, 48.4% and 48.0%.
    Skin's verdicts had changed decisions in E061 and E062.
  - *Why the rule was revised.* The owner judged four dev sites too
    demanding for what the three human sites add, and the rule turned out
    mis-specified on both counts:
    - CAMI gives the same genome a different id on each site, so overlap by
      id understates it. By sequence, 313 of Skin's 610 genomes are
      identical to Oral genomes (51%; the Skin card, from dl_binner), which
      meets the 50% bar.
    - "Its verdicts never differed" is the wrong test for a holdout, whose
      job is to differ. Marine now gives a far more independent check
      against over-tuning: 2–7% shared species against 48%.
  - *Which human site goes:* Skin, not GI.
    - Oral and Skin are the redundant pair; GI shares little with either.
    - Oral holds the most strains and twins, and 346 fragmented genomes for
      E065's target.
    - GI is the cheapest site and carries the near-identical-twin case.
  - *What is given up:* Skin's two holdout catches (E061's NC-first
    selectors, E062's strain merges). Skin keeps `role: dev`, so a
    strain-related mechanism can still be confirmed there.
  - *Totals on the new suite (GI, Oral, marine):* the default gives 595 NC
    (188 + 244 + 163), SemiBin2 431, and perfect bins 1,798. Skin, reported
    apart, gives 217 against 142.

**What E064 settled beyond the rule:**
- **Marine is a different test.** It shares only 2–7% of its species with
  the human sites. Its weak point is fragmentation, not strains: v0
  recovers 89% of the genomes reachable from 1 kb, and loses no twin.
- **The recruiter's errors differ there too.** They are distant genomes
  without a bin, not strains.
- **Low abundance decides recovery,** not novelty.
- **The sub-500 bp class is partly a property of gold-standard
  assemblies.** CAMI keeps every read-covered fragment from 150 bp, and a
  real assembler would not assemble a genome at 1–3× coverage this way. A
  gain there should be checked on real data with CheckM2.

## Errors and costs

**Errors, all caught before they cost more than cents. Data and plumbing:**
- CAMI's setup tarball lists `genome_to_id.tsv` twice, the second time as a
  hard link (two failed starts).
- C3D has its own 24-vCPU regional quota, which `regions describe` does not
  list. The planned c3d-highmem-30 could not start, so the jobs used
  c3d-highmem-16.
- The job script's plumbing failed four times:
  - `timeout` cannot run a shell function;
  - a copy into a missing folder;
  - an input the mode did not need;
  - an older `scratch` folder on the cpu VM's boot disk.
- E063's `arms63.py` wrote its fusion cache without creating the folder,
  which existed on the Mac only. The network-against-linear step therefore
  reran as its own job.

**A real trap:** closing my SSH session stopped the VM user's systemd
manager, and with it a `gcloud` upload of the job (journal of the previous
boot). The runner now enables lingering (`docs/cloud.md`).

**Costs, Spot list prices (estimated from runtimes):**

| Job | Machine | Hours | Cost |
| --- | --- | ---: | ---: |
| A (download, checks, prepare, mirror; three short failed starts) | c3d-standard-8 + 100–150 GB | 0.8 | $0.10 |
| B1 (`sam` depth for ten samples, split depth) | c3d-highmem-16 + 300 GB | 3.0 | $0.83 |
| Human loss classes (three short failed starts) | e2-highmem-8 + 60 GB | 0.5 | $0.12 |
| B2a (v0's two runs, offline steps) | c2d-highmem-16 + 250 GB | 5.6 | $2.85 |
| B2b (SemiBin2) | c3d-highmem-16 + 250 GB | 4.5 | $1.20 |
| B3 (network against linear) | c3d-highmem-16 + 150 GB | 2.1 | $0.53 |
| Setup checks on the new VM | c3d-standard-4 | 0.3 | $0.02 |
| **Total** | | | **about $5.7** |

That is under the approved $12. The same plan on N2 machines was
estimated at $15–20.

**Standing costs:**
- The new VM's boot disk is 30 GB pd-balanced, $3.00/month.
- Marine adds 63 GB to the bucket, about $1.27/month: 51.7 GB of reads,
  6.9 GB of dataset and 4.7 GB of run outputs. The run outputs include the
  per-sample tied-placement classes, which can remake depth variants
  without mapping.
- The Mac ran only GI-sized checks (and Skin's and Oral's 20–45 s ceiling
  scripts).
