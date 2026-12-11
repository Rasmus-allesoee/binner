# E064 — A diverse dev site: CAMI II marine

Status: planned (2026-12-11) · Verdict: —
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

(Marine results pending.)

## Errors and costs

(Pending.)
