# State — 2026-12-06

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Five experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054 (D033): perfect taxonomy has a large headroom, so M3 builds a
  reference-assisted taxonomy mode.
- E055 (D034): a real classifier keeps on Skin. v0 has that mode, off by
  default.
- E056 (D035): the mode keeps on GI and Oral. It is v0's reference-assisted
  configuration and joins M3's milestone run.
- E057 (D036): EM over tied reads on the multi-split concatenation is
  dropped. Correct depth is still the lever for twins (oracle +41 NC), so
  the next step is EM within each assembly.

**v0** (`configs/default.yaml`, D032, reference-free):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.
- *Taxonomy mode* (`taxonomy_candidates: true`,
  `configs/e055-taxonomy.yaml`): one extra candidate per species and sample
  from a taxa file. Reference-assisted: reported apart, never the headline.

**Results so far** (NC on all contigs unless noted):

| Dev site | Reference-free (D032) | Taxonomy mode | Oracle depth (E057) |
| --- | ---: | ---: | ---: |
| Gastrointestinal | 168 | 181 | 182 |
| Oral | 202 | 211 | 229 |
| Skin | 194 | 232 | 194 |
| **Three sites** | **564** (631 at ≥ 2 kb) | **624** (702) | **605** (661) |

- SemiBin2 gives 451 on the three dev sites (491 at ≥ 2 kb). MAM targets:
  v0 114 against 87.
- *Published, for orientation (TaxVAMB, at ≥ 2 kb, another evaluator):* GI
  174, Oral 222–251, Skin 247. The taxonomy mode gives 189, 246 and 267.
- *Test references (E052):* v0 250 NC on Airways + Urogenital against
  SemiBin2's 216. TaxVAMB reports 238 on Airways at ≥ 2 kb against v0's 163.

**E057** ([note](experiments/E057-strain-aware-depth/README.md)):
- *Ceiling (CAMI's true abundances, 1 MB downloaded with the owner's
  approval):* 100 of the 167 missed twin pairs are separable by true
  abundance, against 38 with today's depth. Missed twins carry about half
  their partner's coverage in samples where they are absent: cross-mapping.
- *Job (Spot VM, about $3.70 with failed launches):* strobealign 0.20.0
  `--aemb`, patched to write equivalence classes and run EM over tied
  placements. Rule result H3 = −20 (beside), −85 (replacing): **drop**.
- *Why:* 49–91% of mapped bases tie between copies of one sequence in
  different sample assemblies. EM treats those copies as competitors and
  scatters each genome's contigs (spread 0.58 against 0.22).
- *Oracle depth:* +41 NC and 71 twin pairs (13 / 11 / 47). The kNN
  same-genome share rises on every site.
- *Per-assembly EM (Mac, from the saved classes, GI only):* 10 of 19 twin
  pairs separable (card 1, oracle 17), with a better kNN share; in v0 +1 NC
  (169; oracle 182). Oral holds 106 of the 167 twin pairs and decides.
- A Mac v0 run reproduced the VM's D032 run on every metric: Mac tests
  compare directly with VM runs.

**M3's remaining targets** (plan.md): twins via per-assembly EM depth
(next); short contigs via recruitment or a better representation; genus
candidates (own experiment); the last 42 long-contig pairs.

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  Dev runs: Oral `20261204T132329Z-b9b5db`, GI `20261204T130250Z-6a80b3`,
  Skin `20261204T130828Z-765515`. MAM runs: `20261204T130213Z-4ba9f1`,
  `20261204T130303Z-3fe28e`, `20261204T130830Z-a975c0`.
- Reference-assisted: `configs/e055-taxonomy.yaml` (digest `7be186b74c51`).
  Runs: GI `20261205T133547Z-b76ad4`, Oral `20261205T134243Z-8e8524`, Skin
  `20261205T052636Z-07e846`.
- The test sites stay sealed until M3's milestone run (bins and pools in
  the bucket only). The milestone job also classifies them with Metabuli
  (D035; about $4).
- Nothing in flight. The VM is TERMINATED; E057's job disk is deleted.
- E057's outputs in the bucket (`binner/runs/E057/<site>/`): per-sample
  `aemb/` (plain and EM abundances, equivalence classes, 0.6–2.9 GB per
  site), the depth tables, the run folders; oracle tables in
  `binner/runs/E057/oracle/`. The patched strobealign builds with
  `experiments/E057-strain-aware-depth/build-strobealign-em.sh`.
- Local data, all ignored by Git:
  - contigs and depth of Skin, GI and Oral in `data/` (about 3 GB);
  - `data/cami2-taxonomy/`: CAMI's metadata, taxdump, the genome-taxonomy
    table and E057's true abundances (truth; about 426 MB);
  - `scratch/E057/vm/cami2-gastrointestinal/`: GI's classes and the
    per-assembly depth tables (about 0.7 GB); caches and logs in
    `scratch/E050/`–`E057/` (safe to delete).
- `scripts/gcp.sh` now runs gcloud with the `gcloud-crc32c` helper off,
  because macOS blocks it (docs/cloud.md). Download through
  `scripts/gcp.sh gcloud storage ...`.
- Unresolved: spawned Leiden workers hung on the VM when started from
  experiment scripts. Experiment scripts use fork workers there.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; the region's SSD quota
  is 812 GB.
- The binner repo's VM jobs have used about $65. E057 cost about $3.70
  (Spot n2-standard-32 for 3.7 h, 300 GB pd-balanced).
- Prices come from Google's billing catalog API (docs/cloud.md).
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 406 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of
  E051–E057, CAMI's taxonomy files, the dev sites' taxonomy files.
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E058: per-assembly EM depth on the three dev sites. It needs no new
mapping, since E057 saved every sample's equivalence classes. Oral holds
most twins, and its twins differ more than GI's, so EM has more evidence
there.

> Start M3's next experiment in the binner repo: E058, per-assembly EM
> depth for composition twins (M3 target 3, after E057). First read
> STATE.md, AGENTS.md, docs/lessons.md (E057 section), docs/decisions.md
> (D036), and the E057 note with assembly_em.py, depth_diagnostics.py and
> results.py.
> 1. Write experiments/E058 with the question and a keep/change/drop rule
> before any run: EM within each sample's assembly over the equivalence
> classes E057 saved (binner/runs/E057/<site>/aemb/), replacing the card's
> depth and beside it, on the three multi-split dev sites, with E057's H3
> thresholds against D032's 564. E057 found that EM over the whole
> concatenation scatters genomes (−20 NC at best), while per-assembly EM
> separated 10 of GI's 19 missed twin pairs (card 1, oracle 17) but gained
> only +1 NC on GI (oracle +14).
> 2. Make the per-assembly EM fast first: assembly_em.py took up to 21
> minutes per GI sample in numpy, and Oral's classes are about 5× larger.
> For example, add a mode to the strobealign patch that runs the EM from a
> classes file with a contig-to-assembly map (the patch's EM did 1,000
> iterations on Oral in 2–3 minutes), and test it against assembly_em.py
> on GI.
> 3. One Spot VM job (cost estimate first): per-assembly depths for all
> three sites, the twin and kNN diagnostics, and v0 runs (replace, beside),
> with run ids.
> 4. Verdict, docs, STATE; commit, push; recommend the next prompt. If it
> keeps, plan how the depth enters the product (a truth-free depth step)
> and the next steps toward the oracle's +41 NC: ties by alignment score,
> bin-informed EM, a non-redundant pan-assembly (E057's note).
> Follow AGENTS.md's hard rules (sealed test data, truth never in
> src/binner, run ids for every number, Spot jobs that stop themselves, ask
> before anything that costs real money or downloads external data).
