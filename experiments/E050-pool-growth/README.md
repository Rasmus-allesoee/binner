# E050 — Grow v0's candidate pool where E049's loss table points

Status: running · Verdict: —
Branch: exp/E050-pool-growth · Datasets: `cami2-oral-mam-s6`, `cami2-gastrointestinal-mam-s0`, `cami2-skin-mam-s1`

## Question

E049's v0 recovers 97 NC genomes on all contigs (55, 21, 21) against
SemiBin2's 87. Selection takes 97 of the pool's 105-genome ceiling, so **the
candidate pool is the limit**: it offers no NC candidate for 87 of 192
reachable genomes (D028). Can three targeted changes recover genomes in the
loss classes they aim at, without losing others?

1. **Long-contig groups** (16 genomes "never together", median contig
   ≥ 100 kb). Leiden's RBER model with contig length as node size makes
   joining two Mbp contigs cost 17–160 against an edge weight of at most 1,
   so no run of the grid can ever put them together.
2. **Marker-guided splitting** (13 genomes "together but contaminated" that
   are not composition twins). Some candidate holds more than 90% of each,
   but never at 95% purity. SemiBin2's reclustering splits such bins with
   k-means seeded by marker contigs.
3. **Size before N50 in DAS Tool's tie-break** (6 genomes lost in
   selection). A part of a genome that ties the whole on marker score wins
   on N50 because it drops short marker-free contigs, and ends at 87–90%.

Each change also reports M2's gate on fragment-required genomes: v0 has 49
against SemiBin2's 53.

## Plan

Written before any scored run (2026-12-03).

**Loss classes.** Fixed from E049's run on each target (all contigs; truth
used only here, in the experiment folder):
- *long-contig:* reachable, no candidate holds 90% of it ("never together"),
  median eligible contig ≥ 100 kb (E049: 1 + 11 + 4 = 16);
- *short-contig:* never together, median contig < 10 kb (1 + 0 + 30 = 31);
- *twin:* together but contaminated, mixed mostly with a composition twin
  (15 + 6 + 6 = 27);
- *contaminated:* together but contaminated, no twin (3 + 0 + 10 = 13);
- *tie-break* and *marker estimate:* in the pool's ceiling but lost in
  selection (6 and 3).

`classes.py` recomputes these from E049's `ceiling.json`, `selection_loss.json`
and the truth, and checks the counts above.

**Design measurements** (experiment folder, before the scored runs). Each
option's candidates are added to E049's pool for each target. Reported per
option and loss class: genomes that gain an NC candidate (union), genomes in
the whole-candidate ceiling, extra candidates and runtime. Also, offline, DAS
Tool on the grown pool, scored with truth, so that an option that adds noise
the selector falls for shows up before any scored run.
1. *Long-contig options:*
   - A: the same 96-point Leiden grid with unit node sizes;
   - B: the same grid with node size √length;
   - C: groups of mutually-near long contigs (≥ 100 kb) that share no marker
     family, built by single linkage over increasing feature distance with
     marker cannot-links; every union formed is a candidate.

   The cheapest option that recovers most of the 16 goes on. A and B change
   the null model of every genome, not only long ones, so their effect on
   the other classes is reported too.
2. *Splitting* (D): every distinct pool candidate whose median marker family
   (over the families it carries) sits on at least two of its contigs is split
   by length-weighted k-means on v0's features. k is the number of such
   contigs, and the centres start at them (SemiBin2's rule). Each part with a
   marker becomes a candidate.
3. *Tie-break* (E): DAS Tool's ranking by (score, N50, size) against
   (score, size, N50).

**Into `src/binner`,** tests first, for the options kept by the design
measurements. New behaviour gets config keys whose defaults keep v0:
- `leiden_node_sizes` (list; default `[length]`) for A or B;
- `long_groups_min_bp` (0 = off) for C;
- `split_candidates` (default false) for D;
- `dastool_tie_break` (`n50` or `size`; default `n50`) for E.

`candidates.npz` gains the node-size model of each run and the extra
candidates, so that the pool can be rebuilt exactly. (After the design
measurements only C and E remain, so the node-size field was not added.)

**Scored runs.** `binbench run --config configs/e050.yaml --label E050-pool`
on each target, Mac only. Reported as in E049: NC on all contigs (headline)
and at ≥ 2 kb, MQ, purity, assigned fraction, runtime, and NC by genome class
(single-capable or fragment-required).

**Diagnostics** (truth, after the scored runs): E049's `ceiling.py` and
`selection_loss.py`, rerun on the grown pool (`rerun_e049.py`). Per loss class,
how many genomes each change recovered: a selected NC genome counts for the
change whose candidate (or tie-break) produced its bin. Offline re-selection
with each change left out shows what each one adds or costs.

**Decision rule** (stated before any scored run):
- **Keep** (merge; `configs/e050.yaml` becomes `configs/default.yaml`): the
  summed NC on all contigs rises from 97 to at least 103, and no target drops
  by more than 2.
- **Modify** otherwise.
- Either way, **drop** any change that recovers no genome in its own loss
  class (leave-one-out re-selection), and do not promote it.
- M2's gate (fragment-required NC ≥ SemiBin2's 53) is reported separately;
  it does not decide this experiment.

**Cost.** Mac only, no cloud. Each target took 3–14 minutes in E049; the
added Leiden runs and splitting should keep each under about 30 minutes.

**Design results** (`classes.py`, `design.py`, `split_check.py`;
2026-12-03, before any scored run). `classes.py` reproduces E049's counts
exactly (16, 31, 27, 13, 6, 3). For the base variant with the N50 tie-break,
the offline selection gives E049's bins contig for contig on all three
targets, so the offline numbers below are what the binner would output.

*Grown pools, all three targets summed* (NC on all contigs; per target Oral,
GI, Skin):

| Variant | Long-contig genomes with an NC candidate (of 16) | Contaminated (of 13) | NC, N50 tie-break | NC, size tie-break | E049 genomes lost (size) | Purity, size (%) |
| --- | ---: | ---: | --- | --- | ---: | --- |
| E049 pool | 0 | 0 | 97 (55, 21, 21) | 102 (56, 21, 25) | 0 | 93.6 / 99.1 / 96.3 |
| A: + unit-size grid | 6 | 1 | 103 (58, 25, 20) | 109 (59, 27, 23) | 5 | 92.9 / 96.7 / 93.2 |
| B: + √length grid | 7 | 0 | 102 (55, 24, 23) | 109 (56, 26, 27) | 1 | 93.4 / 98.5 / 93.2 |
| unit grid instead of bp | 6 | 1 | 102 | 105 | 6 | |
| √length grid instead of bp | 7 | 0 | 103 | 106 | 4 | |
| C: + groups, mutual 1-nearest | 6 | 0 | 103 | 108 (57, 23, 28) | 0 | |
| C: + groups, mutual 5-nearest | 8 | 0 | 105 | 110 (57, 24, 29) | 0 | |
| C: + groups, all pairs | 11 | 0 | 109 (56, 28, 25) | 114 (57, 28, 29) | 0 | 93.6 / 98.7 / 96.2 |
| **C: + groups along kNN edges** | **10** | 0 | **108 (56, 28, 24)** | **113 (57, 28, 28)** | **0** | **93.6 / 99.4 / 96.2** |
| same, contigs ≥ 50 kb | 7 | 0 | 102 | 107 (55, 24, 28) | 2 | |
| same, contigs ≥ 200 kb | 9 | 0 | 106 | 111 (57, 26, 28) | 0 | |
| D: + splits | 0 | 2 | 98 (56, 21, 21) | 103 (57, 21, 25) | 0 | 93.6 / 99.1 / 95.2 |
| C (kNN) + D | 10 | 2 | 109 | 114 (58, 28, 28) | 0 | 93.6 / 99.4 / 95.2 |
| C (kNN) + A | 10 | 1 | 107 | 113 (59, 30, 24) | 5 | 92.9 / 96.8 / 94.5 |
| C (kNN) + B | 11 | 0 | 107 | 114 (56, 30, 28) | 1 | 93.4 / 98.6 / 94.3 |

- *Groups of long contigs are the strongest option, at no cost.* Every
  union formed by single linkage over the kNN graph's edges between contigs
  ≥ 100 kb, with shared marker families as cannot-links, makes 10 of the 16
  long-contig genomes NC in the pool (all 4 on Skin, 1 on Oral, 5 of 11 on
  GI). Selection takes all 10, loses no E049 genome, and purity holds. The
  groups number 40–99 per target and take well under a second.
- *All pairs instead of kNN edges* adds one genome (Skin 27214.0). Its two
  contigs are not graph neighbours, so it joined them only because nothing
  blocked a late, distant merge, and it made one more chimeric bin on GI
  (purity 98.7% against 99.4%). Merging only graph neighbours is the
  principled rule, and it stays O(edges) on larger data, so the kNN version
  goes on.
- *A second node-size grid adds nothing on top of the groups* (113 and 114
  against 113). It costs a second 96-run grid: unit sizes took 31, 456 and
  380 s and √length 39, 350 and 400 s on Oral, GI and Skin. Its extra
  candidates also mislead selection. Unit sizes lose 4–5 of E049's Skin
  genomes and cut GI's purity from 99.1% to 96.7%. As a replacement for bp
  sizes, both lose 4–6 E049 genomes. Dropped: neither A nor B enters
  `src/binner`.
- *Splitting recovers none of its 13 genomes in selection* (2 Oral genomes
  in the union, 1 twin selected), and costs 1.1 points of purity on Skin.
  `split_check.py` shows why. The median-family rule does split the right
  candidates (into 2–6 parts), but on Skin the k-means parts holding the
  genome are only 25–81% pure. The closest is 4563.0, 85.8% complete at 99.7%
  purity. Seeded k-means in v0's feature space cannot sort short, noisy
  contigs, which is the representation limit E049 found for the short-contig
  class. By the rule's drop clause, applied here at the design stage, D is
  dropped and is not in the scored config. Its prototype stays in
  `generators.py`.
- *The size tie-break* adds 5 genomes on the E049 pool alone (Oral 1, Skin
  4), and 5 on top of the groups. It loses none.

**Settings fixed from these** (`configs/e050.yaml`, digest `44806faecb64`):
v0's settings plus `long_groups_min_bp: 100000` (groups along kNN edges;
`binner.groups`) and `dastool_tie_break: size`. The 100 kb floor was fixed
in the plan; 50 kb and 200 kb do worse (107 and 111).
`binner.groups` reproduces the prototype's groups exactly, in order, on all
three targets. The offline expectation for the scored runs is therefore 113
(57, 28, 28).

The leave-one-out attribution after the scored runs (`attribution.py`)
compares the full config against the config without groups and against the
N50 tie-break.

## Results

## Verdict and next
