# E045 — Truth-free marker selection over complementary candidates

Status: running · Verdict: —
Branch: none (no `src/binner` change) · Datasets: `dlbinner-oral-pooled`

## Question

E044 found that dl_binner and SemiBin2 fail in opposite ways and that their NC
union is 253 genomes, against 222 for the better one alone. Can a truth-free
selector that scores bins only by single-copy marker genes claim that union?
This tests milestone 2's selection stage before we build it (D021). It also
settles lesson 2: in E043, no truth-free score picked the best bins.

## Plan

Written before any selection was run (2026-11-28). Truth was used only for
the targets below (`ceiling.py`).

**Candidate pools.** These are the bins of every size, exactly as the tools
emitted them. All come from E044's `data/dlbinner-oral-pooled/bins/`.

| Pool | Inputs | Input bins |
| --- | --- | ---: |
| primary (reference-free) | E032 post (3,294 bins), SemiBin2 final (724), SemiBin2 pre-reclustering (255) | 4,273 |
| secondary | E040 taxonomy post (3,329) instead of E032; reference-assisted | 4,308 |

**Marker evidence.** We use dl_binner's Oral evidence (`quality-evidence.json`,
sha256 `e8d44c1d…`), with HMM coordinates taken from its domain cache
(`domains.json`, sha256 `55317c8c…`).
- *Panel:* SemiBin2's own `marker.hmm` (commit `e92a621`): 111 profiles in 107
  bacterial single-copy families. Four alias profile pairs map to one family.
- *Calls:* genes from pyrodigal 3.6.3 in metagenome mode on every contig of at
  least 90 bp, searched with pyhmmer 0.11.0 at the trusted cutoffs.
- *Filters already applied in dl_binner:*
  - a domain must cover at least 50% of its HMM;
  - genes that hit two families (4) are dropped;
  - overlapping same-family domains on one contig are merged.
- *Result:* 59,442 loci on 23,686 contigs.

**Marker counting**, fixed here:
1. **One copy per gene and family.** Ribosomal L6 has two Pfam domains per
   protein, which the old evidence lists as two loci 534 times. Counted as
   loci, every genome would look contaminated.
2. **Genes split across contigs.**
   - When a gene crosses a contig end, both fragments are partial. The 50% HMM
     coverage filter already drops the smaller fragment unless the split is
     close to even.
   - For the remaining cases: two partial copies of one family on different
     contigs of the same bin count as one gene when their HMM intervals
     overlap by at most 10% of the HMM length.
   - A sensitivity run turns this rule off.
3. **Quality**, CheckM-style:
   - completeness = families present / 107;
   - contamination = extra copies / 107.

**Selectors.** Both are re-implemented from their source code in
`agent_context/tools_repo/` (`select.py`) and run with their defaults.
- **DAS Tool 1.1.**
  - *Score:* unique/107 − 0.6 · duplicated families/unique − 0.5 · extra
    copies/107.
  - *Selection:* repeatedly take the best bin, ranked by score, then contig
    N50, then size. Emit it if its score is at least 0.5. Remove its contigs
    from every other bin, then rescore those bins.
  - *Stop:* when the best score is ≤ 0, or after 11 picks below 0.5.
  - Bins without markers are never scored.
- **Binette 1.x.**
  - *Intermediate bins:* build intersections, differences and unions over
    every set of mutually overlapping input bins.
    - Intersections and differences need completeness ≥ 40% and size
      ≥ 200 kb.
    - Unions need contamination ≤ 10% and size ≤ 10 Mb.
    - Every result must be 200 kb–10 Mb.
  - *Score:* completeness − 2 × contamination.
  - *Selection:* keep bins with completeness ≥ 40% and contamination ≤ 10%,
    then take them greedily by score, N50, and original before intermediate.
    Each taken bin discards every bin that overlaps it.

**Deviations from the tools.** Both selectors use the 107-family panel above.
DAS Tool normally uses its own 51 bacterial and 38 archaeal sets, and keeps the
better score per bin. Binette normally uses CheckM2. The Oral community is
bacterial, so a missing archaeal set should cost little. CheckM2's learned
estimates are likely better than marker counts, so this tests the simplest
marker selector.

**Targets** (`ceiling.py`, `ceiling.json`). Each output is scored alone under
the card's protocol (200 kb bins).
- *Union:* the genomes that at least one input recovers as NC.
- *Ceiling:* the most NC genomes reachable by choosing pairwise disjoint input
  bins, taken whole, with truth. It is an exact integer programme. DAS Tool's
  trimmed bins could in principle pass it.

| Pool, universe | Inputs: NC (fragment-required) | Union NC: single-capable / fragment-required | Truth-assisted ceiling |
| --- | --- | --- | --- |
| primary, card protocol | E032 221 (59), SemiBin2 150 (73), pre-reclustering 68 (46) | **253**: 162 / 91 | **253**: 170 E032 + 37 SemiBin2 + 46 pre-reclustering bins |
| secondary, card protocol | E040 222 (60), SemiBin2 150 (73), pre-reclustering 68 (46) | 253: 162 / 91 | 253 |
| primary, ≥ 2,500 bp | E032 234 (72), SemiBin2 184 (107), pre-reclustering 101 (79) | 278: 162 / 116 | 278 |
| secondary, ≥ 2,500 bp | E040 239 (77), SemiBin2 184 (107), pre-reclustering 101 (79) | 280: 162 / 118 | 280 |

The ceiling equals the union, so disjoint whole bins can recover every union
genome. The pre-reclustering bins matter: the ceiling uses 46 of them.

**Decision rule.** Applied to each selector on the primary pool under the card
protocol. The better single output is E032, with 221 NC; the union is 253; the
midpoint is 237.
- **Keep:** NC ≥ 237, with fragment-required NC ≥ 73 (SemiBin2's count) and
  single-capable NC ≥ 152 (at most 10 lost of E032's 162).
- **Drop:** NC ≤ 221.
- **Modify:** anything else.

The experiment's verdict is the better of the two selectors' outcomes, because
the question is whether *a* marker selector can do this. Two selectors are
compared, and that is said here. The secondary pool uses the same rule with
E040 (222, midpoint 237.5, so ≥ 238 for keep). The ≥ 2,500 bp universe is
reported but does not enter the rule.

**What the verdict means for milestone 2:**
- *Keep:* M2's selection stage is marker-based selection over a mixed
  candidate pool, as D021 planned.
- *Modify:* the loss diagnostic below decides what to fix: the quality
  estimate (for example CheckM2 or lineage-specific markers) or the candidate
  pool.
- *Drop:* a marker selector cannot harvest the complementarity, and M2 must
  build it into one coherent grouping instead; lesson 2 stands.

**Scored** with `binbench eval` (labels `E045-<selector>-<pool>`), under the
card protocol and with `--min-contig-bp 2500` (suffix `-ge2500`). Reported:
- NC, split by genome class;
- MQ, purity and assigned fraction.

**Diagnostics** (`diagnose.py`, truth used only after selection):
- *Discrimination:* the ROC AUC of each selector's initial marker score for
  truth-NC against other input bins of at least 200 kb.
  - Also the precision and recall of the marker NC call (estimated completeness
    > 90%, contamination < 5%).
  - Also how well the marker completeness and contamination estimates agree
    with truth.
- *Losses:* for each union genome a selection misses, the reason.
  - Its NC input bins all failed the marker score or filter (*marker
    estimate*).
  - Or an overlapping bin was taken first. That bin was NC itself (*conflict
    between NC bins*) or not (*selection error*).
  - Or DAS Tool trimmed the NC bin below NC (*trimmed*).
- *Sensitivity:* the split-gene rule off (`-nomerge`), on the primary pool,
  card protocol.

**Cost.** Local, minutes; no cloud.
