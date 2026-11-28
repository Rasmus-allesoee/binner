# E045 — Truth-free marker selection over complementary candidates

Status: done (2026-11-28) · Verdict: keep (marker selection harvests the union)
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
`agent_context/tools_repo/` (`marker_select.py`) and run with their defaults.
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

## Results

The selections ran in 1 s (DAS Tool) and 9–13 s (Binette), plus about 10 s to
load the inputs. 3,929 of the 4,273 primary input bins carry markers.
- *DAS Tool* emitted 326 bins: 204 from E032, 101 from SemiBin2 and 21 from
  pre-reclustering.
- *Binette* built 13,282 intermediate bins: 10,923 differences, 2,282 unions
  and 77 intersections. It took 344 bins: 226 from E032, 28 from SemiBin2, and
  51 differences and 39 unions.

Run ids are in `results/runs.jsonl` at clean commit `4dcb0d3`. All scores use
the card protocol unless a column says otherwise.

| Selection | NC | NC, single-capable (of 162) | NC, fragment-required (of 635) | MQ | Purity | Assigned | Run |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| *Better single input: E032 post (E044)* | *221* | *162* | *59* | *299* | *93.3%* | *53.8%* | `…215833Z-e3dcbb` |
| *Union of inputs (target)* | *253* | *162* | *91* | | | | `ceiling.json` |
| DAS Tool, primary pool | **252** | 160 | **92** | 303 | 97.3% | 47.7% | `20261128T003628Z-dad118` |
| Binette, primary pool | 251 | **162** | 89 | **309** | 97.3% | 48.2% | `20261128T003638Z-a9fd4a` |
| DAS Tool, secondary pool (E040) | 252 | 160 | 92 | 305 | 97.3% | 48.3% | `20261128T003648Z-130ce9` |
| Binette, secondary pool (E040) | 253 | 161 | 92 | 310 | 97.5% | 48.5% | `20261128T003658Z-6ab383` |

**Only contigs ≥ 2,500 bp scored.** The union is 278 (primary pool) or 280
(secondary).

| Selection | NC | Fragment-required (of 455) | Run |
| --- | ---: | ---: | --- |
| DAS Tool, primary | 269 | 109 | `…003632Z-58e460` |
| Binette, primary | 272 | 110 | `…003642Z-8ef6e4` |
| DAS Tool, secondary | 270 | 110 | `…003652Z-240cbc` |
| Binette, secondary | 275 | 114 | `…003702Z-70ffe8` |

**Split-gene sensitivity.** The rule never fires in a selected bin, and only 2
input bins have a merge at all. The outputs without it are byte-identical
(sha256 `2f53c464…` for DAS Tool, `0538d064…` for Binette), so they were not
scored separately. The 50% HMM coverage filter already does this job.

**Where the NC bins come from** (`diagnose.py`, `diagnostics.json`; primary
pool):
- *DAS Tool:* 177 from E032 (2 trimmed), 69 from SemiBin2 (1 trimmed) and 6
  trimmed pre-reclustering bins.
- *Binette:* 197 from E032, 25 from SemiBin2, 18 differences and 11 unions.
- Both selections recover 247–248 of the 253 union genomes, plus 4 fragmented
  genomes that no input recovers. Those 4 come from trimmed or intermediate
  bins, which is how DAS Tool passes the whole-bin ceiling on fragmented
  genomes (92 against 91).

**Why the few union genomes are missed.** DAS Tool misses 5 and Binette 6.
Every miss but one is a *worse bin of the same genome*.
- *How it happens:* the selector took a bin of the same genome that is not NC,
  and that bin overlaps the NC one.
- *Why the markers cannot tell* (`missed_detail` in `diagnostics.json`):
  - In 4 of the 10 primary-pool misses the two bins have the same marker
    score, and the N50 tie-break picks the wrong one (DAS Tool 1, Binette 3).
  - In the others the difference lies in DNA without markers:
    - short marker-free contigs missing, as in a Binette difference bin that
      dropped 14% of a genome's bp;
    - a whole genome's markers on a bin holding only 49% of its bp;
    - 5–12% marker-free contamination.
  - Or the marker estimate of the NC bin is off by 10–20 points: 72%
    completeness for a bin that is 93% complete, or 12% contamination for one
    that is 98.7% pure.
- *The exception:* one Binette miss was rejected because its marker
  contamination was too high (*marker estimate*).
- No miss is a conflict between two NC bins, and none is a merged bin of
  another genome.

**Discrimination.** Over the 1,436 primary input bins of at least 200 kb, 439
are truth-NC.
- *ROC AUC* of the initial score:
  - DAS Tool 0.985;
  - Binette 0.987;
  - per source: E032 0.991, SemiBin2 0.97–0.98, pre-reclustering 0.991.
- *Marker NC call* (marker completeness > 90%, contamination < 5%): precision
  0.94, recall 0.87.
- *Agreement with truth:*
  - completeness: Spearman 0.91, median absolute error 2.8 percentage points;
  - contamination: Spearman 0.58, median absolute error 1.2 points.
- For truth-NC bins, the median marker completeness is 98.1% and the median
  marker contamination 0%.

A first run of `diagnose.py` gave Binette an AUC of 0.78 (0.29 on
pre-reclustering bins). That was a bug in the diagnostic, not in the selector.
Binette's table merges identical bins, and many pre-reclustering bins equal
final SemiBin2 bins, so their scores were missing. Every input bin is now
scored from one marker table.

**What selection costs.**
- Bins scoring below the thresholds are dropped, so assigned DNA falls from
  53.8% (E032) to 47.7–48.5%. About 290 Mb of the pooled inputs' 1.09 Gb ends
  unbinned.
- In return purity rises to 97.3–97.6%. Only 7–8% of selected bp sits in bins
  under 90% purity, against 12% for E032 and 45% for SemiBin2.

## Verdict and next

**Keep.** Both selectors pass the pre-stated rule on both pools.
- *Primary pool:* DAS Tool reaches 252 NC (160 single-capable, 92 fragmented)
  and Binette 251 (162, 89). The bar was ≥ 237 NC, ≥ 152 single-capable and
  ≥ 73 fragmented.
- *Secondary pool (E040):* 252 and 253 NC, against a bar of ≥ 238.

**Plain marker selection harvests essentially the whole complementarity.**
- It reaches 252 of the 253 union genomes, with SemiBin2's own 107 markers,
  default DAS Tool or Binette settings, and no learning.
- The marker score separates NC bins from the rest with AUC 0.985.

**Lesson 2 needs rewording.**
- In E043, the failure was its learned purity scorer and competitive
  assignment, not marker-based selection.
- With a complementary candidate pool, a standard marker selector picks a near-
  optimal set.
- Selection is not milestone 2's bottleneck. What limits the result is what the
  candidate pool contains: 91 of 635 fragmented genomes (116 of 455 at
  ≥ 2.5 kb).

**For milestone 2** (D022):
1. **Selection.** Use DAS Tool's trim-and-rescore selection with the 107-family
   panel. It is simple, takes about 1 s, and was best on fragmented genomes
   here. Binette, with its intermediate bins, does no better: two more
   single-capable genomes and three fewer fragmented ones.
2. **Where the effort goes: candidate generation.**
   - Intact long contigs.
   - Several grouping resolutions that join a genome's fragments.
   - Marker-guided splits.

   Every extra NC bin in the pool is now likely to be selected.
3. **Two small refinements to test later.**
   - The remaining misses come from DNA the markers do not see, and from
     ties. A tie-break by bp, or a composition or depth consistency check for
     marker-free contamination, could recover a few.
   - A final pass could return dropped DNA as low-quality bins, if assigned
     fraction matters.

**Limits.**
- One pooled, heavily inspected dataset. E032 itself was developed on it.
- A gold-standard assembly has no misassemblies. Marker estimates may be
  noisier on real assemblies.
- The pool here comes from two strong, different tools. A pool from our own
  generator may be less complementary.
- The marker panel is a declared reference database (generic HMM profiles).
  It is the one SemiBin2 uses.
- The score was evaluated on bins of at least 200 kb only.
- The note's mechanism split for "selection error" (same genome or another
  genome) was added after the results. The pre-stated classes are unchanged.
