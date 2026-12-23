# E074 — Gene-content quality in the loop: see and remove the contamination our markers miss

Status: planned (2026-12-23) · Verdict: — · Branch: exp/E074-gene-content-quality (when it
touches `src/`) · Datasets: prjna820119-megahit (decides), prjna820119-megahit-s3 (probe),
cami2-oral-megahit (truth guard), cami2-marine-megahit (holdout, once)

## Why this experiment (D056)

The owner chose recovery upgrades before the M3 milestone (D056). This note's first section is
the diagnosis that chose the target; the question, the rule and the design are written by the
session that runs it, before any run.

## Diagnosis (Mac, free; `near74.py` on the default's cohort run `20261222T225534Z-be5ab7`)

The default's 755 cohort bins by CheckM2 cell, with the selection's own marker estimate
(SemiBin2's 107 families, DAS Tool's quality) for the bins it picked, and the share of each
bin's bp that recruitment added after selection (`near74-prjna820119-megahit.json`):

| CheckM2 cell | Bins | Picked by selection | Our markers: completeness, contamination (medians) | Our markers see < 5% | CheckM2 contamination (median) | Recruited bp (median) |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| > 90 / < 5 (NC) | 325 | 313 | 95.3, 1.9 | 295 | 1.3 | 0.1% |
| > 90 / 5–10 | 40 | 39 | 91.6, 3.7 | 31 | 6.8 | 0.6% |
| > 90 / ≥ 10 | 20 | 20 | 86.0, 7.0 | 9 | 16.6 | 0.9% |
| 70–90 / < 5 | 86 | 80 | 72.0, 1.9 | 76 | 2.7 | 0.5% |
| 70–90 / 5–10 | 55 | 54 | 68.7, 2.8 | 42 | 6.7 | 0.8% |
| 70–90 / ≥ 10 | 19 | 18 | 72.0, 3.7 | 13 | 12.9 | 1.3% |

Readings:
- **Contamination is now the largest class we lose that SemiBin2 does not.** 60 bins are over
  90% complete but too contaminated for NC; SemiBin2 has 36 such bins (`20261219T050542Z-4405ef`),
  the old taxonomy mode 17 (`20261219T063128Z-2b9be7`). The encoder fixed most of the
  incompleteness: 86 bins at 70–90% and < 5% against 164 for v0 (E070) and 140 for SemiBin2.
- **The selection cannot see it.** For 31 of the 39 bins at > 90% / 5–10% that it picked, our
  marker estimate says under 5% (median 3.7% against CheckM2's 6.8%). It sees about half of
  CheckM2's contamination in every cell. E067 and E070 found the cause on real assemblies: a
  genome's own marker set is only partly assembled, so a second genome adds markers without
  duplicating them.
- **It is not recruitment.** Recruitment adds about 1% of these bins' bp. The contamination
  is in the candidates the selection picked.
- **Upper bound:** cleaning the 40 bins at > 90% / 5–10% to under 5% without losing 90%
  completeness would give +40 NC (325 → 365). E070 found a clean NC candidate already in the
  pool for 12 of 29 contaminated misses (v0's pool, CheckM2-scored); the rest needed contigs
  removed. Binette, which selects and recombines bins by CheckM2's models, reports 367 NC
  against DAS Tool's 334 on CAMI II mouse gut (published, AMBER).

## Evidence carried in

- E070 `ops70.py` (Oral real, truth): recombining whole candidates reaches at most +6 NC, so a
  better estimator that only re-selects may be small on CAMI's 3.2%-error assembly; contig-level
  eviction is where the room was (perfect cleaning +31 NC, +14 real).
- E070 `ko70.py`: duplicated single-copy KOs touched only 15% of mixed bins' foreign bp on
  Oral real, likely inflated by assembly bubbles from CAMI II's noisy reads. The cohort's
  modern reads carry about five times less noise, so the signal may be stronger there.
- E067: with labels, an in-bin classifier separates foreign contigs at AUC 0.976; the
  information is present, the labels are the problem.
- Circularity: a binner that selects by CheckM2 looks better when CheckM2 scores it. Truth
  tiers (Oral real, marine real) must confirm that CheckM2-chosen bins are truly cleaner.
- Licence: CheckM2 is GPL-3.0. Importing its models into `src/binner` would bind our licence;
  running it as a separate program would not. The repository has no licence yet.
