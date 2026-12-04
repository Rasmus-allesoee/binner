# Experiment index

Newest last. E001–E043 are in dl_binner (`../dl_binner/experiments/`); their lessons are in [docs/lessons.md](../docs/lessons.md).

| E | Title | Status | Verdict | Note |
| --- | --- | --- | --- | --- |
| E044 | Our old best versus SemiBin2 on the standard metric | done | modify: rebuild selectively; grouping is the weak part | [note](E044-oral-standard-metric/README.md) |
| E045 | Truth-free marker selection over complementary candidates | done | keep: DAS Tool-style selection reaches 252 of the 253-genome union | [note](E045-marker-selection/README.md) |
| E046 | Harness validation on multi-split Oral: SemiBin2, VAMB, MetaBAT2, COMEBin against TaxVAMB 2026 | done (COMEBin to run) | keep: SemiBin2 172 vs 178, VAMB 181 vs 198 at ≥ 2 kb; MetaBAT2 lowest | [note](E046-oral-harness-validation/README.md) |
| E047 | Tier 1 baselines on the dev suite: SemiBin2 (split-contig depth), VAMB, MetaBAT2, floor | done | keep: split-depth route passes (Oral 167 vs 172 at ≥ 2 kb); SemiBin2 leads GI 153 and Skin 142 NC; MAM targets 52, 21, 14 | [note](E047-tier1-dev-suite/README.md) |
| E048 | Close milestone 1: COMEBin on multi-split Oral at ≥ 2 kb; lean credit plan (D026) | done | defer COMEBin: GPU set-up works, but the Spot T4 was preempted and no on-demand T4 was free for 3 hours; published 206 stands (D027) | [note](E048-close-m1-comebin/README.md) |
| E049 | M2 v0 binner: marker genes, candidate pool of long contigs and Leiden clusterings, DAS Tool selection (MAM targets) | done | keep: 97 NC on all contigs (55, 21, 21) vs SemiBin2 87; selection takes 97 of the pool's 105-genome ceiling; pool misses long-contig genomes (RBER node sizes), twins and short-contig genomes | [note](E049-v0-pipeline/README.md) |
| E050 | Grow v0's candidate pool: groups of long contigs, node-size grids, marker-guided splitting, size tie-break (MAM targets) | done | keep: 113 NC on all contigs (57, 28, 28) vs E049 97 and SemiBin2 87; kNN groups of long contigs recover 10 of 16 long-contig genomes, the size tie-break 5 of 6; fragment-required 65 vs SemiBin2 53; node-size grids and splitting dropped | [note](E050-pool-growth/README.md) |
| E051 | v0's multi-split mode (split-and-cluster, cluster-and-split) and its check on the multi-split dev sites (Spot VM) | done | keep: split-and-cluster is the default; 543 NC on all contigs (196, 161, 186) vs SemiBin2 451, 611 vs 491 at ≥ 2 kb, fragment-required 367 vs 323; CS 539, seeds change ≤ 2; ready for M2's milestone run | [note](E051-multisplit/README.md) |
| E052 | M2's first milestone run: v0 (D030) and tier 1 (SemiBin2 split depth, VAMB, MetaBAT2) on the sealed test sites Airways and Urogenital (Spot VM) | done | the lead holds: 250 NC on all contigs (125, 125) vs SemiBin2 216 (116%; dev 120%), 299 vs 228 at ≥ 2 kb, fragment-required 147 vs 136; grouping level (multi-contig 156 vs 154); behind TaxVAMB's published 238 on Airways; M2 closed (D031) | [note](E052-m2-milestone/README.md) |
