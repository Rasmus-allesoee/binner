# E073 — A stronger, faster encoder

Status: open (2026-12-22), audit recorded, design not chosen; no run started · Branch:
`exp/E073-stronger-encoder`
Datasets: `prjna820119-megahit-s3` (probe), `prjna820119-megahit` (decides NC),
`cami2-oral-megahit` (purity guard, D051)

## Question

The default's encoder (E071's recipe, D054) gives the real cohort 309 NC but trains for about
100 minutes, and every cheaper recipe lost NC (E072). Can a training that sees more pairs per
unit of compute, or better pairs, recover more genomes, or as many in a fraction of the time?

## Research audit (2026-12-22, before choosing the design)

Published numbers are the authors' own unless stated; none is comparable with our run ids.

- **SCGBinner** (bioRxiv 10.64898/2026.09.07.749871, preprint; MIT, github.com/htaohan/SCGBinner,
  source read). COMEBin's training plus *marker-guided hard negatives*: contigs of one sample that
  carry the same single-copy family should lie in different genomes. Each epoch runs the usual
  in-batch steps (1,024 contigs x 6 views) and then one step per marker family, whose batch is the
  contigs carrying it (`simclr.py`; only families on at least 128 contigs,
  `--remove_single_copy`). The positive of a view is the mean embedding of the contig's other
  views (one logit per view, not five as in COMEBin). Views: the contig, its three thirds and its
  two halves, each with its own depth. On MEGAHIT short reads, multi-sample, it reports 25%
  (marine) and 15% (activated sludge) more near-complete MAGs than COMEBin, the second best. The
  main text gives no ablation, so the share due to marker negatives is unknown (its Supplementary
  Note 1 was not read).
- **COMEBin** (Nat Commun 2024, 15:585; source read). In-batch NT-Xent on cosine similarity,
  temperature 0.07 when the assembly's N50 exceeds 10 kb and 0.15 otherwise, 6 views, 1,024
  contigs per batch, 200 epochs, AdamW (1e-3, weight decay 1e-4), cosine decay after epoch 10. A
  coverage network (3 layers, 2,048 wide, 128 out, L2-normalized) feeds a combining network with
  the 4-mers. More views help from 2 to 4 to 6 on simulated data; on real data 4, 6 and 8 are alike.
- **MAG-E** (bioRxiv 10.64898/2026.04.06.712906, preprint; independent of the binners): on simulated
  gut short reads COMEBin has the best F-score and SemiBin2 the best precision; DAS Tool lowered
  performance below its input binners; prophages and contigs shared between genomes are lost.
- **QuickBin** (bioRxiv 10.64898/2026.01.08.698506, preprint): claims the most MAGs over 297
  metagenomes without markers or a GPU; COMEBin failed on 129 of the 297 samples.
- **DeepMM** (bioRxiv 10.64898/2026.10.15.759294, abstract only; the full text timed out): splits
  misassembled contigs before binning and reports more CheckM2 near-complete MAGs in four real
  cohorts, without numbers in the abstract. E067 found chimera splitting worth at most 2 real
  genomes on Oral's real assembly.
- **Pretrained sequence models** (search results only, papers not read in full): CompleteBin
  (bioRxiv 10.1101/2025.04.20.649691) and LLMBin (github.com/JiaLonghao1997/LLMBin; it claims 10%
  more near-complete genomes). Both need outside weights, so the owner's OK. No short-read
  ablation against 4-mers was found.
- **TaxVAMB** (bioRxiv 10.1101/2024.10.25.620172): no 2026 release or new gut result was found. It
  needs taxonomic labels, so it belongs to the taxonomy mode.

**Limits of the audit.** SCGBinner's Supplementary Note 1 (its likely ablation), DeepMM's full text
and COMEBin's supplementary tables were not read. Parts of the COMEBin, SCGBinner and MAG-E pages
came through an extracted summary; the training details of SCGBinner and COMEBin above were
checked against their source code.

## Measured so far (Mac, 4 threads, synthetic inputs; a rough timing, not a result)

| Training step | Contig encodings | ms per step |
| --- | ---: | ---: |
| Today's: 2,048 random pairs | 4,096 | 162 |
| In-batch: 1,024 contigs x 2 views | 2,048 | 133 |
| In-batch: 1,024 contigs x 3 views | 3,072 | 245 |

An in-batch step costs about as much as today's, but compares every contig in the batch with every
other one. The Mac was under other load, so time it again on the VM.

## Still to do

The design, the keep/change/drop rule (before any run), the code and all runs.
