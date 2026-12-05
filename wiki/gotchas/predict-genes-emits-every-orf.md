---
type: gotcha
title: "PredictGenes emits every ORF as a CDS — no overlap resolution, no gene ranking"
tags: [annotation, gotcha]
mcp_tools:
  - predict_genes
sources:
  - docs/algorithms/Annotation/Gene_Prediction.md
  - docs/Validation/review-2026-09/B11.md
source_commit: e8162ab6348ebc4582007a14602ec9a0a66a75f2
created: 2026-07-11
updated: 2026-12-03
---

# PredictGenes emits every ORF as a CDS — no overlap resolution, no gene ranking

> **Updated 2026-11-25 (B11 F6, F44).** `PredictGenes` now emits **one gene per stop codon** (longest ORF = most upstream ATG/GTG/TTG; getorf-confirmed), not every nested start. Opt-in `startSelection` ProdigalScore / ProdigalDynamicProgramming (Prodigal V2.6.3 model trained on the input genome) resolves start choice and overlaps; overlap resolution/ranking in the default mode is still absent.


**The trap.** `GenomeAnnotator.PredictGenes(...)` looks like a full gene finder, but in its default
`startSelection = LongestOrf` it is ORF-first *annotation scaffolding*: it emits **one CDS per
(strand, stop codon)** — the longest ORF, i.e. the most upstream in-frame start (getorf `-find 1`) —
for every ORF of at least `minOrfLength` amino acids on both strands. ORFs with **different stops
that overlap** (other frames, opposite strand) are all kept: there is no overlap suppression, no
ranking and no filtering by promoter / RBS / coding-potential evidence in this default mode (the
default never calls the RBS helper). Every record is labelled `Type = "CDS"` and
`Product = "hypothetical protein"`. The opt-in Prodigal modes (`ProdigalScore`,
`ProdigalDynamicProgramming`) train a genome-specific coding/RBS/start model and reconcile starts
and overlaps.

**Why it bites.** A caller expecting one gene per locus (GLIMMER / GeneMark-style output) will
instead get overlapping calls from other frames / the opposite strand, and start sites that are
not refined by RBS evidence (the longest ORF start differs from Prodigal's choice for most genes).
Overlap resolution and any strength ranking are the **caller's** job in the default mode. Two further sharp edges compound it:

- **`minOrfLength` is in amino acids** (default 100), unlike the Analysis-layer
  `GenomicAnalyzer.FindOpenReadingFrames` whose `minLength` is in **nucleotides** — a unit trap
  when porting a threshold between the two ORF entry points.
- **`FindRibosomeBindingSites` is forward-strand only** (and separate from `PredictGenes`), so a
  predicted reverse-strand gene gets no hit from it; use `FindRibosomeBindingSitesBothStrands`
  (MCP `find_ribosome_binding_sites` `strand=both`, F50).

**What to rely on instead.** For promoter evidence use the separate [[promoter-detection]]
helper; for coding-potential scoring use [[coding-potential-hexamer-score]]. For an organism-trained model
use the Prodigal start modes (genome >= 20000 nt, tables 1-25 except 7/8/17-20, multi-record input);
there is no intron-aware eukaryotic gene finder here (see [[gene-structure-prediction-intron-exon]]). Full model: [[prokaryotic-gene-prediction-rbs]] (test unit ANNOT-GENE-001,
primary spec `docs/algorithms/Annotation/Gene_Prediction.md`).
