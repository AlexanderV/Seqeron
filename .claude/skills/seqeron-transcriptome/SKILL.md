---
name: seqeron-transcriptome
description: >-
  Analyze RNA-seq / transcriptome expression matrices with Seqeron (MCP tools OR
  the C# API). Use to quantify expression (TPM / FPKM from counts + gene
  lengths), normalize a multi-sample expression matrix (quantile-normalize,
  log2-transform), run two-group differential expression (log2 fold change +
  t-test + BH-adjusted p), PCA / hierarchical clustering / Pearson correlation /
  co-expression networks of samples or genes, pathway over-representation (ORA)
  and GSEA enrichment, alternative & differential splicing (PSI / deltaPSI,
  skipped-exon events), isoform switching + dominant isoforms, and RNA-seq
  library QC metrics. Triggers: "compute TPM / FPKM", "differential expression
  between conditions", "PCA of these samples", "cluster genes by expression",
  "isoform switching", "differential splicing / PSI", "co-expression network",
  "quantile normalize / log2 transform expression", "RNA-seq QC metrics", "which
  pathways are enriched in my DE genes". Server: annotation
  (TranscriptomeAnalyzer.*).
allowed-tools: Read, Bash, Grep, Glob
---

# seqeron-transcriptome — expression quantification, DE, PCA/clustering, splicing, isoforms

Routing + orchestration skill for the transcriptome / RNA-seq family on the **annotation** server
(27 tools, one backing class: `TranscriptomeAnalyzer.*`). It picks the right tool for a
quantify / normalize / differential-expression / PCA-cluster / splicing / isoform question and gives
a **dual-mode** recipe (MCP tool name **and** the equivalent `Seqeron.Genomics` C# `Method ID`).

- **Rigor is delegated.** Tool-only computation, provenance, envelope, cross-check, units, and the
  alpha / not-for-clinical caveat are owned by **[`bio-rigor`](../bio-rigor/SKILL.md)** — it applies
  by default; do not restate.
- **Don't know a tool name?** Use **[`seqeron-discovery`](../seqeron-discovery/SKILL.md)**
  (`python3 scripts/skills/find-tool.py <kw> --server annotation`) — never guess.
- **Point, don't duplicate.** Full I/O schemas live in `docs/mcp/tools/annotation/*.md`;
  algorithm invariants in `docs/algorithms/Transcriptome/*.md`.

## Scope boundary — this family vs neighbours

- **This skill OWNS** the RNA-seq *expression-matrix* workflow: TPM/FPKM quantification, cross-sample
  normalization, differential expression, PCA/clustering/correlation/co-expression, ORA/GSEA
  enrichment, differential splicing (PSI/deltaPSI + skipped-exon), isoform switching / dominance, and
  RNA-seq QC. **[`bio-annotation`](../bio-annotation/SKILL.md)** name-drops this family shallowly —
  route here.
- **Distinguishing feature: it is multi-sample / multi-gene.** Inputs are matrices
  (`{geneId, group1[], group2[]}`, `{sampleId, expression[]}`, per-gene profiles) — *not* a single
  DNA/protein string. Single-sequence annotation (ORFs, promoters, variants, motifs) stays in
  **[`bio-annotation`](../bio-annotation/SKILL.md)**.
- **Splice-*site* prediction from a genomic sequence** (donor/acceptor motifs, gene structure,
  `detect_alternative_splicing`/`SpliceSitePredictor.*`) is **bio-annotation**. This skill's splicing
  tools operate on **PSI / read-count tables**, not on sequence.
- **RNA secondary structure / MFE / stem-loops** → **[`seqeron-rna-structure`](../seqeron-rna-structure/SKILL.md)**.

## Decision guide — which tool for which question

| Question | Tool ([MCP] / `Method ID`) |
|---|---|
| Counts + gene lengths → TPM & FPKM | `calculate_tpm` / `TranscriptomeAnalyzer.CalculateTPM` |
| Make sample columns comparable (rank-based) | `quantile_normalize` / `TranscriptomeAnalyzer.QuantileNormalize` |
| Normalisation factors from raw counts: median of ratios (sparse data: `method="poscounts"`) · TMM | `calculate_size_factors` · `calculate_tmm_factors` / `…CalculateSizeFactors` · `…CalculateTmmFactors` |
| Variance-stabilize expression values | `log2_transform` / `TranscriptomeAnalyzer.Log2Transform` |
| Two-group differential expression (log2FC + Welch t / moderated t (± trend) / count model + BH FDR) | `differential_expression` / `TranscriptomeAnalyzer.AnalyzeDifferentialExpression` |
| Counts with batches, covariates or > 2 groups: one contrast | `count_model_wald_test` / `…FitCountModel` → `CountModel.WaldTest` |
| Counts: any difference between groups or over time | `count_model_likelihood_ratio_test` / `CountModel.LikelihoodRatioTest` |
| Genes that change by **more than** a threshold (not only "changed, and estimate above it") | `alternative="greaterAbs"` in `count_model_wald_test` or `differential_expression` (`negative-binomial`, `moderated-t*`) / `FoldChangeAlternative`, `testAgainstThreshold` |
| Count model with zero-inflated or sparse data, known size factors, or factors per gene | `weights`, `normalizationFactors` of the genes; `sizeFactorMethod`, `sizeFactors` in the `count_model_*` tools / `observationWeights`, `CountNormalization` in `FitCountModel` |
| Shrunken fold changes for ranking and plots (one coefficient or any contrast) | `count_model_shrink_fold_changes` / `CountModel.ShrinkFoldChanges` |
| PCA of samples (PC1/PC2 + variance explained) | `perform_pca` / `TranscriptomeAnalyzer.PerformPCA` |
| Average-linkage clustering of gene profiles | `cluster_genes_by_expression` / `TranscriptomeAnalyzer.ClusterGenesByExpression` |
| Pearson r between two expression vectors | `pearson_correlation` / `TranscriptomeAnalyzer.CalculatePearsonCorrelation` |
| Correlation-edge gene network | `build_coexpression_network` / `TranscriptomeAnalyzer.BuildCoExpressionNetwork` |
| Pathway over-representation among DE genes (hypergeometric) | `over_representation_analysis` / `TranscriptomeAnalyzer.PerformOverRepresentationAnalysis` |
| GSEA enrichment score (+ NES, p) | `enrichment_score` / `TranscriptomeAnalyzer.CalculateEnrichmentScore` |
| GSEA of many gene sets (NES, p, FDR, leading edge) | `gene_set_enrichment_analysis` / `…PerformGeneSetEnrichmentAnalysis` |
| Differential splicing (deltaPSI between two conditions) | `detect_differential_splicing` / `TranscriptomeAnalyzer.DetectDifferentialSplicing` |
| Splicing events of annotated isoforms · their PSI per sample | `find_alternative_splicing_events` · `calculate_event_psi` / `…FindAlternativeSplicingEvents` · `…CalculateEventPSI` |
| Differential splicing **with p-values** (replicates): PSI empirical · PSI rank test · read counts | `test_differential_splicing` · `test_differential_splicing_by_rank` · `test_differential_splicing_by_likelihood_ratio` |
| Skipped-exon PSI from inclusion/skipping reads | `find_skipped_exon_events` / `TranscriptomeAnalyzer.FindSkippedExonEvents` |
| Isoform switching between two conditions (usage change) | `detect_isoform_switching` / `TranscriptomeAnalyzer.DetectIsoformSwitching` |
| Isoform switching with replicates and p-values | `test_isoform_switching` / `…TestIsoformSwitching` |
| Per-gene dominant isoform + dominance ratio | `find_dominant_isoforms` / `TranscriptomeAnalyzer.FindDominantIsoforms` |
| RNA-seq library QC (mapping/exonic/rRNA rates, detected genes) | `rnaseq_quality_metrics` / `TranscriptomeAnalyzer.CalculateQualityMetrics` |

## Canonical dual-mode pipelines

> Units: TPM sums to 1e6 across the gene set; FPKM = count·1e9/(length·N). Expression matrices are
> caller-supplied numeric vectors (no coordinates). PCA centres the values but does
> not scale them: pass log2 values. Verify exact I/O in each tool doc.

### (a) Quantify → normalize → differential expression (the main matrix workflow)
1. **[MCP]** `calculate_tpm`(geneCounts=[{geneId,rawCount,length}]) → per-gene `{tpm,fpkm}`.
2. **[MCP]** `quantile_normalize`(samples=number[][]) → matched sample distributions; then
   `log2_transform`(values, pseudocount?=1) → log2 values for PCA, clustering and `moderated-t`.
3. **[MCP]** `differential_expression`(expressionData=[{geneId,group1[],group2[]}], foldChangeThreshold?=1.0, pValueThreshold?=0.05, method?="welch-t") → per-gene `{log2FoldChange, pValue, adjustedPValue, isSignificant, regulation}`. `method`: `welch-t` = the quantile-normalized linear values, not log2 (it forms the log ratio itself); `moderated-t` = log2 values (few replicates), `moderated-t-trend` = the same for log2 counts per million, whose variance falls with the mean (limma-trend); `negative-binomial` = raw counts (DESeq2 model).
- **[C# API]** `TranscriptomeAnalyzer.CalculateTPM` → `.QuantileNormalize` → `.AnalyzeDifferentialExpression` (linear values), or `.Log2Transform` → `.FindDifferentiallyExpressedModerated`; raw counts → `.FindDifferentiallyExpressedFromCounts`.
```
Provenance
1) calculate_tpm(geneCounts) → tpm,fpkm (TPM sums to 1e6)
2) quantile_normalize(samples); log2_transform(values,pseudocount=1)
3) differential_expression(expressionData,foldChangeThreshold=1.0,pValueThreshold=0.05) → log2FC,pValue,adjustedPValue(BH),isSignificant,regulation
Cross-check: pearson_correlation of replicates within a group should be high (see (c)).
Caveat: alpha — validate before use.
```

### (b) DE genes → pathway enrichment (ORA + GSEA)
1. **[MCP]** take significant genes from pipeline (a).
2. **[MCP]** `over_representation_analysis`(differentiallyExpressedGenes, pathways=[{pathwayId,pathwayName,genes[]}], backgroundGeneCount) → per-pathway `{overlappingGenes, enrichmentScore, pValue, adjustedPValue}` (exact hypergeometric, BH).
   Without a cut-off on the genes: `gene_set_enrichment_analysis`(genes=[{geneId,metric}], geneSets) with log2FC as `metric`.
3. **[MCP]** cross-check the trend with `enrichment_score`(rankedGenes, geneSet, rankingMetric?, permutations?=0) → GSEA score; pass log2FC from (a) as `rankingMetric` for the weighted score and `permutations`=1000 for NES + p.
- **[C# API]** `TranscriptomeAnalyzer.PerformOverRepresentationAnalysis` · `.CalculateEnrichmentScore`.
```
Provenance
1) over_representation_analysis(deGenes,pathways,backgroundGeneCount) → enrichmentScore,pValue,adjustedPValue per pathway (hypergeometric)
2) enrichment_score(rankedGenes,geneSet) → running-sum score (independent, rank-based)
Cross-check: pathways ORA-enriched should trend positive under enrichment_score.
Caveat: alpha.
```

### (c) Sample structure: PCA + clustering + correlation
1. **[MCP]** `perform_pca`(samples=[{sampleId,expression[]}], topGenes?=500) → per-sample `{pc1,pc2}` + `explainedVarianceRatio`.
2. **[MCP]** `cluster_genes_by_expression`(geneProfiles=[{geneId,expression[]}], numClusters?=5, correlationThreshold?) → clusters `{genes[], meanCorrelation, representativeGene}`.
3. **[MCP]** corroborate independently: `pearson_correlation`(expression1, expression2) between samples/genes; `build_coexpression_network`(geneProfiles, correlationThreshold?=0.7) → edges `{gene1,gene2,correlation}`.
- **[C# API]** `TranscriptomeAnalyzer.PerformPCA` · `.ClusterGenesByExpression` · `.CalculatePearsonCorrelation` · `.BuildCoExpressionNetwork`.
```
Provenance
1) perform_pca(samples,topGenes=500) → pc1,pc2,explainedVarianceRatio
2) cluster_genes_by_expression(geneProfiles,numClusters=5) → clusters + meanCorrelation
3) pearson_correlation / build_coexpression_network(correlationThreshold=0.7) → independent correlation check
Cross-check: same-condition samples co-cluster and correlate highly.
Caveat: alpha; the sign of a principal component is arbitrary.
```

### (d) Differential splicing (PSI / deltaPSI)
1. **[MCP]** `find_skipped_exon_events`(exonData=[{geneId,exonStart,exonEnd,inclusionReads,skippingReads}]) → per-exon `{inclusionLevel(PSI), deltaPsi=0}` (single-sample PSI).
2. **[MCP]** `detect_differential_splicing`(splicingData=[{geneId,start,end,psiCondition1,psiCondition2}], deltaPsiThreshold?=0.1) → events `{eventType(IncreasedInclusion/IncreasedSkipping), inclusionLevel, deltaPsi}`.
3. **[MCP]** From annotated isoforms, with replicates: `find_alternative_splicing_events`(isoforms) → `calculate_event_psi`(events, samples) → `test_differential_splicing`(events=[{eventId,psi1[],expression1[],psi2[],expression2[]}]) → p-values. From junction reads: `test_differential_splicing_by_likelihood_ratio`.
- **[C# API]** `TranscriptomeAnalyzer.FindSkippedExonEvents` · `.DetectDifferentialSplicing` (effect-size filter, no p-value) ·
  `.FindAlternativeSplicingEvents` (events + PSI from annotated isoforms, SUPPA definitions) · `.TestDifferentialSplicing` (replicates, SUPPA2).
- Note: these operate on **PSI / read-count tables**. Splice-*site* motif prediction from sequence → `bio-annotation` (`detect_alternative_splicing`/`SpliceSitePredictor.*`).
```
Provenance
1) find_skipped_exon_events(exonData) → PSI = inclusion/(inclusion+skipping)
2) detect_differential_splicing(splicingData,deltaPsiThreshold=0.1) → deltaPSI = psi2 − psi1, eventType
Caveat: alpha.
```

### (e) Isoform switching + dominant isoforms
1. **[MCP]** `find_dominant_isoforms`(isoforms) → per-gene `{dominantIsoform, dominanceRatio}` (dominant expr / total gene expr).
2. **[MCP]** `detect_isoform_switching`(isoformData=[{isoform,expression1,expression2}], switchThreshold?=0.3) → switches `{transcriptId1(down),transcriptId2(up),switchScore=|deltaUp|+|deltaDown|}`.
- **[C# API]** `TranscriptomeAnalyzer.FindDominantIsoforms` · `.DetectIsoformSwitching`.
```
Provenance
1) find_dominant_isoforms(isoforms) → dominantIsoform,dominanceRatio
2) detect_isoform_switching(isoformData,switchThreshold=0.3) → switchScore = |deltaUp|+|deltaDown|
Cross-check: dominance per condition with find_dominant_isoforms; a switch does not imply that the dominant isoform differs.
Caveat: alpha.
```

## End-to-end grounded example — "compare two conditions from raw counts"

**Task.** Given per-gene raw counts + lengths for replicate samples in two conditions,
(1) quantify TPM, (2) QC the libraries, (3) normalize + log2, (4) run differential expression,
(5) confirm sample structure (PCA/correlation), (6) find enriched pathways in the DE genes.

Tool / `Method ID` chain (MCP names; C# path in parentheses):
1. `calculate_tpm`(geneCounts) → per-gene TPM/FPKM. (`TranscriptomeAnalyzer.CalculateTPM`)
2. `rnaseq_quality_metrics`(totalReads, mappedReads, exonicReads, rRnaReads, geneCounts) → mapping/exonic/rRNA rates + detectedGenes. (`.CalculateQualityMetrics`)
3. `quantile_normalize`(samples) → `log2_transform`(values) → comparable matrix; linear values for step 4, log2 values for step 5. (`.QuantileNormalize` → `.Log2Transform`)
4. `differential_expression`(expressionData = quantile-normalized linear values, foldChangeThreshold=1.0, pValueThreshold=0.05) → significant up/down genes. (`.AnalyzeDifferentialExpression`)
5. `perform_pca`(samples) + `pearson_correlation`(rep vs rep) → conditions separate; replicates correlate. (`.PerformPCA` / `.CalculatePearsonCorrelation`)
6. `over_representation_analysis`(deGenes, pathways, backgroundGeneCount) → enriched pathways. (`.PerformOverRepresentationAnalysis`)
```
Provenance
1) calculate_tpm(geneCounts) → tpm,fpkm (TPM sums to 1e6 per sample)
2) rnaseq_quality_metrics(totalReads,mappedReads,exonicReads,rRnaReads,geneCounts) → mappingRate,exonicRate,rRnaRate,detectedGenes
3) quantile_normalize(samples); log2_transform(values,pseudocount=1)
4) differential_expression(expressionData,foldChangeThreshold=1.0,pValueThreshold=0.05) → log2FC,adjustedPValue(BH),regulation
5) perform_pca(samples,topGenes=500); pearson_correlation(repA,repB) → replicate concordance
6) over_representation_analysis(deGenes,pathways,backgroundGeneCount) → enrichmentScore,pValue (hypergeometric)
Units: TPM/FPKM (depth+length normalized); log2FC; BH-adjusted p; PSI∈[0,1]; Pearson r∈[-1,1].
Cross-check: DE direction (regulation) consistent with raw TPM means; ORA pathways trend under enrichment_score.
Envelope: no guarded TranscriptomeAnalyzer unit (LIMITATIONS.md has no transcriptome entry).
Caveat: alpha software; not for clinical use.
```

## Reference

- **This family's tool map (all 27 — curated index; NOT in domain-map.json, so there is NO
  generated slice):** [`reference/tool-map.md`](reference/tool-map.md)
- **Fuller recipes + parameter guidance:** [`reference/pipelines.md`](reference/pipelines.md)
- **Algorithm background (invariants/formulas — link, don't copy):**
  [`Expression_Quantification.md`](../../../docs/algorithms/Transcriptome/Expression_Quantification.md) ·
  [`Differential_Expression.md`](../../../docs/algorithms/Transcriptome/Differential_Expression.md) ·
  [`Alternative_Splicing.md`](../../../docs/algorithms/Transcriptome/Alternative_Splicing.md)
- **Operating envelope:** [`LIMITATIONS.md`](../../../docs/Validation/LIMITATIONS.md) — **no
  transcriptome/`TranscriptomeAnalyzer` guarded unit;** nothing here throws `SeqeronLimitationException`.
- **Cross-cutting:** [`bio-rigor`](../bio-rigor/SKILL.md) (rigor guardrail) ·
  [`seqeron-discovery`](../seqeron-discovery/SKILL.md) (tool lookup) ·
  [`bio-annotation`](../bio-annotation/SKILL.md) (overlap: it name-drops transcriptome/RNA-seq and owns splice-*site* prediction from sequence).
