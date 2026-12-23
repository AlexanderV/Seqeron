# seqeron-transcriptome — tool map (all 27)

Server: **annotation**. One backing class: `TranscriptomeAnalyzer.*`.
This skill is **not** in `domain-map.json`, so it has **no** generated `_generated/tools.md` —
**this curated map is the index.** Verify schemas in `docs/mcp/tools/annotation/<tool>.md`.

> Inputs are **caller-supplied numeric matrices** (counts, expression vectors, PSI tables), not
> sequences — no genomic coordinates unless a splicing tool carries exon `start`/`end`. Units: TPM
> sums to 1,000,000 across the gene set; FPKM = count·1e9/(length·N); log2FC (group2 vs group1);
> BH-adjusted p-values; PSI ∈ [0,1]; Pearson r ∈ [-1,1]. Always confirm exact I/O in the tool doc.

## Quantification & normalization

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `calculate_tpm` | `TranscriptomeAnalyzer.CalculateTPM` | Raw counts + gene lengths → per-gene TPM and FPKM. TPM sums to 1e6; all-zero counts → all 0. | `calculate_tpm.md` |
| `quantile_normalize` | `TranscriptomeAnalyzer.QuantileNormalize` | Bolstad (2003) quantile normalization: rank-mean across equal-length sample vectors. | `quantile_normalize.md` |
| `calculate_size_factors` | `TranscriptomeAnalyzer.CalculateSizeFactors` | Size factors (DESeq2) from raw counts: median of ratios, or `method="poscounts"` for sparse data. | `calculate_size_factors.md` |
| `calculate_tmm_factors` | `TranscriptomeAnalyzer.CalculateTmmFactors` | TMM factors (edgeR); effective library size = reads × factor. | `calculate_tmm_factors.md` |
| `log2_transform` | `TranscriptomeAnalyzer.Log2Transform` | `log2(value + pseudocount)` per value (pseudocount default 1) — variance stabilization. | `log2_transform.md` |

## Differential expression & enrichment

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `differential_expression` | `TranscriptomeAnalyzer.AnalyzeDifferentialExpression` | Two-group log2FC + p (`method`: `welch-t` on linear values, `moderated-t`/`moderated-t-trend` on log2 values, `negative-binomial` on raw counts) + BH-adjusted p; `isSignificant` iff \|log2FC\|≥`foldChangeThreshold`(1.0) & adjP<`pValueThreshold`(0.05); regulation Up/Down/Unchanged. | `differential_expression.md` |
| `count_model_wald_test` | `TranscriptomeAnalyzer.CountModel.WaldTest` | Negative binomial model of raw counts with any design (batches, covariates, > 2 groups, matrix); Wald test of one contrast. | `count_model_wald_test.md` |
| `count_model_likelihood_ratio_test` | `TranscriptomeAnalyzer.CountModel.LikelihoodRatioTest` | Same model against a reduced design: any difference between groups or over time. | `count_model_likelihood_ratio_test.md` |
| `count_model_shrink_fold_changes` | `TranscriptomeAnalyzer.CountModel.ShrinkFoldChanges` | Shrunken log2FC of one coefficient or contrast (`cauchy` = apeglm, `normal`), false sign rates and s-values. | `count_model_shrink_fold_changes.md` |
| `over_representation_analysis` | `TranscriptomeAnalyzer.PerformOverRepresentationAnalysis` | Exact hypergeometric pathway ORA among DE genes vs `backgroundGeneCount`; per-pathway overlap, enrichmentScore(>1=enriched), p-value, BH-adjusted p. | `over_representation_analysis.md` |
| `enrichment_score` | `TranscriptomeAnalyzer.CalculateEnrichmentScore` | GSEA running sum over a ranked gene list vs a gene set → max deviation (score); weighted with `rankingMetric`; NES, p and leading edge with `permutations`>0. | `enrichment_score.md` |
| `gene_set_enrichment_analysis` | `TranscriptomeAnalyzer.PerformGeneSetEnrichmentAnalysis` | Pre-ranked GSEA of many sets: ES, NES, p, BH, GSEA q-value, leading edge. | `gene_set_enrichment_analysis.md` |

## Sample / gene structure

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `perform_pca` | `TranscriptomeAnalyzer.PerformPCA` | PCA (centred, SVD) of the `topGenes`(500) most variable genes → PC1/PC2 and explained variance; 1 sample → origin. | `perform_pca.md` |
| `cluster_genes_by_expression` | `TranscriptomeAnalyzer.ClusterGenesByExpression` | Average-linkage clustering (1 − r) of gene expression profiles → clusters with members, meanCorrelation, representativeGene (`numClusters`=5, optional `correlationThreshold` limits joining). | `cluster_genes_by_expression.md` |
| `pearson_correlation` | `TranscriptomeAnalyzer.CalculatePearsonCorrelation` | Pearson r ∈ [-1,1] between two equal-length expression vectors. | `pearson_correlation.md` |
| `build_coexpression_network` | `TranscriptomeAnalyzer.BuildCoExpressionNetwork` | Upper-triangle pairwise Pearson over gene profiles; edge iff \|r\|≥`correlationThreshold`(0.7). | `build_coexpression_network.md` |

## Splicing (PSI / read-count tables)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_skipped_exon_events` | `TranscriptomeAnalyzer.FindSkippedExonEvents` | Per-exon PSI = inclusion/(inclusion+skipping) from read counts; single-sample (`deltaPsi`=0), eventType `SkippedExon`. | `find_skipped_exon_events.md` |
| `detect_differential_splicing` | `TranscriptomeAnalyzer.DetectDifferentialSplicing` | deltaPSI = psi2−psi1 between two conditions; event when \|deltaPSI\|≥`deltaPsiThreshold`(0.1); eventType IncreasedInclusion/IncreasedSkipping. | `detect_differential_splicing.md` |
| `find_alternative_splicing_events` | `TranscriptomeAnalyzer.FindAlternativeSplicingEvents` | Events (SE, RI, A5, A3, MX, AF, AL) of annotated isoforms by SUPPA definitions, with PSI. | `find_alternative_splicing_events.md` |
| `calculate_event_psi` | `TranscriptomeAnalyzer.CalculateEventPSI` | PSI and expression of those events in every sample. | `calculate_event_psi.md` |
| `test_differential_splicing` | `TranscriptomeAnalyzer.TestDifferentialSplicing` | Replicates: empirical test against replicate differences (SUPPA2). | `test_differential_splicing.md` |
| `test_differential_splicing_by_rank` | `TranscriptomeAnalyzer.TestDifferentialSplicingByRank` | Many replicates: Mann-Whitney U or Wilcoxon signed-rank test per event. | `test_differential_splicing_by_rank.md` |
| `test_differential_splicing_by_likelihood_ratio` | `TranscriptomeAnalyzer.TestDifferentialSplicingByLikelihoodRatio` | Junction read counts: hierarchical model of Shen et al. 2014, tests a minimum difference. | `test_differential_splicing_by_likelihood_ratio.md` |

## Isoforms

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_dominant_isoforms` | `TranscriptomeAnalyzer.FindDominantIsoforms` | Per gene, highest-expression isoform + dominanceRatio (dominant / total gene expression). | `find_dominant_isoforms.md` |
| `detect_isoform_switching` | `TranscriptomeAnalyzer.DetectIsoformSwitching` | Per-condition usage proportions per gene; switch when one isoform rises and another falls by more than `switchThreshold`(0.3); switchScore = \|deltaUp\|+\|deltaDown\|. | `detect_isoform_switching.md` |
| `test_isoform_switching` | `TranscriptomeAnalyzer.TestIsoformSwitching` | Switches between conditions with replicates, with p-values (SUPPA2 transcript usage). | `test_isoform_switching.md` |

## QC

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `rnaseq_quality_metrics` | `TranscriptomeAnalyzer.CalculateQualityMetrics` | Library QC rates: mappingRate=mapped/total, exonicRate=exonic/mapped, rRnaRate=rRNA/mapped, detectedGenes (count>0). | `rnaseq_quality_metrics.md` |

## Envelope

- **No guarded unit.** `docs/Validation/LIMITATIONS.md` has **no** transcriptome /
  `TranscriptomeAnalyzer` entry — no `SeqeronLimitationException` is thrown by these tools. See
  [`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md).

## Not a tool here (route elsewhere)

- **Splice-*site* prediction from a genomic sequence** (donor/acceptor motifs, gene structure,
  `detect_alternative_splicing` / `SpliceSitePredictor.*`) → [`bio-annotation`](../../bio-annotation/SKILL.md).
  This skill's splicing tools consume **PSI / read-count tables**, not sequence.
- **RNA secondary structure / MFE / stem-loops** → [`seqeron-rna-structure`](../../seqeron-rna-structure/SKILL.md).
- **miRNA seed/target pairing, pre-miRNA hairpins** → [`bio-annotation`](../../bio-annotation/SKILL.md) (guarded).
