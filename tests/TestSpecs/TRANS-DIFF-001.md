# Test Specification: TRANS-DIFF-001

**Test Unit ID:** TRANS-DIFF-001
**Area:** Transcriptome
**Algorithm:** Differential Expression (log2 fold change, Welch's t-test, Benjamini-Hochberg FDR)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Love, Huber & Anders (2014) — DESeq2, Genome Biology 15:550 | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC4302049/ | 2026-06-13 |
| 2 | Benjamini & Hochberg (1995), JRSS-B 57(1):289–300 | 1 (via 2/4) | https://doi.org/10.1111/j.2517-6161.1995.tb02031.x ; https://en.wikipedia.org/wiki/False_discovery_rate ; https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html | 2026-06-13 |
| 3 | Welch (1947), Biometrika 34 (t-test) | 4 (via Wikipedia) | https://en.wikipedia.org/wiki/Welch%27s_t-test | 2026-06-13 |
| 4 | Student's t-distribution CDF (regularized incomplete beta) | 4 | https://en.wikipedia.org/wiki/Student%27s_t-distribution | 2026-06-13 |
| 5 | Science Park RNA-seq lesson — Differential expression | 3 | https://scienceparkstudygroup.github.io/rna-seq-lesson/06-differential-analysis/index.html | 2026-06-13 |

| 6 | Smyth (2004), Stat Appl Genet Mol Biol 3:3 (moderated t) | 1 | https://gksmyth.github.io/pubs/ebayes.pdf | 2026-12-23 |
| 7 | Subramanian et al. (2005), PNAS 102:15545 (GSEA); Broad `GSEA_R` GSEA.EnrichmentScore.R (tie rule) | 1 / 3 | https://doi.org/10.1073/pnas.0506580102 ; https://github.com/GSEA-MSigDB/GSEA_R | 2026-12-23 |
| 8 | Eisen et al. (1998), PNAS 95:14863 (average linkage on correlation) | 1 | https://doi.org/10.1073/pnas.95.25.14863 | 2026-12-23 |
| 9 | RNA-SeQC 2 Metrics.md | 3 | https://github.com/getzlab/rnaseqc/blob/master/Metrics.md | 2026-12-23 |
| 10 | Reference programs: R 4.3.3 `stats`, limma 3.58.1, PyDESeq2 0.7.0, gseapy 1.3.2 | 3 | `tools/review/oracles/B19/diff_*` | 2026-12-23 |

### 1.2 Key Evidence Points

1. log2 fold change = `log₂(mean_treatment / mean_control)`; positive ⇒ up in treatment (numerator) — DESeq2 (Love 2014); Science Park lesson.
2. DESeq2 reports model coefficients on the log₂ scale and adjusts p-values "using the procedure of Benjamini and Hochberg" — Love et al. (2014).
3. A gene is differentially expressed only when BOTH |log2FC| ≥ threshold AND adjusted p-value < alpha — Science Park lesson; DESeq2.
4. Welch's t-statistic `t = (X̄₂−X̄₁)/√(s²₁/N₁+s²₂/N₂)` with unbiased (N−1) variances; Welch-Satterthwaite df `ν = (s²₁/N₁+s²₂/N₂)² / [s⁴₁/(N²₁(N₁−1))+s⁴₂/(N²₂(N₂−1))]` — Welch (1947) via Wikipedia.
5. Two-sided p-value `P(|T|≥t) = I_{ν/(ν+t²)}(ν/2, ½)` (regularized incomplete beta) — Student's t-distribution CDF.
6. BH adjusted p-value (R `p.adjust`): sort p descending, multiply by `n/rank` (rank m..1), take running minimum, clamp to 1, restore order: `pmin(1, cummin(n/i·p[o]))[ro]` — Benjamini & Hochberg (1995) / R stats.

### 1.3 Documented Corner Cases

- Two-criterion gate: failing either |log2FC| or adjusted-p criterion ⇒ not significant (Science Park / DESeq2).
- Group with <2 replicates: variance undefined ⇒ gene not testable ⇒ p = 1 (Welch precondition).
- se = 0: equal means ⇒ p = 1; unequal means ⇒ p = 0 (limit of the t-statistic).
- Zero mean expression: `log₂(mean2/mean1)` undefined ⇒ pseudocount added to both means.

### 1.4 Known Failure Modes / Pitfalls

1. Reporting raw p-values across many genes inflates false positives — BH adjustment required (Science Park lesson; DESeq2).
2. Using the normal approximation instead of the t-distribution mis-estimates p-values at small N — addressed by the exact `I_x` t-CDF (Student's t-distribution source).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `FindDifferentiallyExpressed(genes, alpha, log2FoldChangeThreshold, pseudocount)` | TranscriptomeAnalyzer | **Canonical** | Welch t-test + BH FDR + two-criterion DE gate |
| `CalculateFoldChange(expression1, expression2, pseudocount)` | TranscriptomeAnalyzer | **Canonical** | log₂((mean2+c)/(mean1+c)), sign = up-in-2 |
| `AnalyzeDifferentialExpression` | TranscriptomeAnalyzer | Variant | calls `FindDifferentiallyExpressed`; sorted by p-value |
| `FindDifferentiallyExpressedModerated` | TranscriptomeAnalyzer | **Canonical** | moderated t-test (limma `eBayes`), with `meanVarianceTrend` limma-trend |
| `FitCountModel`, `CountModel.WaldTest`, `LikelihoodRatioTest`, `ShrinkFoldChanges`, `CountModelDesign` | TranscriptomeAnalyzer | **Canonical** | count model with any design |
| `FindDifferentiallyExpressedFromCounts`, `CalculateSizeFactors` | TranscriptomeAnalyzer | **Canonical** | negative binomial model (DESeq2) |
| `PerformOverRepresentationAnalysis` | TranscriptomeAnalyzer | **Canonical** | exact hypergeometric test + BH |
| `CalculateEnrichmentScore` (2), `PerformGeneSetEnrichmentAnalysis` | TranscriptomeAnalyzer | **Canonical** | GSEA |
| `CalculatePearsonCorrelation`, `BuildCoExpressionNetwork`, `ClusterGenesByExpression` | TranscriptomeAnalyzer | **Canonical** | co-expression |
| `PerformPCA`, `AnalyzePrincipalComponents`, `CalculateQualityMetrics` | TranscriptomeAnalyzer | **Canonical** | sample overview |
| `Trigamma`, `TrigammaInverse`, `HypergeometricUpperTail`, `BenjaminiHochbergAdjust`, `PearsonCorrelation`, `Lowess`, `FQuantile`, `TryCholesky` | StatisticsHelper | Helper | shared statistics |
| `LocalRegression`, `NaturalCubicSpline` | Infrastructure | Helper | trends of a variance over the mean |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-01 | `CalculateFoldChange(a,b) = −CalculateFoldChange(b,a)` (sign symmetry) | Yes | log-ratio definition, DESeq2 / Science Park |
| INV-02 | Equal group means ⇒ log2FC = 0 and p-value = 1 ⇒ not significant | Yes | log-ratio = 0; t = 0 ⇒ p = 1 |
| INV-03 | Adjusted p-value ≥ raw p-value and ≤ 1 for every gene | Yes | BH step-up clamps to ≤1 and inflates by n/rank ≥ 1 |
| INV-04 | Adjusted p-values are monotone non-decreasing in raw-p ascending order | Yes | BH cumulative-minimum (R p.adjust) |
| INV-05 | A gene is significant iff |log2FC| ≥ threshold AND adjusted p < alpha | Yes | two-criterion gate, Science Park / DESeq2 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | FoldChange UP | control {10,10,10}, treatment {40,40,40} | log2FC = +1.8981204 (log₂(41/11)) | DESeq2; Science Park |
| M2 | FoldChange sign symmetry | swap arguments | DOWN = −1.8981204 = −UP (INV-01) | DESeq2; Science Park |
| M3 | FoldChange flat | equal means | log2FC = 0 | log-ratio definition |
| M4 | Welch t-stat & df | control {1,2,3}, treatment {7,8,9} | t = 7.3484692, ν = 4, p = 0.0018262607 | Welch 1947; Student t CDF; SciPy cross-check |
| M5 | BH adjusted p-values | raw (0.001,0.4,0.5,0.9) | adjusted (0.004,0.66667,0.66667,0.9) | BH 1995 / R p.adjust |
| M6 | BH monotone & ≥ raw | same set | adjusted non-decreasing in p-order; each ≥ raw, ≤1 (INV-03,04) | BH 1995 |
| M7 | DE two-criterion gate | strong DE gene vs flat gene | strong gene IsSignificant=true (|log2FC|≥thr & adjP<alpha); flat gene false | Science Park; DESeq2 |
| M8 | DE regulation label | UP gene vs DOWN gene | "Upregulated" (log2FC>0) / "Downregulated" (log2FC<0) | DESeq2 sign convention |

| M9 | AnalyzeDE exact p | {1,2,3} vs {7,8,9}; {10,12,11} vs {13,15,16} | p = 0.0018262607, 0.0321988216 | R `t.test` |
| M10 | Moderated t | 6 genes, 3 vs 3; 3 genes of equal variance (d₀ = ∞); 1 gene | p-values of limma; pooled t-test | limma `eBayes` |
| M11 | Count model | 60 genes 3 vs 3 with an outlier; 40 genes 8 vs 7 with two | base mean, log2FC, SE, dispersion, p, adjusted p | PyDESeq2 |
| M12 | Size factors | data set of M11; hand-made example | PyDESeq2 values; √½, √2 | Love et al. 2014 |
| M13 | ORA | k/N/M/n = 5/100/20/10; 3/1000/5/5 | p = 0.0254645464, 5.99994e-7; BH over reported sets | R `phyper` |
| M14 | Enrichment score | 12 genes, 3 sets, weights 1 and 0 (one tie) | 0.860294, −0.767442, 0.469697; 0.625, −0.75, −0.25 | GSEA definition |
| M15 | GSEA null | the sets of M14 | p → 2/45, 0.106667; NES → 1.530125, −1.405537 | enumeration of 495 sets |
| M16 | Clustering | 6 profiles, k = 1..5, 9 | R `cutree` partitions; mean correlations; order independence | R `hclust` |
| M17 | PCA | 4 samples × 5 genes | scores, loadings, variances | R `prcomp` |
| M18 | Statistics helpers | trigamma, hypergeometric tail (also all cases N ≤ 9), BH with NaN, Pearson, LOWESS | R values, enumeration | R `stats` |
| M19 | Count model, local trend | 60 genes 3 vs 3, where the parametric trend oscillates (seed 17) or has a negative coefficient (seed 52) | all values of DESeq2; p within 3e-3 and 7e-3 | DESeq2 |
| M20 | limma-trend | 5, 12, 35 and 40 genes (line, 3 and 4 degrees of freedom); 7 genes of equal variance | p-values of limma; prior variance exp(ln 2 − ψ(2)) | limma `eBayes(trend = TRUE)` |
| M21 | GSEA FDR q-value | 5 scores with 20 null scores; 4 sets on 12 genes | 0.5, 0.75, 5/6, 0.5, 0.75; 0.0588, 0.1852, 0.1895, 0.2473 | gseapy; enumeration |
| M22 | Local regression, natural spline | 14 points, 9 positions inside and outside the range; 6 points | values of locfit and `ns` | locfit, R `splines` |
| M23 | Count model with any design | 60 genes each: batch + three groups, unbalanced; age + three groups; three groups of 8 with outliers | contrasts over the reference and between other levels, LRT, both shrinkages, prior scales | DESeq2, PyDESeq2, statsmodels |
| M24 | Parametrisation | another reference level; cell means as matrix | the same contrasts and LRT | definition |
| M25 | s-values | data of M23 | Φ(−\|mode\|/deviation); mean over the better genes | Stephens 2016; Zhu et al. 2019 |
| M26 | F quantile, Cholesky factor | 6 quantiles; 2 × 2 matrices | values of R `qf`; exact factor | R |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Empty input | no genes | empty result | degenerate |
| S2 | Identical groups | control = treatment | log2FC=0, p=1, not significant (INV-02) | both criteria fail |
| S3 | <2 replicates | one replicate per group | p = 1, not significant | Welch precondition / failure mode |
| S4 | Threshold gate | strong p but |log2FC| below threshold | not significant | two-criterion gate (INV-05) |

| S5 | Invalid input | negative / non-finite expression, ragged profiles, background too small, duplicate genes, no replicate | exception | no defined result |
| S8 | Degenerate trends | fewer than 3 genes, one mean, most points at one position | no trend, constant or null | |
| S6 | Pearson degenerate | equal constants {0.1,0.1,0.1}; magnitudes 1e±100 | 0; ±1 | rounding of the mean, under- and overflow |
| S7 | Options | correlation threshold, functional sets, outlier handling off, detection threshold, gene limits of GSEA | documented effect | |
| S9 | Two-group method with shrinkage | both priors | posterior modes; the same p-values; threshold on the shrunken value | |
| S10 | Shrinkage without differences | equal counts in both groups | 0, finite deviations | prior without width |
| S11 | Designs | genes without reads, no genes, confounded or not nested designs, unknown names, other design, no residual df | NaN, empty, exception | |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | FoldChange zero mean | control mean 0, treatment positive | finite log2FC (pseudocount), positive sign | degenerate pseudocount convention |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No test file exists for TRANS-DIFF-001. Searched `tests/Seqeron/Seqeron.Genomics.Tests/` — sibling file `TranscriptomeAnalyzer_ExpressionQuantification_Tests.cs` (TRANS-EXPR-001) only; no `FindDifferentiallyExpressed`/`CalculateFoldChange` tests.
- Production: `TranscriptomeAnalyzer` had `AnalyzeDifferentialExpression` (overlapping concept) but the registry-canonical methods `FindDifferentiallyExpressed` and `CalculateFoldChange` did not exist.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new unit |
| M2 | ❌ Missing | new unit |
| M3 | ❌ Missing | new unit |
| M4 | ❌ Missing | new unit |
| M5 | ❌ Missing | new unit |
| M6 | ❌ Missing | new unit |
| M7 | ❌ Missing | new unit |
| M8 | ❌ Missing | new unit |
| S1 | ❌ Missing | new unit |
| S2 | ❌ Missing | new unit |
| S3 | ❌ Missing | new unit |
| S4 | ❌ Missing | new unit |
| C1 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_DifferentialExpression_Tests.cs` — M1–M8, S1–S4, C1.
- **Further files:** `Unit/Annotation/TranscriptomeAnalyzer_ExpressionStatistics_Tests.cs` (M9, M10, M13–M17, M20, M21, S5–S8), `Unit/Annotation/TranscriptomeAnalyzer_CountModel_Tests.cs` (M11, M12, M19), `Unit/Annotation/TranscriptomeAnalyzer_CountDesigns_Tests.cs` (M23–M25, S9–S11), `Unit/Core/StatisticsHelper_MultipleTesting_Tests.cs` (M18, M26), `Unit/Core/LocalRegression_Tests.cs` (M22, S8).
- **Remove:** nothing (no pre-existing tests for these methods).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `TranscriptomeAnalyzer_DifferentialExpression_Tests.cs` | canonical TRANS-DIFF-001 fixture | 13 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | implemented exact log2FC | ✅ Done |
| 2 | M2 | ❌ Missing | implemented sign symmetry | ✅ Done |
| 3 | M3 | ❌ Missing | implemented flat = 0 | ✅ Done |
| 4 | M4 | ❌ Missing | implemented Welch t/df/p | ✅ Done |
| 5 | M5 | ❌ Missing | implemented BH adjusted values | ✅ Done |
| 6 | M6 | ❌ Missing | implemented BH monotone/≥raw | ✅ Done |
| 7 | M7 | ❌ Missing | implemented two-criterion gate | ✅ Done |
| 8 | M8 | ❌ Missing | implemented regulation label | ✅ Done |
| 9 | S1 | ❌ Missing | implemented empty input | ✅ Done |
| 10 | S2 | ❌ Missing | implemented identical groups | ✅ Done |
| 11 | S3 | ❌ Missing | implemented <2 replicates | ✅ Done |
| 12 | S4 | ❌ Missing | implemented threshold gate | ✅ Done |
| 13 | C1 | ❌ Missing | implemented zero-mean pseudocount | ✅ Done |

**Total items:** 13
**✅ Done:** 13 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `CalculateFoldChange_TreatmentHigher_ReturnsExactLog2Ratio` |
| M2 | ✅ Covered | `CalculateFoldChange_ArgumentsSwapped_ReturnsNegatedValue` |
| M3 | ✅ Covered | `CalculateFoldChange_EqualMeans_ReturnsZero` |
| M4 | ✅ Covered | `FindDifferentiallyExpressed_WelchExample_ReturnsExactStatisticAndPValue` |
| M5 | ✅ Covered | `FindDifferentiallyExpressed_BenjaminiHochberg_ReturnsExactAdjustedPValues` |
| M6 | ✅ Covered | `FindDifferentiallyExpressed_AdjustedPValues_AreMonotoneAndGreaterEqualRaw` |
| M7 | ✅ Covered | `FindDifferentiallyExpressed_TwoCriterionGate_FlagsOnlyStrongGene` |
| M8 | ✅ Covered | `FindDifferentiallyExpressed_RegulationLabel_MatchesFoldChangeSign` |
| S1 | ✅ Covered | `FindDifferentiallyExpressed_EmptyInput_ReturnsEmpty` |
| S2 | ✅ Covered | `FindDifferentiallyExpressed_IdenticalGroups_NotSignificant` |
| S3 | ✅ Covered | `FindDifferentiallyExpressed_SingleReplicate_PValueIsOne` |
| S4 | ✅ Covered | `FindDifferentiallyExpressed_BelowFoldChangeThreshold_NotSignificant` |
| C1 | ✅ Covered | `CalculateFoldChange_ZeroControlMean_ReturnsFinitePositiveValue` |

---

## 6. Assumption Register

**Total assumptions:** 3

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Fold-change pseudocount = 1 by default (as Seurat `FoldChange`; a parameter) | CalculateFoldChange, C1 |
| 2 | <2 replicates per group ⇒ p-value = 1 (Welch precondition undefined) | FindDifferentiallyExpressed, S3 |
| 3 | se = 0: equal means ⇒ p = 1, unequal means ⇒ p = 0 | FindDifferentiallyExpressed |

All three are degenerate-input conventions; none changes any non-degenerate (N≥2, finite-variance) output defined by the cited formulas.

---

## 7. Open Questions / Decisions

1. Resolved 2026-12-23: the moderated t-test and the DESeq2 count model are implemented as opt-in methods next to the Welch test, which stays the default because it needs no other genes and accepts any normalised values.
2. Resolved 2026-12-23: DESeq2 1.42.0 is the reference where it and PyDESeq2 differ (start of the trend iteration, prior with three or fewer residual degrees of freedom).

---

## 8. Additions of 2026-12-23 (DESeq2 oracle, pseudocount)

| Test | Expected values from |
|------|----------------------|
| `Counts_MatchDESeq2` (3 against 3 with outliers in the trend; 2 against 2 with a wide prior) | DESeq2 1.42.0, `diff_deseq2_oracle.R` |
| `Counts_LargeDispersion_HasTheMaximumLikelihoodFoldChange` | ratio of the group means |
| `DifferentialExpression_BothMethodsGiveTheSameResults`, `FoldChange_Pseudocount` | definition |

## 9. Additions of 2026-12-23 (trend genes, thresholds, apeglm)

| Test | Expected values from |
|------|----------------------|
| `Counts_MatchDESeq2` with `NearPoisson`; for all data sets standard error, ln p, and the density at the dispersion | DESeq2 1.42.0, `diff_near_poisson_oracle.R`, `diff_deseq2_oracle.R` |
| `Wald_AgainstAThreshold_MatchesDESeq2` (four alternatives), `Wald_ThresholdZero_GivesTheTestsAgainstZero`, `Wald_GeneEmptiedByTheOutlierTreatment_IsNeverSignificant`, `TwoGroups_ThresholdTest_IsStricterThanTheFilter` | DESeq2 1.42.0, `diff_threshold_oracle.R` |
| `Moderated_AgainstAThreshold_MatchesLimmaTreat`, `Moderated_AgainstAThresholdWithTrend_MatchesLimmaTreat`, `Moderated_AgainstAThreshold_LimitCases` | limma 3.58.1 `treat`, `diff_threshold_oracle.R` |
| `CauchyShrinkage_MatchesApeglm` | apeglm 1.24.0, `diff_apeglm_oracle.R` |

## 10. Additions of 2026-12-23 (weights, factors per gene, shrunken contrasts)

`Unit/Annotation/TranscriptomeAnalyzer_CountWeights_Tests.cs`.

| Test | Expected values from |
|------|----------------------|
| `ObservationWeights_MatchDESeq2`, `FactorsPerGene_MatchDESeq2`, `PositiveCounts_MatchDESeq2` | DESeq2 1.42.0, `diff_weights_oracle.R` |
| `ShrunkenContrasts_MatchDESeq2AndApeglm` | DESeq2 1.42.0, apeglm 1.24.0, `diff_weights_oracle.R` |
| `ShrunkenContrasts_DoNotDependOnTheReferenceLevel`, `ShrunkenContrasts_OfWeights_AreThoseOfTheSameComparison` | definition; direct maximisation with scipy for the tolerance |
| `ObservationWeights_OnlyTheirRatiosWithinAGeneMatter`, `…_AnOutlierWithoutWeight_IsNone`, `…_ThatLeaveALevelWithoutCounts_GiveNoResult` | definition |
| `PositiveCounts_AreMediansOverTheGenesOfTheSample` | calculation by hand |
| `FactorsPerGene_EqualInAllGenes_AreSizeFactors`, `TwoGroups_UseTheGivenNormalization`, `InvalidFactorsAndWeights_Throw` | contract |
