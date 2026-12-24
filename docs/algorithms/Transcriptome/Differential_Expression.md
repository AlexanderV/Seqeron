# Differential Expression

| Field | Value |
|-------|-------|
| Algorithm Group | Transcriptome Analysis |
| Test Unit ID | TRANS-DIFF-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Implemented |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Differential expression analysis identifies genes whose expression differs between two conditions (for example treatment versus control). For each gene it reports a **log2 fold change** (the log2 ratio of mean expression between the two conditions) and a **p-value** from a two-sample test, then corrects the p-values across all genes for multiple testing and flags genes that are both biologically and statistically significant. This implementation uses the classical replicate-level estimator: mean log2 ratio for effect size, Welch's unequal-variance t-test for significance, and the Benjamini-Hochberg step-up procedure for false-discovery-rate control. It is a specification-driven statistical procedure (exact given the input replicates), not a probabilistic model fit. [1][2][3][5] Two opt-in methods share information between genes: the moderated t-test for log2 values [6] and the negative binomial model of DESeq2 for raw read counts [1]. The unit also covers the analyses downstream of the test: over-representation, GSEA, co-expression, clustering, PCA and basic QC (§2.6).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

RNA-seq and microarray studies measure expression of thousands of genes across replicated samples. A gene is "differentially expressed" between two conditions when its expression changes by a meaningful magnitude and the change is unlikely under the null hypothesis of no difference. Because thousands of hypotheses are tested simultaneously, raw p-values must be adjusted to control the false discovery rate (FDR). [1][5]

### 2.2 Core Model

**Log2 fold change.** For replicate expression vectors of condition 1 (control) and condition 2 (treatment) with means `m1` and `m2`:

```
log2FC = log2((m2 + c) / (m1 + c))
```

a positive value means higher expression in the treatment (numerator). The unregularized definition is `log2(m2/m1)`; a pseudocount `c` is added to both means to keep the ratio finite when a mean is zero. [1][5]

**Welch's two-sample t-test** (unequal variances) on the replicates, with unbiased (N-1) sample variances `s1², s2²` and sizes `N1, N2`:

```
t  = (m2 - m1) / sqrt(s1²/N1 + s2²/N2)
ν  = (s1²/N1 + s2²/N2)² / [ s1⁴/(N1²(N1-1)) + s2⁴/(N2²(N2-1)) ]
```

The two-sided p-value is the exact Student's t tail via the regularized incomplete beta function:

```
p = I_{ν/(ν+t²)}(ν/2, 1/2)
```

[3][4]

**Benjamini-Hochberg FDR.** With `m` p-values ordered ascending `p(1) ≤ … ≤ p(m)`, the BH-adjusted p-value (matching R's `p.adjust(method="BH")`) is the cumulative minimum, from the largest p-value downward, of `m·p(i)/i`, clamped to 1. The decision form: reject the largest `k` with `p(k) ≤ (k/m)α`. [2]

**Significance gate.** A gene is differentially expressed when **both** `|log2FC| ≥ threshold` **and** `adjusted p-value < α`. [1][5]

**Moderated t-test** (log2 values) [6]. With the pooled variance `s²` of a gene on `d = N1 + N2 − 2` degrees of freedom and
`e = ln s² − ψ(d/2) + ln(d/2)`:

```
ψ′(d0/2) = var(e) − mean ψ′(d/2)            s0² = exp(mean(e) + ψ(d0/2) − ln(d0/2))
s̃²       = (d0·s0² + d·s²)/(d0 + d)         t̃   = (m2 − m1)/(s̃·√(1/N1 + 1/N2))   on min(d0 + d, Σd) df
```

If `var(e) ≤ mean ψ′(d/2)` the prior is infinitely strong (`d0 = ∞`) and `s̃²` is the unweighted mean of the variances of all genes, as limma 3.58.1 computes it (the pooled variance when all genes have the same `d`; the paper gives `exp(ē)`).

With `testAgainstThreshold` (**TREAT** [17]) the null hypothesis is `|β| ≤ τ` instead of `β = 0`:
`p = P(T > (|m2 − m1| − τ)/se) + P(T > (|m2 − m1| + τ)/se)` with the same `se = s̃·√(1/N1 + 1/N2)` and degrees of freedom.

With `meanVarianceTrend` (**limma-trend** [13]) `mean(e)` is replaced by a regression spline of `e` on the mean log2 value `A` of the
gene, `var(e)` by the residual variance of that regression, and `s0²` becomes a function of `A`; for `d0 = ∞`, `s̃² = exp(spline(A))`.
The spline is a natural cubic one with inner knots at quantiles of `A` [14]. The paper does not give its size; the values of limma
were found from its output: 4 degrees of freedom from 30 genes on, 3 from 6, 2 (a line) from 3, no trend below.

**Negative binomial model** (raw counts) [1]. `K ~ NB(mean s_j·q, variance μ + αμ²)`:

The design matrix `X` (`ln q = Xβ`, `p` coefficients, `m` samples) can hold an intercept with one condition (the two-group method),
factors with any number of levels, numeric covariates, or any other full-rank matrix.

1. Size factors `s_j`: median over genes of count / geometric mean, over genes counted in every sample. Instead: `poscounts` for sparse
   data ([Expression_Quantification](./Expression_Quantification.md)), known factors, or a factor `s_ij` for every gene and sample [1],
   which can hold gene length or GC content.
2. Gene-wise dispersion: maximum of the Cox-Reid adjusted profile likelihood, uphill from a moment estimate. The means are those of
   the groups when the design has as many different rows as coefficients, otherwise those of the model fitted with that estimate.
3. Trend `α(μ) = a0 + a1/μ` by gamma regression, without the genes whose dispersion is below 1e-6 (100 times the lower bound). Every round uses the genes whose dispersion is within `[1e-4, 15)` times the
   trend of the round before, starting from `0.1 + 1/μ`. If a round gives no two positive coefficients, or ten rounds do not
   converge, the trend is a local regression of `ln α` on `ln μ`: tricube weights times `μ`, quadratic, bandwidth to the nearest
   70 % of the genes, fitted on an adaptive grid with cubic interpolation [15]. With too few genes for that (two, or most at one
   mean) it is the 0.1 % trimmed mean dispersion.
4. Log-normal prior around the trend; final dispersion = posterior mode, or the gene's own when it lies more than two residual
   deviations above the trend. The prior variance `σ²` is
   - with more than 3 residual degrees of freedom `df = m − p`: `max(MAD² − ψ′(df/2), 0.25)`;
   - with 1 to 3: the `σ²` in `[0.25, 8]` that minimises the Kullback-Leibler divergence from the observed log residuals to the
     distribution of `ln(χ²_df/df) + N(0, σ²)`. This equals maximum likelihood. The paper simulates that distribution; here its
     density is integrated numerically.
5. Coefficients by iteratively reweighted least squares with means of at least 0.5, started at the maximum of the likelihood. Wald
   test of a contrast `c`: `p = 2·Φ(−|c'β|/√(c'Σc))`. If two compared levels both have no reads, the fold change is 0 and p = 1.
6. Count outliers: Cook's distance above the 99 % quantile of `F(p, m − p)`. With ≥ 7 replicates (equal rows of the design) the count
   is replaced by the trimmed mean and the gene is fitted again, with 3–6 the gene gets no p-value.
7. Independent filtering on the mean count, then Benjamini-Hochberg.

**Observation weights** `w_ij` (opt-in) [18], for example the probability that a zero of a single-cell experiment is no dropout. They are
divided by the largest one of the gene.

- The log-likelihood is `Σ w·ln NB`, the matrix of the fit `XᵀWX` with `W = w·μ/(1 + αμ)`, the mean of a gene `Σ w·k/s` over the number
  of samples. The means of step 2 always come from the fitted model.
- The determinant of the Cox-Reid adjustment has no factor `w`; samples with `w ≤ 0.01` are left out of it.
- Size factors, residual degrees of freedom and the F quantile of step 6 stay the same. A sample with `w ≤ 0.01` is no replicate there.
- A gene whose counts of positive weight do not determine all coefficients has no result.

**Tests against a fold-change threshold θ** (opt-in, `FoldChangeAlternative`) [1]. With `b = c'β`, its standard error `s` and `Q = 1 − Φ`:

| Alternative | p | DESeq2 `altHypothesis` |
|-------------|---|------------------------|
| `NotZero` (default) | `2·Q(\|b\|/s)`; `\|b\| ≥ θ` is a filter after the test | `greaterAbs` with `lfcThreshold = 0` |
| `GreaterAbsolute` | `min(1, 2·Q((\|b\| − θ)/s))` | `greaterAbs` |
| `LessAbsolute` (θ > 0) | `Q((θ − \|b\|)/s)`, the larger of the two one-sided tests | `lessAbs` |
| `Greater`, `Less` | `Q((b − θ)/s)`, `Q((−θ − b)/s)` | `greater`, `less` |

The filter loses the meaning of the false discovery rate: the adjusted p-value refers to `β = 0`, so genes with a true change below θ are
among the significant ones [1][17].

**Likelihood-ratio test** [1]. A reduced design, nested in the full one with `r < p` coefficients, is fitted with the same dispersions:
`2(ℓ_full − ℓ_reduced)` is compared with `χ²(p − r)`. This tests for example any difference between more than two groups.

**Shrinkage of fold changes** (opt-in; the p-values stay those of the unshrunken model). The estimate is the mode of the posterior, its
deviation comes from the curvature there.

- Normal prior [1]: `β_i ~ N(0, σ_i²)` for every coefficient except the intercept. `σ_i` matches the weighted 95 % quantile of `|β_i|` to
  that of a normal distribution; a gene has the weight `1/(1/mean + trend)`, and estimates of `|log2| ≥ 10` (a group without reads)
  are left out. The weights are an addition of DESeq2 after the paper.
- Cauchy prior [16]: `β ~ Cauchy(0, S)` for the shrunken coefficient and `N(0, 15²)` for the others, on the natural log scale.
  `S = min(√A, 1)`, where `A` solves `Σ (β² − SE² − A)/(A + SE²)² = 0` over the genes. The posterior can have two modes; the higher
  one is taken. Large, well supported fold changes stay almost unchanged.
- A contrast that is no coefficient, for example two levels neither of which is the reference:
  - Normal prior: the model has a coefficient for every level of every factor, and all levels of a factor share the variance that is the
    mean over all pairs of levels. The result does not depend on the reference levels. A design given as a matrix has no levels, so
    there only single coefficients can be shrunk.
  - Cauchy prior: the design is written in other coefficients, one of which is the contrast (for two levels: with the denominator as
    reference).
- Local false sign rate `Φ(−|mode|/deviation)`; the s-value of a gene is the mean rate of all genes whose rate is not larger [16].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `CalculateFoldChange(a,b) = −CalculateFoldChange(b,a)` | log2((m2+c)/(m1+c)) = −log2((m1+c)/(m2+c)) |
| INV-02 | Equal group means ⇒ log2FC = 0 and p = 1 ⇒ not significant | ratio = 1 ⇒ log2 = 0; t = 0 ⇒ p = I_x(ν/2,½) at x=1 = 1 |
| INV-03 | Adjusted p ≥ raw p and ≤ 1 | BH multiplies by m/rank ≥ 1 and clamps to 1 [2] |
| INV-04 | Adjusted p-values are monotone non-decreasing in raw-p order | BH cumulative minimum from largest p down [2] |
| INV-05 | Significant ⇔ `|log2FC| ≥ threshold` AND `adjusted p < α`; for a test against the threshold ⇔ `adjusted p < α` | two-criterion gate [1][5] |

### 2.5 Comparison with Related Methods

| Aspect | `FindDifferentiallyExpressed` | `FindDifferentiallyExpressedModerated` | `FindDifferentiallyExpressedFromCounts` |
|--------|------------------------------|----------------------------------------|----------------------------------------|
| Input | normalised, linear scale | log2 scale | raw read counts |
| Effect size | log2 ratio of means (pseudocount, default 1) | difference of log2 means | maximum-likelihood log2 coefficient |
| Significance | Welch t-test | moderated t-test | Wald test; with `FitCountModel` contrasts and likelihood-ratio test |
| Test against a fold-change threshold | no | `testAgainstThreshold` (TREAT) | `alternative` |
| Variance model | per gene | shrunk to a common value or a trend over the mean | dispersion shrunk to a mean-dependent trend |
| Multiple testing | Benjamini-Hochberg | Benjamini-Hochberg | Benjamini-Hochberg after independent filtering |
| Reference | R `t.test` | limma `eBayes`, `treat` | DESeq2 / PyDESeq2 |

### 2.6 Downstream Analyses

| Method | Definition | Reference |
|--------|------------|-----------|
| `PerformOverRepresentationAnalysis` | exact hypergeometric tail P(X ≥ k), fold enrichment k·N/(n·M), BH over sets with an overlap | R `phyper` [7] |
| `CalculateEnrichmentScore` | largest deviation of P_hit − P_miss, hits weighted by \|metric\|^p (p = 1; the overload without metrics is unweighted); a tie of the two extremes gives the negative one | GSEA [8] |
| `PerformGeneSetEnrichmentAnalysis` | gene permutation; NES = ES / mean null score of the same sign; p = (1 + b)/(1 + m) within that sign [9]; BH; `FdrQValue` = share of all null NES of that sign ≥ NES / share of observed NES ≥ NES, at most 1 [8] | GSEA preranked, gseapy, fgsea |
| `CalculatePearsonCorrelation`, `BuildCoExpressionNetwork` | Pearson r (0 if undefined); edges with \|r\| ≥ threshold | R `cor` |
| `ClusterGenesByExpression` | average linkage on 1 − r, cut to k clusters and optionally at a minimum correlation; medoid as representative; ORA for functions | R `hclust` + `cutree` [10] |
| `PerformPCA`, `AnalyzePrincipalComponents` | SVD of the centred matrix of the `topGenes` most variable genes; largest loading of a component positive | R `prcomp`, DESeq2 `plotPCA` |
| `CalculateQualityMetrics` | mapped/total, exonic/mapped, rRNA/mapped, genes with at least a minimum count | RNA-SeQC 2 [11] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `genes` | `IEnumerable<(string GeneId, IReadOnlyList<double> Condition1, IReadOnlyList<double> Condition2)>` | required | Per-gene replicate expression for the two conditions | null → empty result; per-group N ≥ 2 to be testable |
| `alpha` | `double` | 0.05 | Adjusted-p (FDR) significance threshold | 0 < α ≤ 1 |
| `log2FoldChangeThreshold` | `double` | 1.0 | Minimum |log2 fold change| for significance | ≥ 0 |
| `pseudocount` | `double` | 1.0 | Added to both means in the fold change (also in `CalculateFoldChange` and `AnalyzeDifferentialExpression`) | ≥ 0, finite |
| `expression1` | `IReadOnlyList<double>` | required | Replicates of condition 1 (control / reference) | null/empty → 0 |
| `expression2` | `IReadOnlyList<double>` | required | Replicates of condition 2 (treatment, numerator) | null/empty → 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `GeneId` | string | Gene identifier |
| `Log2FoldChange` | double | log2((m2+c)/(m1+c)); positive = up in condition 2 |
| `PValue` | double | Raw two-sided Welch t-test p-value |
| `AdjustedPValue` | double | Benjamini-Hochberg FDR-adjusted p-value |
| `IsSignificant` | bool | True iff |log2FC| ≥ threshold AND adjusted p < α |
| `Regulation` | string | "Upregulated" / "Downregulated" / "Unchanged" by log2FC sign |

### 3.3 Preconditions and Validation

`null` gene enumerable → empty result. `null`/empty expression lists → fold change 0. A group with fewer than 2 replicates cannot form an unbiased variance, so its p-value is set to 1 (not testable). Zero standard error: identical means → p = 1; separated means → p = 0. Inputs are treated as already-normalized expression values (no internal library-size normalization). Negative or non-finite expression values have no log ratio and throw an `ArgumentException`; degenerate but valid cases resolve to the documented conventions.

## 4. Algorithm

### 4.1 High-Level Steps

1. For each gene compute `log2FC = log2((mean2+c)/(mean1+c))`.
2. For each gene compute the raw two-sided Welch t-test p-value (exact Student's t tail).
3. Adjust all raw p-values with the Benjamini-Hochberg step-up procedure.
4. Flag a gene significant iff `|log2FC| ≥ threshold` AND `adjusted p < α`; label regulation by the sign of log2FC.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Pseudocount `c` for the fold-change ratio, default 1: the default of the same formula, `log2((mean2 + c)/(mean1 + c))`, in Seurat [12]. With `c = 0` a zero mean gives ±∞.
- Welch-Satterthwaite degrees of freedom and the regularized incomplete beta `I_x(a,b)` (Lentz continued fraction) for the exact t tail. [3][4]
- BH adjustment = cumulative minimum of `m·p(i)/i` from largest rank down, clamped to 1 (R `p.adjust` BH). [2]

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `FindDifferentiallyExpressed` | O(g·s + g·log g) | O(g) | g genes, s replicates per gene; the g·log g term is the BH sort |
| `CalculateFoldChange` | O(s) | O(1) | two mean passes |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [TranscriptomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs)

- `TranscriptomeAnalyzer.CalculateFoldChange(expression1, expression2, pseudocount)`: log2 fold change between two conditions.
- `TranscriptomeAnalyzer.FindDifferentiallyExpressed(genes, alpha, log2FoldChangeThreshold, pseudocount)`: per-gene fold change + Welch t-test p-value + BH adjustment + two-criterion significance gate.
- `TranscriptomeAnalyzer.AnalyzeDifferentialExpression(expressionData, ...)`: calls `FindDifferentiallyExpressed`, sorts by p-value and leaves out genes that lack a group.
- `TranscriptomeAnalyzer.FindDifferentiallyExpressedModerated(genes, ...)`: moderated t-test on log2 values; `meanVarianceTrend: true` for limma-trend, `testAgainstThreshold: true` for TREAT.
- `TranscriptomeAnalyzer.FindDifferentiallyExpressedFromCounts(genes, ...)`: negative binomial model, in [TranscriptomeAnalyzer.CountModel.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountModel.cs). Its size factors (`CalculateSizeFactors`) are described in [Expression_Quantification](./Expression_Quantification.md).
  `foldChangePrior` shrinks the fold changes; `alternative` tests against the threshold; `normalization` replaces the size factors.
- `TranscriptomeAnalyzer.FitCountModel(genes, design, handleOutliers, normalization, observationWeights)`: the same model with a `CountModelDesign`, in [TranscriptomeAnalyzer.CountDesigns.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountDesigns.cs). The result has `WaldTest(contrast, ..., alternative)`, `LikelihoodRatioTest(reducedDesign)` and `ShrinkFoldChanges(coefficient or contrast, prior)` (priors in [TranscriptomeAnalyzer.FoldChangeShrinkage.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.FoldChangeShrinkage.cs)).
- `TranscriptomeAnalyzer.CountNormalization`: `MedianOfRatios` (default), `PositiveCounts`, `FromSizeFactors`, `FromGeneFactors`, in [TranscriptomeAnalyzer.Normalization.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.Normalization.cs).
- Shared helpers in `Seqeron.Genomics.Infrastructure`: `StatisticsHelper` (Welch p-value, F quantile, Cholesky factor, trigamma, hypergeometric tail, BH, Pearson, LOWESS), `LocalRegression`, `NaturalCubicSpline`, `HierarchicalClustering`, `PrincipalComponents`.

### 5.2 Current Behavior

The t-test methods take already-normalized values; only the count model normalizes, with its size factors. The two-sided p-value uses the exact Student's t tail (regularized incomplete beta), not a normal approximation. This unit does not use the repository suffix tree: there is no substring search, pattern matching, or occurrence enumeration — the computation is purely numeric over expression vectors, so the suffix tree does not apply.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- log2 fold change as the log2 ratio of mean expression between treatment and control. [1][5]
- Welch's unequal-variance t-statistic with unbiased (N-1) variances and Welch-Satterthwaite df. [3]
- Exact two-sided Student's t p-value `I_{ν/(ν+t²)}(ν/2, ½)`. [4]
- Benjamini-Hochberg step-up adjusted p-values (R `p.adjust` BH algorithm). [2]
- Two-criterion DE gate: |log2FC| ≥ threshold AND adjusted p < α. [1][5]

**Intentionally simplified:**

- None.

**Not implemented:**

- None known for the count model. The weights themselves (for example of a zero-inflated model) and the factors per gene are input.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Fold-change pseudocount = 1 by default | Convention | Pulls the fold change of genes with low means towards 0; never changes its sign | accepted | default of Seurat [12]; parameter `pseudocount`. Until 2026-12 `AnalyzeDifferentialExpression` used 0.01 |
| 2 | <2 replicates ⇒ p = 1 | Assumption | Single-replicate genes never flagged significant | accepted | Welch precondition; Evidence Assumption 2 |
| 3 | se = 0 ⇒ p = 1 (equal means) / 0 (unequal) | Assumption | Degenerate zero-variance groups | accepted | limit of t-statistic; Evidence Assumption 3 |
| 4 | Dispersion prior with ≤ 3 residual degrees of freedom | Deviation | The density of the paper's model is integrated instead of simulated, so there is no simulation noise; in 28 simulated designs of 3 to 5 samples the prior variance is within 0.14 of DESeq2 and the median difference of a p-value at most 0.004. Single genes near the limit for dispersion outliers can fall on the other side of it and differ by up to 0.27. PyDESeq2 uses the formula for larger designs | accepted | `diff_deseq2_oracle.R` |
| 5 | Optimiser of the count model | Deviation | Gene-wise dispersions are the maxima uphill from the moment estimate. DESeq2 and PyDESeq2 stop earlier for some genes: in 62 simulated designs the likelihood was higher here for 1147 of 6363 genes and never lower. For near-Poisson genes with high counts the likelihood is flat and the effect is larger, see item 13. Largest difference of a p-value from DESeq2 in 119 designs of 40–60 genes: median 7e-4, below 0.01 in 114, at most 0.031 (the 120th: item 7) | accepted | `diff_deseq2_oracle.R` |
| 6 | Start of the trend iteration | Parameter not in the paper | `0.1 + 1/μ` reproduces the coefficients of DESeq2. Starting from a fit to all genes, as PyDESeq2, keeps outliers in the trend and moved p-values by more than 0.05 in 31 of the 117 designs | accepted | `diff_deseq2_oracle.R` |
| 7 | Choice between the parametric and the local trend | Parameters not in the paper | For the same gene-wise dispersions the choice agrees with DESeq2 on 1499 of 1500 random inputs and the coefficients to 1e-11. Where the parametric fit oscillates the outcome is a matter of chance: for design 8v7s55 DESeq2 itself takes the parametric one in 8 of 30 runs when its dispersions are perturbed by a factor of 1e-4, so tiny differences of the dispersions decide whether p-values agree within 0.003 or are up to 0.08 apart. Design 3v3s52 is another such case (perturbation 1e-6). Both trends are fitted without the genes whose dispersion is below 1e-6, as in DESeq2; until 2026-12 the parametric one included them (item 13) | accepted | `diff_trend_oracle.R`, `diff_near_poisson_oracle.R` |
| 8 | Many genes with the same smallest or largest mean in limma-trend | Deviation | An inner knot that falls on the edge is left out; R moves it inside, or limma stops with "Problem with covariate". Happens when more than a third of the genes have no reads; leave them out first | accepted | `diff_trend_oracle.R` |
| 9 | GSEA q-value | Convention | The ratio of the paper, as gseapy; not made monotone. Null scores within 1e-12 of the observed one count as reached | accepted | `diff_gsea_oracle.py` |
| 10 | Designs, contrasts, LRT | Deviation of the optimiser (item 5) | 120 simulated designs of six kinds, 11640 genes: median difference of a Wald p-value from DESeq2 at most 4e-4; above 0.05 for 7 genes, 5 of them with 3 residual degrees of freedom. LRT: 5e-4, above 0.05 for 28 genes, the largest (0.57, mean count 1) where PyDESeq2 agrees with the value here. PyDESeq2 finds the same dispersions for `~batch + condition`: every p-value within 4e-4 | accepted | `diff_design_oracle.R`, `.py` |
| 11 | LRT against an intercept only | Deviation | The reduced model has its maximum-likelihood mean. DESeq2 and PyDESeq2 use the mean of the normalised counts, which makes the statistic slightly too large when size factors differ. For well expressed genes with equal dispersions: p-values within 4e-4 of statsmodels here, within 7e-3 in DESeq2 | accepted | `diff_design_oracle.py lrt` |
| 12 | Shrinkage of a gene with replaced outliers | Deviation | Uses the counts of the fitted model. `lfcShrink` of DESeq2 and PyDESeq2 reads the original ones and returns fold changes of the outlier (1.94 for an estimate of −2.10); given the replaced counts they agree | accepted | `diff_design_oracle.R`, `.py` |
| 13 | Many genes without overdispersion at high counts | Consequence of item 5 | 13 designs, half of the genes Poisson, means 1e3–1e6, 9500 genes. With the maxima of the gene-wise likelihood (computed in R) DESeq2 gives the values here: trend, prior and tests agree, every p-value within 0.002, median ratio of the dispersions 0.9999–1.0001, the same number of p < 0.05. With its own line search, which stops at a likelihood lower by up to 0.21 and leaves 8 to 17 % more of the genes at the lower bound, DESeq2 gets a prior variance of 0.25 to 0.5 instead of 0.3 to 1.7 and differs in single p-values by up to 0.5. PyDESeq2 fits the trend to all genes and is no reference here | accepted | `diff_near_poisson_oracle.R` |
| 14 | Cauchy prior compared with apeglm 1.24.0 | Deviation of the optimiser | 120 designs, 11640 genes: median difference of the fold change 2.5e-4 (log2), of the posterior deviation 1.7e-4, of the s-value 2.0e-4; 99 % within 0.009, 0.007 and 0.011. For equal dispersions (relative difference below 1e-3; 4679 genes) at most 0.012, 0.013 and 0.06: the search of apeglm stops near the mode. One gene with two modes and a prior of almost no width (cross01, gene 0) is −5.7 in apeglm and 0 here, where the posterior density is e¹⁰ times higher | accepted | `diff_apeglm_oracle.R` |
| 15 | Tests against a threshold | Deviation of the optimiser (item 5) | The formulas give the p-values of DESeq2 and limma exactly from their own estimates. 120 designs with θ = 0.7: median difference of a p-value from DESeq2 at most 1.1e-4, above 0.05 for 9 of 46316; moderated test within 1e-9 of limma `treat` | accepted | `diff_threshold_oracle.R` |
| 16 | Observation weights | Deviation of the optimiser (item 5) | 120 designs with random weights, a tenth of them below 0.01, 11541 genes: median difference of a p-value from DESeq2 1.4e-4, above 0.05 for 13. The gene-wise likelihood is higher here by more than 1e-3 for 195 of 9661 genes and lower for 3, in which two of three groups have no reads (DESeq2 takes the upper bound). Given the gene-wise dispersions found here DESeq2 agrees within 0.003 for every gene of the designs with more than 3 residual degrees of freedom, within 0.039 for six of them with genes as in item 18, which inform the trend and prior only here, and within 0.052 for fewer degrees of freedom (item 4) | accepted | `diff_weights_oracle.R` |
| 17 | Observation weights, mean of a gene | Deviation | Uses the weights divided by their largest, so only their ratios matter. `baseMean` of DESeq2 uses them as given; equal when the largest weight of every gene is 1 | accepted | `diff_weights_oracle.R` |
| 18 | A level whose counts all have weights ≤ 0.01 | Deviation | DESeq2 gives no result if it is a reference level (21 of 21 genes) and an estimate otherwise (41 of 41). Here always the estimate, with its large standard error; no result only for weights of 0 | accepted | `diff_weights_oracle.R` |
| 19 | Outliers and weights | Deviation | Three replicates with a weight above 0.01 are needed. DESeq2 counts all replicates, so that a count which alone determines its group (leverage near 1) gets an arbitrarily large Cook's distance: 20 of 11620 genes lose their p-value there | accepted | `diff_weights_oracle.R` |
| 20 | `results(contrast = )` of DESeq2 with weights | Error of the reference program | After every gene without a result the standard error of a contrast is computed with the weights of another gene. Such genes are left out of the comparison | accepted | `diff_weights_oracle.R` |
| 21 | Shrinkage of contrasts | Deviation of the optimiser (item 5) | 100 designs, 9700 genes, median and 99 % quantile of the difference (log2): normal prior 3.1e-5 and 4.0e-3, for one level against the mean of two others 2.7e-5 and 3.4e-3; Cauchy prior against apeglm after a change of the reference 2.4e-4 and 9.5e-3 | accepted | `diff_weights_oracle.R` |
| 22 | Cauchy prior and the reference level | Consequence of the prior | `N(0, 15²)` refers to other quantities for another reference, which moves the mode by less than 1 % of its deviation (data set of the tests); as in apeglm | accepted | `TranscriptomeAnalyzer_CountWeights_Tests` |
| 23 | `poscounts` and factors per gene | Deviation of the optimiser (item 5) | 120 designs, 11640 genes: size factors within 5e-13; median difference of a p-value 1.4e-4 and 4.6e-5, 99 % within 7.3e-3 and 1.4e-2 | accepted | `diff_weights_oracle.R` |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty gene enumerable / null | Empty result | No genes to test |
| Identical groups | log2FC = 0, p = 1, not significant | ratio = 1, t = 0 (INV-02) |
| Group with <2 replicates | p = 1, not significant | variance undefined (Welch precondition) |
| Zero mean expression | finite log2FC via pseudocount | regularized ratio |
| Strong p but |log2FC| below threshold | not significant | two-criterion gate (INV-05) |

### 6.2 Limitations

The t-tests assume approximately normal replicate values; with very few replicates the Welch test has low power and the moderated test is preferable. The t-tests compare two groups without covariates or batch effects; `FitCountModel` takes any design. Its outlier detection needs equal rows of the design, so it does not work with a continuous covariate. The count model needs enough genes (hundreds) for a stable dispersion trend and prior. Pseudocount choice affects only near-zero-mean genes. Pre-ranked GSEA permutes genes and therefore ignores the correlation between genes. Clustering keeps the full distance matrix (O(g²) memory).

## 7. Examples and Related Material

### 7.1 Worked Example

**Numerical walk-through:** control = {1,2,3}, treatment = {7,8,9}.
means 2 and 8; sample variances 1 and 1; se = √(1/3+1/3) = 0.8164966; t = (8−2)/0.8164966 = 7.3484692; Welch df ν = (2/3)²/(2·(1/3)²/2) = 4; two-sided p = `I_{4/(4+t²)}(2, ½)` = 0.0018262607 (cross-checked against SciPy `ttest_ind(equal_var=False)`). With three additional genes giving raw p-values (0.001, 0.4, 0.5, 0.9), BH adjustment yields (0.004, 0.66667, 0.66667, 0.9). [2][3][4]

**API usage example:**

```csharp
var genes = new (string, IReadOnlyList<double>, IReadOnlyList<double>)[]
{
    ("G1", new double[] {1,2,3}, new double[] {7,8,9}),
};
var results = TranscriptomeAnalyzer
    .FindDifferentiallyExpressed(genes, alpha: 0.05, log2FoldChangeThreshold: 1.0)
    .ToList();
// results[0].Log2FoldChange > 0  → "Upregulated" in condition 2
```

**Several groups and a batch:**

```csharp
var design = TranscriptomeAnalyzer.CountModelDesign.Create(
    TranscriptomeAnalyzer.CountModelVariable.Factor("batch", batches),
    TranscriptomeAnalyzer.CountModelVariable.Factor("condition", conditions, reference: "control"));
var model = TranscriptomeAnalyzer.FitCountModel(counts, design);
var treated = model.WaldTest(design.Contrast("condition", "high", "low"));
var stronglyChanged = model.WaldTest(design.Contrast("condition", "high", "low"), log2FoldChangeThreshold: 1,
    alternative: TranscriptomeAnalyzer.FoldChangeAlternative.GreaterAbsolute); // |log2 fold change| > 1 at the given FDR
var any = model.LikelihoodRatioTest(TranscriptomeAnalyzer.CountModelDesign.Create(
    TranscriptomeAnalyzer.CountModelVariable.Factor("batch", batches)));
var ranked = model.ShrinkFoldChanges("condition_high_vs_control");
var rankedContrast = model.ShrinkFoldChanges(design.Contrast("condition", "high", "low"));
var sparse = TranscriptomeAnalyzer.FitCountModel(counts, design,
    normalization: TranscriptomeAnalyzer.CountNormalization.PositiveCounts, observationWeights: weights); // genes × samples
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [TranscriptomeAnalyzer_DifferentialExpression_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_DifferentialExpression_Tests.cs) — covers `INV-01`–`INV-05`
- Tests: [TranscriptomeAnalyzer_ExpressionStatistics_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_ExpressionStatistics_Tests.cs), [TranscriptomeAnalyzer_CountModel_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_CountModel_Tests.cs), [TranscriptomeAnalyzer_CountDesigns_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_CountDesigns_Tests.cs), [TranscriptomeAnalyzer_CountWeights_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_CountWeights_Tests.cs)
- Reference values: `tools/review/oracles/B19/diff_stats_oracle.R`, `diff_count_model_oracle.py`, `diff_deseq2_oracle.R`, `diff_trend_oracle.R`, `diff_design_oracle.py`, `diff_design_oracle.R`, `diff_near_poisson_oracle.R`, `diff_threshold_oracle.R`, `diff_apeglm_oracle.R`, `diff_weights_oracle.R`, `diff_gsea_oracle.py`
- Evidence: [TRANS-DIFF-001-Evidence.md](../../../docs/Evidence/TRANS-DIFF-001-Evidence.md)
- Related algorithms: [Expression_Quantification](./Expression_Quantification.md)

## 8. References

1. Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. https://pmc.ncbi.nlm.nih.gov/articles/PMC4302049/
2. Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society Series B 57(1):289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x (procedure via https://en.wikipedia.org/wiki/False_discovery_rate ; algorithm via R p.adjust https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)
3. Welch BL. 1947. The generalization of "Student's" problem when several different population variances are involved. Biometrika 34(1–2):28–35. https://en.wikipedia.org/wiki/Welch%27s_t-test
4. Student's t-distribution — cumulative distribution function via regularized incomplete beta function. https://en.wikipedia.org/wiki/Student%27s_t-distribution
5. Science Park Study Group. Introduction to RNA-seq — 06 Differential expression analysis. https://scienceparkstudygroup.github.io/rna-seq-lesson/06-differential-analysis/index.html
6. Smyth GK. 2004. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol 3:3. https://gksmyth.github.io/pubs/ebayes.pdf
7. Boyle EI et al. 2004. GO::TermFinder. Bioinformatics 20:3710–3715. https://doi.org/10.1093/bioinformatics/bth456
8. Subramanian A et al. 2005. Gene set enrichment analysis. PNAS 102:15545–15550. https://doi.org/10.1073/pnas.0506580102
9. Phipson B, Smyth GK. 2010. Permutation P-values should never be zero. Stat Appl Genet Mol Biol 9:39. https://doi.org/10.2202/1544-6115.1585
10. Eisen MB et al. 1998. Cluster analysis and display of genome-wide expression patterns. PNAS 95:14863–14868. https://doi.org/10.1073/pnas.95.25.14863
11. Graubert A et al. 2021. RNA-SeQC 2. Bioinformatics 37:3048–3050. https://github.com/getzlab/rnaseqc/blob/master/Metrics.md
12. Seurat, `FoldChange` (`pseudocount.use = 1`). https://satijalab.org/seurat/reference/foldchange
13. Law CW, Chen Y, Shi W, Smyth GK. 2014. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biology 15:R29. https://doi.org/10.1186/gb-2014-15-2-r29
14. Hastie T, Tibshirani R, Friedman J. 2009. The Elements of Statistical Learning, 2nd ed., section 5.2.1. Springer.
15. Loader C. 1999. Local Regression and Likelihood. Springer. Cleveland WS. 1979. Robust locally weighted regression and smoothing scatterplots. J Am Stat Assoc 74:829–836.
16. Zhu A, Ibrahim JG, Love MI. 2019. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics 35:2084–2092. https://doi.org/10.1093/bioinformatics/bty895 (preprint read: https://www.biorxiv.org/content/10.1101/303255v1.full; equation for A as in PyDESeq2 0.7.0)
17. McCarthy DJ, Smyth GK. 2009. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics 25:765–771. https://pmc.ncbi.nlm.nih.gov/articles/PMC2654802/
18. Van den Berge K et al. 2018. Observation weights unlock bulk RNA-seq tools for zero inflation and single-cell applications. Genome Biology 19:24. https://doi.org/10.1186/s13059-018-1406-4 (use of the weights: output of DESeq2 1.42.0)
