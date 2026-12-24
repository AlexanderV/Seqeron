# Tumor Gene Expression Outlier and Signature Score

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-EXPR-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Implemented |
| Last Reviewed | 2026-12-23 |

## 1. Overview

This unit provides the oncology-specific layer of tumor gene-expression analysis: given a sample's per-gene expression and caller-supplied reference cohorts, it computes the expression **z-score** of each gene and flags **over-/under-expression outliers**, and it combines per-gene z-scores into a **gene-signature (combined z-score) activity** for a caller-defined signature. It is specification-driven (exact arithmetic, not heuristic): the z-score and the combined z-score follow the cBioPortal mRNA normalization spec [1][2] and the Lee et al. (2008) pathway-activity definition [4]. For whole cohorts it also provides the two cBioPortal z-score programs, the cancer outlier statistics COPA, outlier sum, ORT and MOST [6]-[9], and the signature scores combined z-score, CORG, ssGSEA and singscore [4][5][10][11]. TPM/FPKM quantification and differential expression already live in `TranscriptomeAnalyzer`; this layer assumes expression values are already on a normalization scale on which a z-score is meaningful.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Cancer genes are frequently dysregulated only in a subset of tumors. A standard way to detect such single-sample over-/under-expression is to standardize a gene's expression against a reference distribution and flag large deviations [1][3]. Multi-gene signatures (e.g. prognostic or pathway panels) summarize coordinated expression of a defined gene set into one activity score [4].

### 2.2 Core Model

**Per-gene z-score** [1][2]:

```
z = (r − μ) / σ
```

where `r` is the sample expression value, and `μ`, `σ` are the mean and standard deviation of the gene's reference cohort. The reference implementation `NormalizeExpressionLevels.java` computes `σ` as the **sample** standard deviation with divisor (n − 1) [2]:

```
μ = (Σ rᵢ) / n
σ = sqrt( Σ(rᵢ − μ)² / (n − 1) )
```

**Outlier rule** [3]: a gene is an outlier iff `z > +t` (overexpressed) or `z < −t` (underexpressed); the default `t = 2`. The comparison is strict — `|z| = t` is not an outlier.

**Combined z-score (signature / pathway activity)** [4]: for a signature with k member genes whose per-gene z-scores are z₁…z_k,

```
a = (Σᵢ zᵢ) / √k
```

The √k denominator (rather than k) stabilizes the variance of the mean [4][5].

**Cohort z-scores (cBioPortal)** [1][2][12]. Two programs, with different divisors:

| Method | Reference samples | Divisor of σ² | NA for the whole gene |
|--------|-------------------|---------------|------------------------|
| `CalculateDiploidExpressionZScores` | discrete copy number 0 | n − 1 | fewer than 10 (configurable, ≥ 3) diploid values, or σ = 0 |
| `CalculateAllSampleExpressionZScores` | all samples; option: only values > 0 | n | fewer than 2 values, or σ = 0 |

Missing values are left out of μ and σ. The all-sample program can first replace r by log2(max(r, 0) + 1).

**Cancer outlier statistics.** x are the normal values and y the cancer values of one gene; med and MAD (with factor 1.4826) are over both groups; quantiles are R type 7.

| Statistic | Definition | Source |
|-----------|------------|--------|
| COPA | q_r of (y − med)/MAD, r = 0.75, 0.90 or 0.95 | [6], stated in [7][8] |
| OS | Σ of standardised y above q75 + IQR of all standardised values; under: below q25 − IQR; two-sided: the larger magnitude | [7] Eq. 2.2-2.4 |
| ORT | Σ (y − med(x)) over y above q75(x) + IQR(x), divided by median{abs(x − med(x)), abs(y − med(y))} | [8] Eq. 2.8-2.9, section 5 |
| MOST | max over k of ((Σ of the k largest (y − med(x)))/(1.4826 · the ORT denominator) − μ_k)/σ_k | [9] Eq. 7-8 |

μ_k and σ_k are the mean and deviation of the sum of the k largest of m standard normal values. Given the (k+1)-th largest value t, the k largest are independent normals truncated to (t, ∞), so both moments are one-dimensional integrals over the density of t.

**Permutation significance of COPA, OS, ORT and MOST** [7][9][14][15]. The statistic s of every gene is recomputed for B permutations of the classes, giving null values s₀. The gene-specific p-value is the fraction of the gene's own null values ≥ s, the pooled p-value the fraction of the null values of all m genes ≥ s; neither is reported below one over the number of null values. The FDR at the threshold s is the mean number of genes per permutation with s₀ ≥ s divided by the number of genes with an observed value ≥ s (SAM), made monotone; this equals the Benjamini-Hochberg adjustment of the pooled p-values. The proportion of unchanged genes is taken as 1 (conservative).

**Mutually exclusive outlier pairs** [13]. Two genes that fuse with the same partner in different tumours have outliers in different samples. Every gene is centred and scaled as for COPA over all samples. Genes with outliers (scaled value > 5) in normal samples are removed, then genes whose number of outlying cancer samples is below a quantile (0.95) of these numbers. Of the remaining pairs, those with at most `MaximumOverlap` (0) shared outlying samples are ordered by their total number of outliers, then by the sum of q75(cancer) − q75(normal). Their significance is judged by permuting the classes and counting again: with T_b the number of pairs with at least o outliers in permutation b, p = mean(T_b ≥ g) and FDR = mean(T_b)/g for g pairs.

**Condition-responsive genes (CORG)** [4]. Pathway genes are ranked by their pooled two-sample t (ascending if the mean t is negative, else descending). Starting with the first gene, the next one is added as long as the t of the combined z-score improves.

**ssGSEA** [10][5]. With ranks r (1 = lowest), a gene set G of k genes among n and L(g) = number of list positions from gene g to the end of the descending list: ES = Σ_G r^α·L / Σ_G r^α − Σ_notG L / (n − k), α = 0.25; optionally divided by the range of all scores.

**singscore** [11]. Mean rank of the set, scaled between its smallest (k + 1)/2 and largest (2n − k + 1)/2 value; for a down set 1 − score; both are centred by −0.5 and added. For a set of unknown direction the ranks are replaced by their distance from the rounded-up median rank, and the bounds are (⌊k/2⌋ + 1)/2 and (2⌈n/2⌉ − ⌊k/2⌋ + 1)/2.

Permutation test of a singscore [11]: the sample is scored with B random signatures of the same size; p = max(1, number with a higher score)/B, one-sided.

**Aberrant expression from read counts (OUTRIDER)** [16]. The count k of gene j in sample i follows a negative binomial distribution with mean μ = a_j·c_ij and variance μ + μ²/θ_j, θ in [0.01, 1000].

- c is the expected (controlled) count. Without control for confounders it is the size factor of the sample (median of ratios) times the mean of the gene.
- a_j and θ_j are maximum likelihood estimates (Eq. 12).
- Two-sided p = 2·min(½, P(K ≤ k), P(K ≥ k)) (Eq. 9), adjusted by Benjamini-Yekutieli over the genes of each sample.
- Z-scores standardise log2((k + 1)/(c + 1)) over the samples of the gene, with divisor n − 1 (Eq. 10).
- Excluded samples take no part in the fit but are tested.

Control for confounders (`ConfounderControl`), with the encoding dimension q given by the caller (see below for how to choose it):

- **Autoencoder** (the method of the paper): c = s·exp(x̃·We·Wd + b), x̃ the gene-centred ln((k + 1)/s) (Eq. 2-6), a = 1. We and Wd start as the first q principal component loadings, θ by the method of moments. Encoder, decoder with bias, and θ (Brent's method on [0.01, 1000]) are fitted in turn by negative binomial likelihood, at most 15 times, until no step changes the average loss by 1e-5.
- **Principal components**: c is the reconstruction from the first q components; a and θ are fitted per gene (Eq. 12).

The encoder and decoder steps use L-BFGS-B with the settings of R `optim` (`StatisticsHelper.MinimizeLbfgsb`: 5 corrections, relative reduction 1e7 times machine epsilon, at most 100 iterations). These settings are part of the method. The encoder has more weights than data; minimising each step to full accuracy (tried with Newton's method) gave 16 instead of 28 events in the 770 x 119 example table.

**The autoencoder result is reproducible only within limits.** Rounding errors are amplified from step to step. When only the samples of that table are reordered, the original package itself finds 18 to 25 of its 28 events (FDR ≤ 0.05) again, and this implementation finds 20 to 23 of them; neither finds others. Events close to the cutoff should be treated with care.

**Encoding dimension.** Two ways to choose q:

- `EstimateEncodingDimension`: the number of singular values above the optimal hard threshold of Gavish and Donoho [18], ω(β)·median singular value, for the matrix of gene-wise z-scores of log2(k/s + 1); ω(β) = √(2(β + 1) + 8β/(β + 1 + √(β² + 14β + 1)))/√μ(β), β = smaller/larger matrix dimension, μ the median of the Marchenko-Pastur distribution. At least 2. This is the default of the package (since 1.26.2).
- `SearchEncodingDimension`: the method of the paper. 1 % of the counts are replaced by outliers k = round(s·2^(u ± z·σ)) with u = log2(k/s + 1), σ its standard deviation over the samples and z log-normal (median 3, geometric standard deviation 1.6). The model is fitted for every candidate q (default 2, 4, ... 100), and the q with the largest area under the precision-recall curve of the p-values is taken.

**Before and after the test.**

- `SelectExpressedGenes`: genes with FPKM > 1 in at least 5 % of the samples (paper), as in the package: the 95 % quantile of the FPKM values exceeds 1. FPKM uses the size factor of the sample times the geometric mean of the read totals (DESeq2, robust).
- `AdjustWithinGenesOfInterest`: Benjamini-Yekutieli within a set of genes given for each sample.
- `FindAberrantEvents`: events with FDR ≤ 0.05 (and |z| above an optional cutoff).

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Reference cohort approximates the gene's expression distribution | z-scores miscalibrated; outlier calls biased if the cohort is unrepresentative [3] |
| ASM-02 | Inputs are on a scale where a z-score is meaningful (e.g. log-TPM, microarray intensity) | z is computed regardless, but interpretation as "standard deviations from mean" is weakened |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | z = 0 when value = cohort mean | z = (μ − μ)/σ = 0 [1] |
| INV-02 | z is monotone increasing in the value for a fixed cohort | z is linear in `r`, σ > 0 [1] |
| INV-03 | z(2μ − r) = −z(r) (reflection about the mean negates z) | linearity of z [1] |
| INV-04 | Outlier iff z > +t (Over) or z < −t (Under), strict | cBioPortal FAQ ">2 or <-2" [3] |
| INV-05 | Signature score of k equal z-scores all = c is c·√k | a = (k·c)/√k = c√k [4] |
| INV-06 | Signature score with k = 1 equals the single z-score | a = z/√1 = z [4] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| value | double | required | Sample expression value `r` | on a normalization scale |
| referenceCohort | IReadOnlyList\<double\> | required | Reference values for the gene; NaN = missing, skipped | n ≥ 2; non-zero spread |
| sampleExpression | IReadOnlyDictionary\<string,double\> | required | Per-gene sample values | non-null |
| referenceCohorts | IReadOnlyDictionary\<string,IReadOnlyList\<double\>\> | required | Per-gene reference cohorts | must contain every sampled gene |
| threshold | double | 2.0 | Absolute z-score outlier cutoff | > 0 |
| memberZScores | IReadOnlyList\<double\> | required | Per-gene z-scores of a signature | k ≥ 1 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (z-score) | double | z = (value − μ)/σ |
| ExpressionOutlier.Gene | string | Outlier gene id |
| ExpressionOutlier.ZScore | double | Its z-score |
| ExpressionOutlier.Direction | ExpressionDirection | Over (z > +t) or Under (z < −t) |
| (signature score) | double | a = (Σ z)/√k |

### 3.3 Preconditions and Validation

Null cohorts/dictionaries → `ArgumentNullException`. A cohort without a defined z-score (fewer than two present values, σ = 0, or an infinite value; NA in the reference program [2]) → `ArgumentException` from `CalculateExpressionZScore`; `IdentifyOutlierGenes` does not report that gene and goes on with the others; the cohort methods return NaN. Non-positive or NaN threshold → `ArgumentOutOfRangeException`. A sampled gene with no entry in the reference cohorts → `ArgumentException`. The outlier statistics skip NaN, reject infinite values and empty groups, and return NaN when their scale is 0. The matrix methods reject non-finite values, duplicate genes and rows of different length. Empty signature (k = 0) → `ArgumentException`. Identifiers are case-sensitive (dictionary keys). No alphabet/sequence input is involved.

## 4. Algorithm

### 4.1 High-Level Steps

1. **z-score:** compute cohort mean μ and sample SD σ (divisor n − 1); return (value − μ)/σ.
2. **Outliers:** for each sampled gene, look up its reference cohort, compute z, and emit it as Over if z > +t or Under if z < −t.
3. **Signature score:** sum the member-gene z-scores and divide by √k.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Quantity | Value | Source |
|----------|-------|--------|
| SD divisor, single value and diploid cohort | n − 1 (sample SD) | NormalizeExpressionLevels.java `std()` [2] |
| SD divisor, all-sample cohort | n (population SD) | NormalizeExpressionLevels_allsampleref.py `calculate_std` [12] |
| Minimum diploid samples | 10, at least 3 | NormalizeExpressionLevels.java [2] |
| Default outlier threshold | 2.0, strict | cBioPortal FAQ [3] |
| Signature denominator | √k | Lee et al. (2008) [4] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CalculateExpressionZScore | O(n) | O(1) | n = cohort size; two passes (mean, SD) |
| IdentifyOutlierGenes | O(g·n) | O(g) | g = sampled genes, n = cohort size |
| CalculateSignatureScore | O(k) | O(1) | k = signature size |
| COPA, OS, ORT | O(n log n) | O(n) | sorting |
| MOST | O(n log n + 769·m) | O(n) | m = cancer samples; 769 integration points per k |
| Permutation significance | O(g·B) times the statistic + O(gB log gB) | O(g·B) | g genes, B permutations; the MOST moments are computed once |
| Outlier pairs | O(g·n log n + g′²·n/64), times B for the permutations | O(g·n + g′²) | g′ = genes left by the filter |
| OUTRIDER test | O(g·n) times the evaluations of the likelihood (about 60 values of θ) | O(g·n) | genes in parallel |
| OUTRIDER autoencoder | O(g·n·q) per evaluation of the encoder loss, up to about 100 per iteration | O(g·(n + q)) | 770 genes x 119 samples, q = 10: 3 s |
| ssGSEA, singscore | O(n log n) per sample | O(n) | n = genes |
| singscore permutation test | O(n log n + B·k log k) per sample | O(n + B·k) | k = signature genes; the sample is ranked once |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Signatures.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (first three) and [OncologyAnalyzer.ExpressionOutliers.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ExpressionOutliers.cs)

- `OncologyAnalyzer.CalculateExpressionZScore(double, IReadOnlyList<double>)`: per-gene z-score.
- `OncologyAnalyzer.IdentifyOutlierGenes(IReadOnlyDictionary<string,double>, IReadOnlyDictionary<string,IReadOnlyList<double>>, double)`: outlier detection.
- `OncologyAnalyzer.CalculateSignatureScore(IReadOnlyList<double>)`: combined z-score signature activity.
- `OncologyAnalyzer.CalculateDiploidExpressionZScores`, `CalculateAllSampleExpressionZScores`: cBioPortal cohort z-scores.
- `OncologyAnalyzer.CalculateCopaScore`, `CalculateOutlierSum`, `CalculateTwoSidedOutlierSum`, `CalculateOutlierRobustT`, `CalculateMaximumOrderedSubsetT`: outlier statistics of one gene.
- `OncologyAnalyzer.CalculateOutlierSignificance`: outlier statistic of every gene with permutation p-values and FDR.
- `OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs`, `AssessMutuallyExclusiveOutlierPairs`, `CreateClassPermutations` ([OncologyAnalyzer.ExpressionOutlierSignificance.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ExpressionOutlierSignificance.cs)): gene pairs and their significance.
- `OncologyAnalyzer.DetectAberrantExpression` ([OncologyAnalyzer.AberrantExpression.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.AberrantExpression.cs), [OncologyAnalyzer.AberrantExpression.Autoencoder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.AberrantExpression.Autoencoder.cs)): expression outliers of single samples from read counts.
- `OncologyAnalyzer.EstimateEncodingDimension`, `SearchEncodingDimension` ([OncologyAnalyzer.AberrantExpression.EncodingDimension.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.AberrantExpression.EncodingDimension.cs)): encoding dimension of the autoencoder.
- `OncologyAnalyzer.SelectExpressedGenes`, `AdjustWithinGenesOfInterest`, `FindAberrantEvents` ([OncologyAnalyzer.AberrantExpression.Results.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.AberrantExpression.Results.cs)): steps before and after the test.
- `OncologyAnalyzer.CalculateCombinedZScores`, `IdentifyConditionResponsiveGenes`, `CalculateSsGseaScores`, `CalculateSingscore`: signature scores.
- `OncologyAnalyzer.TestSingscore`, `CreateRandomSignatures` ([OncologyAnalyzer.SingscoreSignificance.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SingscoreSignificance.cs)): permutation test of a singscore.

### 5.2 Current Behavior

Reference cohorts and the signature gene set are caller-supplied; the unit does not bundle any cohort or signature. Outliers are returned in the iteration order of the sample dictionary. No search/matching is performed, so the repository suffix tree is **not applicable** to this unit.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- z = (r − μ)/σ with σ the sample SD (divisor n − 1) [1][2].
- Strict outlier rule z > +t / z < −t, default t = 2 [3].
- Combined z-score a = (Σ z)/√k [4].
- Missing reference values skipped; no z-score for a gene with σ = 0 or too few values, without affecting other genes [2].
- Both cBioPortal cohort programs [2][12]; COPA, OS, ORT, MOST [6]-[9]; CORG [4]; GSVA combined z-score and ssGSEA [5][10]; singscore with up, down, undirected and stable-gene forms and its permutation test [11].
- OUTRIDER: test, autoencoder and principal component control, choice of the encoding dimension, filter for expressed genes, FDR within genes of interest, list of events [16].

**Intentionally simplified:**

- (none)

**Not implemented:**

- (none)

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Caller supplies reference/signature | Assumption | scope of inputs | accepted | ASM-01 |
| 2 | Input on z-meaningful scale | Assumption | interpretation | accepted | ASM-02 |
| 3 | Constant gene after `log2Transform` | Deviation | NaN instead of ±1.0 | accepted | rounding leaves σ ≈ 1e-16 in the Python program, which then prints 1.0; its documentation says NA when σ = 0 |
| 4 | Zero MAD in COPA and OS | Deviation | NaN by default | accepted | `zeroMadReplacement` = 0.001 gives the value of the `copa` package; the pair search always uses it, as the package does |
| 5 | t in CORG | Choice | pooled variance | accepted | the paper cites Fisher 1925 without a formula |
| 6 | Program output rounded to 4 decimals | Deviation | full precision returned | accepted | output format only |
| 8 | Null values equal to the observed one | Deviation | count as at least as extreme | accepted | definition of the papers and of `qvalue::empPvals`; the code of its pooled branch counts them as smaller, which matters for OS and ORT (many zeros) |
| 9 | θ without control for confounders, or after PCA | Deviation | limited to 1000 | accepted | the interval is that of the paper; the package has no upper limit in this step, so genes with (almost) Poisson counts get p-values that differ (largest difference 0.024 in 770 genes x 119 samples) |
| 11 | First bias of the autoencoder | Deviation | mean of ln(k + 1), as in the package; the paper writes ln((k + 1)/s) | accepted | the first decoder step fits the bias |
| 12 | μ(β) for the hard threshold | Deviation | exact to about 1e-12 | accepted | the package bisects to 0.001; ω differs by up to 5e-4 |
| 13 | Centre and bounds of an undirected singscore set | Deviation from the paper | ranks 19 and 20 of 20: 0.833 instead of 0.944 | accepted | the paper prints the centre ⌈n/2⌉ and bounds with ⌈k/2⌉ and n; the package of its authors has the rounded-up median rank, ⌊k/2⌋ and 2⌈n/2⌉; the package is followed and was the oracle |
| 15 | Null of an undirected singscore | Deviation from the package | the random signatures are scored as undirected sets too | accepted | `generateNull` takes `knownDirection` but does not use it: an undirected score is then compared with centred, directed scores. Its help text asks for the same setting "to generate a proper null distribution" |
| 16 | Singscores that differ by rounding only | Deviation | equal within 1e-12, so not higher | accepted | the package counts a random set with the same score as higher when the sum is rounded differently (stable genes only) |
| 17 | Random signatures | Choice | `set.seed` + `sample` of R; the caller can pass other sets | accepted | the package draws them on the random number streams of BiocParallel |
| 14 | Normalised ssGSEA | Choice | division by the range over all sets and samples | accepted | GSVA; the paper normalises over all samples without a formula |
| 10 | Upper tail of the negative binomial | Deviation | exact below 1e-16 | accepted | the package forms it as 1 − P(K ≤ k) + P(K = k) |
| 7 | One gene, or one pair, left by the pair search | Deviation | empty list, or the pair | accepted | `copa()` stops with an indexing error |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| value = cohort mean | z = 0 | INV-01 |
| z = ±threshold exactly | NOT an outlier | strict rule [3] |
| zero-spread cohort, or fewer than 2 present values | `CalculateExpressionZScore`: ArgumentException; `IdentifyOutlierGenes`: not an outlier; cohort methods: NaN | reference program writes NA [2] |
| missing (NaN) cohort value | skipped | [2][12] |
| signature k = 1 | a = z₁ | INV-06 |
| empty signature | ArgumentException | a undefined [4] |

### 6.2 Limitations

The z-score is only as good as the supplied reference cohort; with tumor-only cohorts the ±2 default "oftentimes [is] not meaningful" [3]. Batch effects are not corrected. The outlier statistics alone are rankings; use `CalculateOutlierSignificance` for p-values. With few samples there are few distinct permutations, which limits the smallest gene-specific p-value. The singscore test compares with random genes, not with other samples: a set of highly expressed genes (e.g. ribosomal) gets a small p-value in any sample [11].

## 7. Examples and Related Material

### 7.1 Worked Example

**Numerical walk-through:** cohort {2, 2, 4, 6, 6}: μ = 4; Σ(rᵢ−μ)² = 4+4+0+4+4 = 16; sample variance = 16/(5−1) = 4; σ = 2. For value 10: z = (10−4)/2 = **3.0** (Over). For value −1: z = −2.5 (Under). For value 8: z = 2.0 (boundary → not an outlier). Signature z = {3, 1, −1, 1}: a = (3+1−1+1)/√4 = 4/2 = **2.0** [1][4].

**API usage example:**

```csharp
double z = OncologyAnalyzer.CalculateExpressionZScore(10.0, new[] { 2.0, 2.0, 4.0, 6.0, 6.0 }); // 3.0
var outliers = OncologyAnalyzer.IdentifyOutlierGenes(sample, cohorts); // genes with |z| > 2
double activity = OncologyAnalyzer.CalculateSignatureScore(new[] { 3.0, 1.0, -1.0, 1.0 }); // 2.0
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_IdentifyOutlierGenes_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_IdentifyOutlierGenes_Tests.cs) — covers INV-01..INV-06
- Tests: [OncologyAnalyzer_ExpressionOutlierStatistics_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ExpressionOutlierStatistics_Tests.cs) — cohort z-scores, outlier statistics, signature scores
- Tests: [OncologyAnalyzer_ExpressionOutlierSignificance_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ExpressionOutlierSignificance_Tests.cs) — outlier pairs, zero MAD, permutation significance
- Tests: [OncologyAnalyzer_DetectAberrantExpression_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectAberrantExpression_Tests.cs) — expression outliers from read counts
- Tests: [OncologyAnalyzer_EncodingDimension_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_EncodingDimension_Tests.cs) — encoding dimension
- Tests: [OncologyAnalyzer_AberrantExpressionResults_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_AberrantExpressionResults_Tests.cs) — filter, genes of interest, events
- Tests: [OncologyAnalyzer_SingscoreSignificance_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SingscoreSignificance_Tests.cs) — permutation test of a singscore
- Oracles: `tools/review/oracles/B25/expr_outlier_oracle.R`, `expr_singscore_permutation_oracle.R`, `copa_pairs_oracle.R`, `outlier_permutation_oracle.R`, `outrider_oracle.R`, `outrider_dimension_oracle.R`, `outrider_results_oracle.R`
- Evidence: [ONCO-EXPR-001-Evidence.md](../../../docs/Evidence/ONCO-EXPR-001-Evidence.md)
- Related algorithms: [Tumor_Heterogeneity_Analysis](./Tumor_Heterogeneity_Analysis.md)

## 8. References

1. cBioPortal. 2024. mRNA Expression Z-Scores normalization specification. https://docs.cbioportal.org/z-score-normalization-script/
2. cBioPortal core. NormalizeExpressionLevels.java (reference implementation; `std()` divisor n−1; σ=0 gives NA). https://github.com/cBioPortal/cbioportal-core/blob/master/src/main/java/org/mskcc/cbio/portal/scripts/NormalizeExpressionLevels.java
3. cBioPortal. FAQ — default mRNA z-score threshold ±2 (strict >2 / <−2). https://docs.cbioportal.org/user-guide/faq/
4. Lee E, Chuang H-Y, Kim J-W, Ideker T, Lee D. 2008. Inferring Pathway Activity toward Precise Disease Classification. PLoS Comput Biol 4(11):e1000217. https://doi.org/10.1371/journal.pcbi.1000217
5. Hänzelmann S, Castelo R, Guinney J. 2013. GSVA: gene set variation analysis (combined z-score method, Lee et al. 2008). https://bioconductor.org/packages/devel/bioc/vignettes/GSVA/inst/doc/GSVA.html
6. Tomlins SA, et al. 2005. Recurrent fusion of TMPRSS2 and ETS transcription factor genes in prostate cancer. Science 310:644-648 (COPA; definition read in [7] and [8]).
7. Tibshirani R, Hastie T. 2007. Outlier sums for differential gene expression analysis. Biostatistics 8:2-8. https://doi.org/10.1093/biostatistics/kxl005
8. Wu B. 2007. Cancer outlier differential gene expression detection. Biostatistics 8:566-575.
9. Lian H. 2008. MOST: detecting cancer differential gene expression. Biostatistics 9:411-418. https://arxiv.org/abs/0709.1307
10. Barbie DA, et al. 2009. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature 462:108-112 (ssGSEA; full text PMC2783335; implemented from GSVA `R/ssgsea.R`).
11. Foroutan M, et al. 2018. Single sample scoring of molecular phenotypes. BMC Bioinformatics 19:404; Bhuva DD, et al. 2020 (stable genes). Implemented from Bioconductor singscore `R/rankAndScoring.R`, `R/permuTest.R`.
12. cBioPortal. NormalizeExpressionLevels_allsampleref.py. https://github.com/cBioPortal/datahub-study-curation-tools/tree/master/zscores/zscores_relative_allsamples
13. MacDonald JW, Ghosh D. 2006. COPA: cancer outlier profile analysis. Bioinformatics 22:2950-2951. Implemented from Bioconductor `copa` 1.82.0 `R/copa.R` (Artistic-2.0); the paper itself was not opened.
14. Tusher VG, Tibshirani R, Chu G. 2001. Significance analysis of microarrays applied to the ionizing radiation response. PNAS 98:5116-5121. https://pmc.ncbi.nlm.nih.gov/articles/PMC33173/
15. Storey JD, Tibshirani R. 2003. Statistical significance for genomewide studies. PNAS 100:9440-9445 (remark C). https://pmc.ncbi.nlm.nih.gov/articles/PMC170937/
16. Brechtmann F, Mertes C, Matusevičiūtė A, Yépez VA, Avsec Ž, Herzog M, Bader DM, Prokisch H, Gagneur J. 2018. OUTRIDER: a statistical method for detecting aberrantly expressed genes in RNA sequencing data. Am J Hum Genet 103:907-917. https://pmc.ncbi.nlm.nih.gov/articles/PMC6288422/. The Bioconductor package OUTRIDER is licensed CC BY-NC 4.0; it was read and run for comparison, no code of it is included.
17. Byrd RH, Lu P, Nocedal J, Zhu C. 1995. A limited memory algorithm for bound constrained optimization. SIAM J Sci Comput 16:1190-1208 (not opened; the algorithm was read in the source of R 4.3, `src/appl/lbfgsb.c`, the original Fortran program translated to C).
18. Gavish M, Donoho DL. 2014. The optimal hard threshold for singular values is 4/√3. IEEE Trans Inf Theory 60:5040-5053. https://arxiv.org/abs/1305.5870
