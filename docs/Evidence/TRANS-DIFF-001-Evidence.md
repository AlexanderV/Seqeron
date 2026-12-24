# Evidence Artifact: TRANS-DIFF-001

**Test Unit ID:** TRANS-DIFF-001
**Algorithm:** Differential Expression (log2 fold change, Welch's t-test, Benjamini-Hochberg FDR)
**Date Collected:** 2026-06-13

---

## Online Sources

### Love, Huber & Anders (2014) — DESeq2 (Genome Biology, PMC4302049)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC4302049/
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed paper)
**Retrieved how:** WebFetch of the PMC article; prompt requested the verbatim definition of log2 fold change between two conditions, the sign convention, and the multiple-testing procedure used.

**Key Extracted Points:**

1. **LFC is the log2 ratio between treatment and control:** the GLM "fit returns coefficients indicating the overall expression strength of the gene and the log₂ fold change between treatment and control" (verbatim). The coefficient sign therefore points "treatment vs control".
2. **Reporting scale:** "the DESeq2 software reports estimated model coefficients and their estimated standard errors on the log₂ scale" (verbatim) — fold change is reported as log2.
3. **Multiple-testing correction:** "The Wald test P values ... are adjusted for multiple testing using the procedure of Benjamini and Hochberg" (verbatim) — establishes BH as the standard FDR procedure for RNA-seq DE.

### Science Park Study Group — "Differential expression analysis" RNA-seq lesson

**URL:** https://scienceparkstudygroup.github.io/rna-seq-lesson/06-differential-analysis/index.html
**Accessed:** 2026-06-13
**Authority rank:** 3 (curated teaching reference corroborating the primary fold-change definition and the two-criterion DE rule)
**Retrieved how:** WebFetch; prompt requested the fold-change definition, sign convention, and how a gene is declared DE using a fold-change threshold and an adjusted-p-value cutoff.

**Key Extracted Points:**

1. **Definition:** log2 fold change = `log₂(condition A / condition B)`; the numerator is the treatment condition (example given: `log2(Pseudomonas syringae DC3000 / mock)`).
2. **Sign convention:** "a log2 equal to 1 means that gene X has a higher expression (x2, two-fold)" in the treated state; positive = upregulated in the numerator (treatment), negative = downregulated.
3. **DE decision = two simultaneous criteria:** (1) an absolute log2 fold-change cutoff (commonly |1| or |2|) AND (2) an adjusted p-value below a selected alpha (typically 0.01 or 0.001). FDR adjustment is essential when running thousands of simultaneous tests.

### Welch's t-test (Wikipedia, citing Welch 1947)

**URL:** https://en.wikipedia.org/wiki/Welch%27s_t-test
**Accessed:** 2026-06-13
**Authority rank:** 4 (Wikipedia citing the primary B. L. Welch 1947 paper; formulas only)
**Retrieved how:** WebFetch; prompt requested the verbatim t-statistic, the Welch-Satterthwaite degrees-of-freedom formula, and the use of unbiased (N-1) sample variances.

**Key Extracted Points:**

1. **t-statistic (verbatim):** `t = (X̄₁ - X̄₂) / √(s²₁/N₁ + s²₂/N₂)`, where `sᵢ` is the corrected (N-1) sample standard deviation and `Nᵢ` the sample size of group i.
2. **Welch-Satterthwaite df (verbatim):** `ν ≈ (s²₁/N₁ + s²₂/N₂)² / [ s⁴₁/(N²₁(N₁-1)) + s⁴₂/(N²₂(N₂-1)) ]`, with `ν₁=N₁-1`, `ν₂=N₂-1`.
3. **No pooled variance:** the denominator "is not based on a pooled variance estimate", so it handles unequal variances/sizes.

### Student's t-distribution CDF via regularized incomplete beta (Wikipedia)

**URL:** https://en.wikipedia.org/wiki/Student%27s_t-distribution
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: see corrections below)
**Authority rank:** 4 (Wikipedia; standard special-function identity)
**Retrieved how:** WebFetch; prompt requested the t-distribution CDF and two-sided p-value in terms of the regularized incomplete beta function `I_x(a,b)`.

**Key Extracted Points:**

1. **CDF (verbatim):** for `t > 0`, `F(t) = 1 − ½·I_{x(t)}(ν/2, ½)` with `x(t) = ν/(t² + ν)`.
2. **Two-sided tail (derived — not verbatim on the current page, re-checked 2026-10-14; follows from point 1 as p = 2(1 − F(t))):** `A(t|ν) = 1 − I_{ν/(ν+t²)}(ν/2, ½)` is the probability the statistic falls within `[−t, t]`; therefore the two-sided p-value `P(|T| ≥ t) = I_{ν/(ν+t²)}(ν/2, ½)`.

### Benjamini & Hochberg (1995) procedure — Wikipedia "False discovery rate" + R `p.adjust`

**URL:** https://en.wikipedia.org/wiki/False_discovery_rate ; https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html
**Accessed:** 2026-06-13
**Authority rank:** 2–4 (official-spec-level reference implementation R/stats + Wikipedia citing the primary BH 1995 paper)
**Retrieved how:** WebFetch of the FDR article (procedure statement + citation) and the R `p.adjust` manual (BH reference); WebSearch (`R p.adjust BH source code cummin ...`) returned the verbatim R BH expression from R-help/biostars.

**Key Extracted Points:**

1. **BH step-up procedure (verbatim):** with p-values ordered ascending `P(1) ≤ … ≤ P(m)`, "find the largest k for which P(k) ≤ (k/m)α. Reject the null hypothesis ... for all H(i) for i = 1, …, k."
2. **Citation (verbatim):** "Benjamini Y, Hochberg Y (1995). 'Controlling the false discovery rate: a practical and powerful approach to multiple testing.' Journal of the Royal Statistical Society, Series B. 57(1): 289–300."
3. **R reference-implementation BH adjusted p-value (verbatim code):**
   ```r
   i <- lp:1L
   o <- order(p, decreasing = TRUE)
   ro <- order(o)
   pmin(1, cummin(n/i * p[o]))[ro]
   ```
   i.e. sort p descending, multiply each by `n/rank` (rank = m..1), take running minimum from largest to smallest p, clamp to 1, restore original order. R `p.adjust` cites Benjamini & Hochberg 1995 for `method="BH"`.

---

## Documented Corner Cases and Failure Modes

### From Science Park / DESeq2

1. **Two-criterion gate:** a gene is significant only when BOTH |log2FC| ≥ threshold AND adjusted p-value < alpha; failing either is "not significant".
2. **Many simultaneous tests:** raw p-values must be FDR-adjusted (BH); reporting raw p-values across thousands of genes inflates false positives.

### From Welch's t-test

1. **Fewer than 2 replicates per group:** sample variance (divide by N-1) is undefined for N<2; the t-statistic cannot be formed. Resolution adopted (see Assumptions): such a gene cannot be tested → p-value = 1 (not significant), matching the existing analyzer convention.
2. **Zero pooled standard error (se = 0):** both groups constant. If the two means are equal → no difference → p = 1; if means differ with zero variance → t = ∞ → p = 0. (Degenerate; documented convention.)

### From fold change

1. **Zero mean expression:** `log₂(mean2/mean1)` is undefined when a mean is 0. A pseudocount is added to both means before the ratio (standard practice) so the ratio is finite. Resolution adopted: pseudocount = 1 (see Assumptions).

---

## Test Datasets

### Dataset: log2 fold change two-condition derivation

**Source:** Definition `log₂(mean_treatment / mean_control)` (DESeq2 Love et al. 2014; Science Park RNA-seq lesson). Pseudocount c=1 added to each mean (degenerate-input convention).

| Gene | control means | treatment means | mean1 | mean2 | log2FC = log₂((mean2+1)/(mean1+1)) |
|------|---------------|-----------------|-------|-------|-----|
| UP   | 10,10,10 | 40,40,40 | 10 | 40 | log₂(41/11) = 1.8981204… |
| DOWN | 40,40,40 | 10,10,10 | 40 | 10 | log₂(11/41) = −1.8981204… |
| FLAT | 20,20,20 | 20,20,20 | 20 | 20 | log₂(21/21) = 0 |

Derivation: `log₂(41/11) = log₂(3.7272727…) = 1.8981204…`; the DOWN gene is the exact negative (sign convention: positive = up in treatment).

### Dataset: Welch's t-test statistic derivation

**Source:** Welch t-statistic `t = (X̄₂−X̄₁)/√(s²₁/N₁+s²₂/N₂)` (Welch 1947 via Wikipedia). Two-sided p = `I_{ν/(ν+t²)}(ν/2,½)` (Student t CDF identity).

| Quantity | control = {1,2,3}, treatment = {7,8,9} |
|----------|-----------------------------------------|
| X̄₁, X̄₂ | 2, 8 |
| s²₁, s²₂ | 1, 1 (each: Σ(x−x̄)²/(N−1) = 2/2 = 1) |
| se = √(1/3+1/3) | √(2/3) = 0.8164966 |
| t = (8−2)/0.8164966 | 7.348469 |
| Welch df ν = (1/3+1/3)² / (2·[1/(9·2)]) | (4/9)/(1/9) = 4 |
| two-sided p = I_{4/(4+t²)}(2, 0.5) | 0.0018262607 (cross-checked vs SciPy `ttest_ind(equal_var=False)`) |

The exact df here is ν=4 (equal variances and sizes). The two-sided p-value 0.0018262607 was cross-checked against the SciPy reference implementation `scipy.stats.ttest_ind([7,8,9],[1,2,3],equal_var=False)`, which returns t=7.3484692283 and p=0.0018262607. The MUST assertion checks the exact t and df, p to 1e-6, and that p < alpha.

### Dataset: Benjamini-Hochberg adjusted p-values (derived from the R reference algorithm)

**Source:** R `p.adjust(method="BH")` algorithm `pmin(1, cummin(n/i * p[o]))[ro]` (cites Benjamini & Hochberg 1995). m=4 raw p-values.

| rank i (ascending) | raw p(i) | n/i · p(i) = 4/i · p(i) | cumulative min (from largest rank down) → adjusted |
|---|---|---|---|
| 1 | 0.01 | 4/1·0.01 = 0.04 | 0.04 |
| 2 | 0.02 | 4/2·0.02 = 0.04 | 0.04 |
| 3 | 0.03 | 4/3·0.03 = 0.04 | 0.04 |
| 4 | 0.04 | 4/4·0.04 = 0.04 | 0.04 |

Derivation (R order: descending p, multiply by n/i for i=m..1, cummin, clamp): products are (0.04,0.04,0.04,0.04); running minimum keeps 0.04; all clamp < 1. Hence every adjusted p = 0.04. A second example with separated p-values: raw (0.001, 0.4, 0.5, 0.9) → products from largest down: 4/4·0.9=0.9, 4/3·0.5=0.6667, 4/2·0.4=0.8→cummin keeps 0.6667, 4/1·0.001=0.004; cummin sequence (0.9, 0.6667, 0.6667, 0.004) → restore ascending order → adjusted (0.004, 0.6667, 0.6667, 0.9). Monotone non-decreasing in p-order.

### Datasets: reference programs (2026-12-23)

Printed by the scripts in `tools/review/oracles/B19/`; the GPL programs were run, not read.

| Quantity | Input | Value | Program |
|----------|-------|-------|---------|
| Moderated t p-values | 6 genes, 3 vs 3 | 6.2519e-5, 0.265347, 0.321537, 8.2443e-6, 0.923173, 0.00149708; d₀ = 0.63976, s₀² = 0.00534869 | limma 3.58.1 |
| Moderated t, equal variances | 3 genes | 0.00325398, 0.245650, 0.553019; d₀ = ∞, s₀² = 1.006667 (mean variance) | limma 3.58.1 |
| Hypergeometric tail k/N/M/n | 5/100/20/10; 3/1000/5/5; 60/20000/200/500 | 0.025464546427; 5.99994091e-7; 6.6363938525e-48 | R `phyper` |
| Enrichment score, exact p, exact NES | 12 genes, set {0,1,3,6} | 0.8602941; 2/45; 1.5301248 | enumeration (gseapy: 0.860294; 0.0458; 1.5306) |
| Clustering, PCA, LOWESS | see script | partitions k = 1..5; scores, loadings, variances; 10 fitted values | R `hclust`, `prcomp`, `lowess` |
| Count model | 60 genes 3 vs 3; 40 genes 8 vs 7 | base mean, log2FC, SE, dispersion, p, adjusted p of every gene | PyDESeq2 0.7.0 |

Larger comparisons: 500 Welch tests (relative difference ≤ 2e-14), 2000 moderated tests (≤ 1e-13), 2905 random hypergeometric
tails (≤ 3e-13), 12 random clusterings of 28–141 genes (identical), 4 PCAs (≤ 2e-12), 4 LOWESS fits (≤ 2e-14), 120 simulated
count matrices of 40–60 genes (114 agree to 5e-5 in every p-value; in the other six the largest difference is 0.003 to 0.21, explained in the script) and 5 of 800–3000 genes
(largest difference of a p-value 1.5e-3, the same significant genes except for one).

---

## Assumptions

1. **ASSUMPTION: Fold-change pseudocount = 1.** `log₂(mean2/mean1)` is undefined when a mean is 0. No retrieved source mandates a specific pseudocount value for the simple ratio estimator; adding 1 to both means is the standard regularization and the value already used by the existing analyzer. It only affects genes with a near-zero mean and never changes the sign or the relative ordering of non-degenerate ratios. The unregularized definition `log₂(mean2/mean1)` (DESeq2/Science Park) is recovered exactly as means grow large.
2. **ASSUMPTION: Fewer than 2 replicates per group → p-value = 1.** Welch's t-statistic requires the unbiased sample variance (N−1 denominator), undefined for N<2. No source specifies behavior for a single replicate; emitting p=1 (gene not testable, treated as not significant) is the conservative convention and matches the existing analyzer. It never affects a properly replicated (N≥2) input.
3. **ASSUMPTION: se = 0 with equal means → p = 1; with unequal means → p = 0.** The t-statistic is 0/0 (p=1, no evidence of difference) or ±∞ (p=0, perfect separation with zero variance). This degenerate convention follows directly from the limit of the t-statistic and matches the existing analyzer.

---

## Recommendations for Test Coverage

1. **MUST Test:** `CalculateFoldChange` returns log₂((mean2+1)/(mean1+1)); UP gene = +1.8981204…, DOWN = −1.8981204… (exact negative), FLAT = 0 — Evidence: DESeq2 (Love 2014); Science Park lesson.
2. **MUST Test:** sign convention — positive log2FC ⇔ higher in treatment (condition 2) — Evidence: Science Park lesson.
3. **MUST Test:** `FindDifferentiallyExpressed` Welch t-statistic and df for {1,2,3} vs {7,8,9}: t = 7.348469, ν = 4, two-sided p < alpha — Evidence: Welch 1947; Student t CDF identity.
4. **MUST Test:** BH adjusted p-values reproduce the R `p.adjust` algorithm: raw (0.001,0.4,0.5,0.9) → adjusted (0.004,0.6667,0.6667,0.9), monotone non-decreasing — Evidence: R p.adjust / Benjamini-Hochberg 1995.
5. **MUST Test:** DE decision requires BOTH |log2FC| ≥ threshold AND adjusted p < alpha (a gene failing either is not significant) — Evidence: Science Park lesson; DESeq2.
6. **SHOULD Test:** empty input → empty output; identical groups → log2FC 0, p = 1, not significant.
7. **SHOULD Test:** group with <2 replicates → p = 1, not significant (failure mode).
8. **COULD Test:** adjusted p-value is always ≥ raw p-value and ≤ 1 (BH invariant).

---

## References

1. Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. https://pmc.ncbi.nlm.nih.gov/articles/PMC4302049/
2. Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society Series B 57(1):289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x (procedure/citation retrieved via https://en.wikipedia.org/wiki/False_discovery_rate and R p.adjust manual https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)
3. Welch BL. 1947. The generalization of "Student's" problem when several different population variances are involved. Biometrika 34(1–2):28–35. (formulas via) https://en.wikipedia.org/wiki/Welch%27s_t-test
4. Student's t-distribution — cumulative distribution function via regularized incomplete beta function. https://en.wikipedia.org/wiki/Student%27s_t-distribution
5. Science Park Study Group. Introduction to RNA-seq — 06 Differential expression analysis. https://scienceparkstudygroup.github.io/rna-seq-lesson/06-differential-analysis/index.html

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-12-23**: Moderated t-test, count model, over-representation, GSEA, clustering and PCA added.

### Dispersion trend, prior and pseudocount (2026-12-23)

- Love et al. (2014), Methods, "Dispersion trend": at each iteration genes with a ratio of dispersion to fitted value outside
  [10⁻⁴, 15] are left out. The first trend is not given; the coefficients printed by DESeq2 1.42.0 for 120 random designs are
  reproduced best by 0.1 + 1/μ among the starting values tried (110 within 1 %).
- Same, "Three or less residuals degrees of freedom": the logarithmic residuals are matched to ln χ²(m − p) − ln(m − p) + N(0, σ²) by the
  smallest Kullback-Leibler divergence over a grid of σ². The largest value that DESeq2 returned was 8.
- DESeq2 output: `tools/review/oracles/B19/diff_deseq2_oracle.R`. DESeq2 was only run.
- Pseudocount: Seurat reference, `FoldChange`, `pseudocount.use = 1`, "added to averaged expression values when calculating logFC"
  (https://satijalab.org/seurat/reference/foldchange). This replaces Assumption 1.

### Constants that are not in the papers (2026-12-23)

`stats_constants_oracle.R` solves them from the output of limma 3.58.1 and R 4.3.3: variances are raised to 10⁻⁵ of their median (a median
of 0 counts as 1); the total degrees of freedom are at most the sum over all genes; `lowess` adds 10⁻⁷ before it rounds the neighbour count
down and stops refitting when 6 · median|r| is below 10⁻⁷ of the mean |r|. Licences and origins: `Data/TranscriptomeAnalyzer.LICENSE.md` of the Annotation project.

### Local trend, limma-trend and GSEA q-value (2026-12-23)

Programs were run, their GPL/LGPL source was not read; the manual pages, papers and output are the sources.

- **Local trend.** DESeq2 substitutes the local fit when the parametric one fails (`fitType` "local" in the output of the three designs
  below). Manual page of `estimateDispersions`: a local regression of log dispersion on log mean, weighted by the mean (locfit defaults: quadratic, tricube, nearest-neighbour fraction 0.7). From
  the output of locfit 1.5-9.8: bandwidth = distance to the ⌊0.7n⌋-th nearest point; fits at the ends of the range and at the
  midpoints of all cells longer than 0.8 bandwidths (`rbox(cut = 0.8)`); cubic Hermite interpolation; outside the range the global
  weighted quadratic plus a linear continuation of the difference. Equal to `dispFit` of DESeq2 within 6e-9 for 10, 30 and 100
  genes. DESeq2 uses genes with a dispersion above 1e-6.
- **When the parametric fit fails.** 1500 random inputs to `estimateDispersionsFit`: local for a negative coefficient and for more than
  10 rounds without convergence (seen: at most 10 rounds with a parametric result, at least 13 otherwise).

  | Design | Largest p-value difference before | Now |
  |--------|------|-----|
  | 3v3, seed 17 | 0.182 | 0.0023 |
  | 3v3, seed 52 | 0.412 | 0.0053 |
  | 8v7, seed 55 | 0.131 | 0.077 (the choice of the trend is not stable in DESeq2 itself, see the algorithm document, §5.4 item 7) |

- **limma-trend.** Law et al. (2014), "limma-trend": "the genewise variances are squeezed towards a global mean-variance trend curve
  instead towards a constant pooled variance", "we model the trend using a regression spline". The degrees of freedom of the spline
  (natural, `splines::ns`) were identified by testing 1 to 7 on the output of `fitFDist` for 38 inputs. 40 random data sets of
  3 to 1000 genes: relative difference of every p-value at most 2e-11 (limma 3.58.1).
- **GSEA q-value.** Subramanian et al. (2005), Appendix, "Multiple Hypothesis Testing", step 4: "the ratio of the percentage of all
  (S, π) with NES(S, π) ≥ 0, whose NES(S, π) ≥ NES*, divided by the percentage of observed S with NES(S) ≥ 0, whose NES(S) ≥ NES*, and
  similarly if NES(S) = NES* ≤ 0". Identical to gseapy 1.3.2 (`gsea_fdr`) on 20 random score tables.

### Designs, likelihood-ratio test and fold-change shrinkage (2026-12-23)

- Love et al. (2014), "Contrasts": β^c = c'β, SE = √(c'Σc). "Hypothesis tests for differential expression": the likelihood-ratio test is an option
  that fits a reduced model; manual page of `nbinomLRT`: difference in deviance against χ² on the difference of the residual degrees of
  freedom. Manual page of `estimateDispersionsGeneEst`: linear means when the design has as many groups as columns, else one fit of the model.
- Same, "Empirical prior estimate": σ_r = Q_|β|(1 − p)/Q_N(1 − p/2), p = 0.05, "extreme LFC values (|β| > log(2)·10, or 10 on the base 2 scale)
  are excluded". Manual page of `nbinomWaldTest`: since the paper the quantile is weighted by 1/(1/μ̄ + α_tr). With both the
  variances of DESeq2 1.42.0 are reproduced to every printed digit from its own estimates.
- Zhu et al. (2019; preprint https://www.biorxiv.org/content/10.1101/303255v1.full), "Adaptive shrinkage estimator": Cauchy prior on one
  coefficient, scale from the equation of Efron and Morris, posterior mode, Laplace approximation, local false sign rate and s-value.
  The limit 1 of the scale and the N(0, 15²) prior of the other coefficients are those of PyDESeq2 0.7.0 `lfc_shrink`. The modes,
  deviations, false sign rates and s-values are also compared with the R package apeglm, see below.
- Results on 120 simulated designs (11640 genes): algorithm document, §5.4 items 10–12. `diff_design_oracle.py`, `diff_design_oracle.R`.
- The two-group method gives the same values as before within 6e-6 on 148 designs, except for 8v7s55, where the choice of the trend is a matter
  of chance (see the table above): its largest p-value difference from DESeq2 is now 0.003.

### Genes for the trend, tests against a threshold, apeglm (2026-12-23)

- **Genes for the parametric trend.** The output of DESeq2 1.42.0 shows that genes with a dispersion below 1e-6 inform neither trend. Example with
  1000 genes, 3 against 3, means 1e3–1e6, half Poisson and half with the dispersion 2e-5:

  | Quantity | Trend of all genes (before; also PyDESeq2) | Now | DESeq2 |
  |----------|------|-----|--------|
  | median ratio of the dispersions to DESeq2 | 0.476 | 0.796 | 1 |
  | genes with p < 0.05 | 74 | 55 | 55 |
  | largest difference of a p-value | 0.222 | 0.075 | |

  The rest comes from the line search of DESeq2, which stops before the maximum of the gene-wise likelihood for 404 of the 1000 genes. With the
  dispersions found here its trend (1.4141e-5 + 0.79099/μ) and prior variance (0.526) are the same and the largest difference is
  1.5e-4. `diff_near_poisson_oracle.R` computes the maxima in R and finds the same for 13 designs. The 124 earlier designs do not change.
- **DESeq2 thresholds.** Love et al. (2014), "Composite null hypotheses": "Two-tailed P values are generated by integrating a normal distribution
  centered on θ with standard deviation SE(β_ir) from |β_ir| toward ∞. The value of the integral is then multiplied by 2 and thresholded at 1."
  Manual page of `results`: "lessAbs: |beta| < lfcThreshold, p-values are the maximum of the upper and lower tests", "greater: beta > lfcThreshold",
  "less: beta < -lfcThreshold". Output: a comparison of two levels without reads is tested with the fold change 0 and its standard error;
  a gene emptied by the replacement of outliers has p = 1 for every alternative; `lessAbs` needs a positive threshold.
- **limma treat.** McCarthy & Smyth (2009), section 2.2 (PMC2654802): "Our conservative p-value is therefore the sum of two t-distribution tail
  probabilities, where F() is the upper-tail probability function of the t-distribution on d0 + dg degrees of freedom." The formula
  reproduces the output of limma 3.58.1, also for |β̂| < τ and with a trend.
- **apeglm 1.24.0** (GPL-2; Bioconductor 3.18) with RcppNumerical 0.7-0 was installed from source into a library of its own and only run.
  Results: algorithm document, §5.4 item 14. `diff_apeglm_oracle.R`.
- `Counts_MatchDESeq2` now also compares the standard errors, p on the log scale, and the density maximised by the dispersion at the value of DESeq2
  and at the value here, with the trend and prior variance of DESeq2: at most 3e-6 to 9e-3 (natural log) lower, by data set.

### Weights, factors per gene, shrunken contrasts (2026-12-23)

The rules below were found from the output of DESeq2 1.42.0 and apeglm 1.24.0 and their manual pages; no source code was read
(`diff_weights_oracle.R`; numbers: algorithm document, §5.4 items 16 to 23).

- **Weights.** Multiplying the weights of a gene by a constant changes only `baseMean`; weights of 1 give the unweighted results. The gene-wise
  dispersion maximises `Σ w·ln NB − ½·ln det(XᵀWX)` with an unweighted `W` over the samples of weight above 0.01. Of 11620 genes, 62 have a level
  without such samples: all 21 in which it is a reference level have no result in DESeq2, the other 41 have one.
- **Citation.** Van den Berge et al. (2018), Genome Biology 19:24: title, volume and article number checked at Crossref.
- **Contrasts with the normal prior.** The variance of a level equals the mean of the variances of all pairwise comparisons of the factor, each
  estimated like that of a coefficient (8 digits).
- **poscounts.** `Σ ln(positive counts)/m` with all `m` samples; `estimateSizeFactors` scales the factors to a geometric mean of 1,
  `estimateSizeFactorsForMatrix` does not.
- **Modes of the Cauchy posterior.** For the 9 genes with the largest differences of the mode from apeglm the posterior density, evaluated with scipy
  from the formula of the prior, is higher at the value here.
