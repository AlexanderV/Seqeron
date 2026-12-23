# Immune Infiltration Estimation

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-IMMUNE-001 |
| Related Projects | N/A |
| Implementation Status | Reference-verified (ESTIMATE ssGSEA, NNLS, CIBERSORT core algorithm); signature matrices: ABIS-Seq bundled, LM22 caller-supplied, `DefaultSignatureMatrix` illustrative |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Immune infiltration estimation uses bulk gene-expression measurements to quantify either aggregate immune and stromal content or the relative abundance of specific immune cell types within a tumor sample. This document covers three complementary methods implemented in the repository: ESTIMATE-style enrichment scoring, NNLS-based cell-type deconvolution, and CIBERSORT-style ν-support-vector-regression (ν-SVR) deconvolution. The first produces aggregate immune, stromal, and tumor-purity scores; the second and third estimate cell-fraction proportions from a signature matrix (NNLS as the LLSR baseline, ν-SVR as the CIBERSORT regression engine). The repository exposes all methods as configurable entry points with default signatures. The algorithms are verified against the real reference implementations (R `e1071`/LIBSVM, `preprocessCore`, base-R random numbers for CIBERSORT; an independent base-R re-expression of the ESTIMATE package for ssGSEA; `scipy.optimize.nnls` for NNLS — Section 5.3); what remains outside the repository is *data*: production-grade behaviour depends on the supplied signature matrix — the CIBERSORT LM22 matrix is caller-supplied for licence reasons and the 10,412-gene ESTIMATE common-gene list is not embedded (GPL data), see Section 6.2.

## 2. Scientific / Formal Basis

> A = ESTIMATE-style infiltration scoring, B = NNLS-based immune cell deconvolution, C = CIBERSORT ν-SVR deconvolution

### 2.A ESTIMATE-style infiltration scoring

#### Domain Context

The ESTIMATE family of methods infers stromal and immune admixture from tumor gene-expression profiles by testing whether predefined stromal and immune gene signatures are enriched near the top of a ranked expression profile. Yoshihara et al. (2013) combine those enrichment scores into an ESTIMATE score and derive tumor purity from that aggregate score.

#### Core Model

The implemented scoring follows the ESTIMATE package (`estimateScore()`): genes are ranked in descending expression order (equal values share their **average rank**, ties are ordered by gene symbol so the score is independent of the dictionary order), a signature gene adds $\mathrm{rank}^{\tau}/\sum_{\text{hits}}\mathrm{rank}^{\tau}$ to a running sum, every other gene subtracts $1/N_{miss}$, and the enrichment score is the **sum of the running sum over all $N$ positions** (the GSVA/ssGSEA integral form, weighting exponent $\tau = 0.25$; Barbie et al., 2009; Hänzelmann et al., 2013). The score is therefore a sum over $N$ positions and scales with $N$; the ESTIMATE package ranks its 10,412 "common genes" (an overload accepts that set). A gene whose expression is `NaN` is treated as not measured (not ranked, not counted in $N$).

The aggregate ESTIMATE score is:

$$
S_{ESTIMATE} = S_{immune} + S_{stromal}
$$

Tumor purity is then computed as (Yoshihara et al., 2013):

$$
P = \cos(0.6049872018 + 0.0001467884 \times S_{ESTIMATE})
$$

with the implementation clamping the final purity value to `[0, 1]` in `InfiltrationResult.TumorPurity` (the ESTIMATE package returns NA below 0; `EstimateTumorPurity(double)` returns `NaN`). The coefficients were fitted to Affymetrix data (Yoshihara et al., 2013) and are not valid for RNA-seq scores.

#### Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-ESTIMATE-01 | The immune and stromal signature genes are appropriate for the tissue and assay being analyzed | Enrichment scores can misrepresent infiltration or stromal content |
| ASM-ESTIMATE-02 | Relative rank ordering of expression values is informative for immune and stromal enrichment | Rank-based enrichment becomes unstable or uninformative when the profile is not comparable across genes |

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-ESTIMATE-01 | `EstimateScore = ImmuneScore + StromalScore` | The source computes the aggregate score as the sum of the two ssGSEA scores |
| INV-ESTIMATE-02 | `0 <= TumorPurity <= 1` | The purity helper clamps the cosine-derived value to `[0, 1]` |
| INV-ESTIMATE-03 | Empty overlap for a signature gene set yields a zero contribution from that set | The ssGSEA helper returns `0` when the effective hit set is empty |
| INV-ESTIMATE-04 | The scores do not depend on the enumeration order of the expression dictionary or on the order of the gene lists | Average ranks for ties, ties ordered by ordinal gene symbol, hit weights summed over a set |
| INV-ESTIMATE-05 | A signature gene is found under its original or its current HGNC symbol | `SignatureGeneSymbolAliases` (six renames: FYB→FYB1, WISP1→CCN4, GPR124→ADGRA2, LPPR4→PLPPR4, TXNDC3→NME8, ODZ4→TENM4) |

### 2.B NNLS-based immune cell deconvolution

#### Domain Context

Cell-type deconvolution treats bulk expression as a mixture of cell-type-specific reference profiles. The approach used here follows the standard linear-mixture formulation associated with digital cytometry and related immune deconvolution methods, while solving the fitting problem with non-negative least squares (Lawson and Hanson, 1995; Abbas et al., 2009; Newman et al., 2015).

#### Core Model

The linear mixture model is:

$$
\mathbf{m} = \mathbf{S} \cdot \mathbf{f}
$$

where $\mathbf{m}$ is the observed mixture expression vector, $\mathbf{S}$ is the signature matrix, and $\mathbf{f}$ is the vector of cell-type fractions.

The repository solves the non-negative least-squares problem:

$$
\min_{\mathbf{f}} \|\mathbf{m} - \mathbf{S}\mathbf{f}\|^2 \quad \text{subject to} \quad \mathbf{f} \ge 0
$$

and then normalizes the solution so that the fraction vector sums to `1` when the raw NNLS solution has positive total mass.

#### Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-NNLS-01 | Bulk expression is approximately a linear combination of cell-type-specific expression profiles | Estimated fractions can be biased or uninterpretable |
| ASM-NNLS-02 | The signature matrix is representative of the cell types present in the sample | Missing or mis-specified cell types distort the fitted proportions |

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-NNLS-01 | Reported cell fractions are non-negative | NNLS constrains the solution vector to `f >= 0` |
| INV-NNLS-02 | Reported cell fractions sum to `1` when the raw NNLS solution has positive total mass | The implementation explicitly normalizes by `sum(f)` |
| INV-NNLS-03 | `Correlation` and `Rmse` summarize the fit between observed and reconstructed expression | The code reconstructs the mixture profile from the *normalised* fractions and then computes Pearson correlation (scale-free) and RMSE (scale-dependent: it contains the scale ratio between mixture and signature) |
| INV-NNLS-04 | The fitted solution minimises `‖m − S·f‖²` over `f ≥ 0` (KKT conditions: `f ≥ 0`, gradient `Sᵀ(m − S·f) ≤ 0`, equal to 0 on the support) | Lawson–Hanson active-set algorithm; equals `scipy.optimize.nnls` to ~1e-14 on well-conditioned systems |

#### Comparison with Related Methods

| Aspect | ESTIMATE-style infiltration scoring | NNLS-based immune cell deconvolution |
|--------|-------------------------------------|--------------------------------------|
| Output granularity | Aggregate immune/stromal scores plus tumor purity | Cell-type fraction vector |
| Input dependency | Gene signatures | Signature matrix |
| Optimization target | Rank-based enrichment | Least-squares fit under non-negativity |

### 2.C CIBERSORT ν-SVR deconvolution

#### Domain Context

CIBERSORT (Newman et al., 2015) estimates immune cell-type fractions from bulk expression using the same linear-mixture model as NNLS, but fits it with **ν-support-vector regression** (ν-SVR; Schölkopf et al., 2000) rather than least squares. ν-SVR is an ε-insensitive, robust regression: it ignores residuals inside an automatically-sized ε-tube and bounds the influence of outlier genes, which Newman et al. report makes deconvolution robust to noise, unknown mixture content, and signature mis-specification. CIBERSORT is normally run with the LM22 signature matrix (547 genes × 22 cell types).

#### Core Model

For mixture vector $\mathbf{m}$ and signature matrix $\mathbf{B}$ (genes × cell types), a linear-kernel ν-SVR of $\mathbf{m}$ on the columns of $\mathbf{B}$ recovers a weight vector $\mathbf{f} = \mathbf{w}$. The ν-SVR primal (Schölkopf et al., 2000; Smola & Schölkopf tutorial eqs 60–61) is:

$$
\min_{\mathbf{w}, b, \varepsilon, \xi}\; \tfrac{1}{2}\lVert\mathbf{w}\rVert^2 + C\Big(\tfrac{1}{\ell}\sum_i(\xi_i+\xi_i^{*}) + \nu\,\varepsilon\Big)
\quad\text{s.t.}\quad
\begin{cases} y_i-\langle\mathbf{w},x_i\rangle-b \le \varepsilon+\xi_i\\ \langle\mathbf{w},x_i\rangle+b-y_i \le \varepsilon+\xi_i^{*}\\ \xi_i,\xi_i^{*},\varepsilon \ge 0\end{cases}
$$

whose linear-kernel dual (eq 62) is:

$$
\max_{\alpha,\alpha^{*}}\; -\tfrac{1}{2}\sum_{i,j}(\alpha_i-\alpha_i^{*})(\alpha_j-\alpha_j^{*})\langle x_i,x_j\rangle + \sum_i y_i(\alpha_i-\alpha_i^{*})
\quad\text{s.t.}\quad
\sum_i(\alpha_i-\alpha_i^{*})=0,\;\; \sum_i(\alpha_i+\alpha_i^{*})\le C\nu\ell,\;\; \alpha_i,\alpha_i^{*}\in[0,C]
$$

with primal recovery $\mathbf{w}=\sum_i(\alpha_i-\alpha_i^{*})x_i$. CIBERSORT sweeps $\nu \in \{0.25, 0.5, 0.75\}$ (cost $C = 1$, tolerance $10^{-3}$, shrinking, as `e1071::svm(type = "nu-regression", kernel = "linear", scale = FALSE)`), clips negative weights to 0, normalises the remainder to sum to 1, and keeps the $\nu$ whose normalised weights give the lowest RMSE $\sqrt{\operatorname{mean}((\mathbf{B}\mathbf{f}-\mathbf{y})^2)}$ against the standardised mixture (`which.min`, which skips a degenerate $\nu$ with NaN RMSE) (Newman et al., 2015; CIBERSORT R script v1.04). The standardisation is **global**: the signature matrix is z-scored with one mean and one sample standard deviation ($n-1$) for the whole matrix, $\mathbf{X} \leftarrow (\mathbf{X}-\bar{X})/\mathrm{sd}(\mathbf{X})$, and each mixture with its own mean and sample sd (not per column). The reported `Correlation` and `Rmse` are CIBERSORT's output columns, on the standardised scale. Around this core, `RunCibersort` adds the script's log detection (`max < 50 ⇒ 2^Y`), quantile normalisation, permutation P-value and absolute mode.

#### Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-NUSVR-01 | Bulk expression is approximately a linear combination of cell-type reference profiles | Estimated fractions can be biased or uninterpretable |
| ASM-NUSVR-02 | The signature matrix (e.g. LM22) is representative of the cell types present | Missing or mis-specified cell types distort the fitted proportions |
| ASM-NUSVR-03 | ν ∈ (0, 1]; one of {0.25, 0.5, 0.75} yields a usable ε-tube for the data | An empty support set or degenerate tube yields an all-zero weight vector |

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-NUSVR-01 | Reported cell fractions are non-negative | Negative ν-SVR weights are clipped to 0 |
| INV-NUSVR-02 | Reported cell fractions sum to `1` when total post-clip mass is positive | The implementation normalizes by `sum(f)` |
| INV-NUSVR-03 | The selected `BestNu` is one of {0.25, 0.5, 0.75} | The sweep only considers `CibersortNuValues` and keeps the lowest-RMSE fit |
| INV-NUSVR-04 | The dual respects `Σ(α_i−α_i*) = 0`, `Σ(α_i+α_i*) = Cνℓ` (LIBSVM uses the equality form of the ν budget; hence `Σ abs(α_i−α_i*) ≤ Cνℓ`), `α_i,α_i* ∈ [0,C]` | The `Solver_NU` port starts at Σα = Σα* = Cνℓ/2 and moves same-sign pairs, keeping both sums and the box in every step (checked by property tests) |
| INV-NUSVR-05 | The coefficients equal those of R `e1071::svm` / LIBSVM for the same standardised data | Faithful port of `solve_nu_svr` (same working-set selection, shrinking, float32 kernel rows, stopping rule); 0.0 coefficient difference on the 1296×17 ABIS problem |
| INV-NUSVR-06 | The result does not depend on the enumeration order of the gene dictionaries | Genes are intersected and sorted by name (ordinal), as the script sorts both inputs |
| INV-NUSVR-07 | The permutation P-value is `1 − which.min(abs(null − r))/length(null)` on the sorted null correlations, with R's `set.seed` + `sample()` stream | `RDefaultRandom` (Infrastructure) (Mersenne-Twister, rejection sampling) |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `[EstimateInfiltration] expressionProfile` | `IReadOnlyDictionary<string, double>` | required | Gene-expression profile keyed by gene symbol | `null` throws `ArgumentNullException` |
| `[EstimateInfiltration] immuneGenes` | `IReadOnlyList<string>?` | `null` | Optional immune signature gene list | Defaults to the built-in 141-gene ESTIMATE immune signature |
| `[EstimateInfiltration] commonGenes` | `IReadOnlyCollection<string>?` | `null` | Overload: the genes to rank (ESTIMATE `filterCommonGenes`) | `null` = every gene of the profile; genes outside the set (and signature genes outside it) are ignored |
| `[EstimateInfiltration] stromalGenes` | `IReadOnlyList<string>?` | `null` | Optional stromal signature gene list | Defaults to the built-in 141-gene ESTIMATE stromal signature |
| `[EstimateTumorPurity] estimateScore` | `double` | required | Affymetrix/ABSOLUTE-calibrated ESTIMATE score (immune + stromal) | Negative-cosine (out-of-domain) scores yield `NaN` |
| `[DeconvoluteImmuneCells] expressionProfile` | `IReadOnlyDictionary<string, double>` | required | Bulk expression profile for deconvolution | `null` throws `ArgumentNullException` |
| `[DeconvoluteImmuneCells] signatureMatrix` | `IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>?` | `null` | Optional cell-type signature matrix | Defaults to the built-in 22-cell-type matrix with representative marker genes |
| `[DeconvoluteImmuneCells] maxIterations` | `int` | `1000` | Maximum Lawson-Hanson NNLS iterations | Used by the active-set solver |
| `[DeconvoluteImmuneCellsNuSvr] expressionProfile` | `IReadOnlyDictionary<string, double>` | required | Bulk mixture vector for ν-SVR deconvolution | `null` throws `ArgumentNullException`; a non-finite (NaN/±Infinity) value throws `ArgumentException` |
| `[DeconvoluteImmuneCellsNuSvr] signatureMatrix` | `IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>?` | `null` | Optional signature matrix | Defaults to the built-in representative matrix (NOT LM22); supply LM22 via `LoadSignatureMatrix` |
| `[DeconvoluteImmuneCellsNuSvr] nuValues` | `IReadOnlyList<double>?` | `null` | ν values to sweep | Defaults to `CibersortNuValues` = {0.25, 0.5, 0.75} |
| `[RunCibersort] mixtures` | `IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>` | required | Sample → (gene → expression); all samples share one gene set | `null` throws `ArgumentNullException`; empty / ragged genes / non-finite → `ArgumentException` |
| `[RunCibersort] signatureMatrix` | as above | `null` | Signature matrix | `null` = `DefaultSignatureMatrix` (illustrative, NOT LM22) |
| `[RunCibersort] permutations` / `seed` | `int` / `int` | `0` / `1` | Number of permutations for the P-value; seed of R's `set.seed` | negative permutations → `ArgumentOutOfRangeException`; CIBERSORT recommends ≥ 100 |
| `[RunCibersort] quantileNormalize` / `autoAntiLog` | `bool` / `bool` | `true` / `true` | Quantile normalisation of the mixtures; "max < 50 ⇒ 2^Y" log detection | as the script |
| `[RunCibersort] absoluteMode` | `CibersortAbsoluteMode` | `None` | `SigScore` / `NoSumToOne` as `abs_method` of the script | undefined enum value → `ArgumentOutOfRangeException` |
| `[LoadSignatureMatrix] tsvLines` | `IEnumerable<string>` | required | Lines of an LM22-format TSV (header + one row per gene) | `null` throws `ArgumentNullException`; malformed, duplicate gene or cell-type name, empty name, non-finite value → `FormatException`; surrounding double quotes are removed |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `[EstimateInfiltration] ImmuneScore` | `double` | ssGSEA-style enrichment score for the immune signature |
| `[EstimateInfiltration] StromalScore` | `double` | ssGSEA-style enrichment score for the stromal signature |
| `[EstimateInfiltration] EstimateScore` | `double` | Sum of immune and stromal scores |
| `[EstimateInfiltration] TumorPurity` | `double` | Cosine-derived purity estimate clamped to `[0, 1]` |
| `[EstimateInfiltration] OverlappingImmuneGenes` | `int` | Number of immune signature genes present in the expression profile |
| `[EstimateInfiltration] OverlappingStromalGenes` | `int` | Number of stromal signature genes present in the expression profile |
| `[EstimateTumorPurity] return` | `double` | Absolute tumor purity in `(0, 1]`, or `NaN` when the score is out of the calibrated (non-negative-cosine) domain |
| `[DeconvoluteImmuneCells] CellFractions` | `IReadOnlyDictionary<string, double>` | Estimated fractions by cell type |
| `[DeconvoluteImmuneCells] Correlation` | `double` | Pearson correlation between observed and reconstructed expression |
| `[DeconvoluteImmuneCells] Rmse` | `double` | Root mean square error between the mixture and the reconstruction from the normalised fractions (scale-dependent) |
| `[DeconvoluteImmuneCells] OverlappingGenes` | `int` | Number of signature genes present in the expression profile |
| `[DeconvoluteImmuneCellsNuSvr] CellFractions` | `IReadOnlyDictionary<string, double>` | ν-SVR cell-type fractions (zero-clipped, summing to 1) |
| `[DeconvoluteImmuneCellsNuSvr] BestNu` | `double` | The ν (∈ {0.25, 0.5, 0.75}) selected as lowest-RMSE (0 when no fit was performed) |
| `[DeconvoluteImmuneCellsNuSvr] Correlation` / `Rmse` / `OverlappingGenes` | `double` / `double` / `int` | CIBERSORT's "Correlation" and "RMSE" columns (standardised scale) and overlap count |
| `[RunCibersort] return` | `IReadOnlyList<CibersortSampleResult>` | Per sample: `CellFractions`, `PValue` (NaN without permutations), `Correlation`, `Rmse`, `BestNu`, `AbsoluteScore` (NaN in relative mode), `OverlappingGenes` |
| `[LoadSignatureMatrix] return` | `IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>` | Signature matrix: cell type → (gene → value), ready for either deconvolution method |

### 3.3 Preconditions and Validation

Both public entry points reject a `null` expression profile with `ArgumentNullException`. `EstimateInfiltration` substitutes built-in immune and stromal signatures when custom lists are not provided. A gene with a `NaN` expression value is treated as not measured. On an empty expression profile, it returns zero immune, stromal, and ESTIMATE scores, but tumor purity is still computed from the zero score by the published cosine formula, yielding approximately `0.8225` after clamping. `DeconvoluteImmuneCells` substitutes a built-in signature matrix when none is provided, and it returns zero fractions, zero correlation, zero RMSE, and zero overlap when there are no overlapping signature genes or no cell types in the matrix.

## 4. Algorithm

### 4.A ESTIMATE-style infiltration scoring

#### High-Level Steps

1. Use the built-in ESTIMATE immune and stromal gene signatures unless custom lists are supplied.
2. Intersect each signature with the expression-profile keys.
3. Rank genes by descending expression value (average ranks for ties; ties ordered by gene symbol; optionally only the genes of `commonGenes`).
4. Compute ssGSEA enrichment scores for the immune and stromal overlaps (sum of the running sum, hit weight `rank^0.25`, miss step `1/N_miss`).
5. Add the two enrichment scores to obtain `EstimateScore`.
6. Compute tumor purity with the published cosine formula and clamp it to `[0, 1]`.

#### Decision Rules / Reference Tables

The source uses the GSVA-style integral form of ssGSEA rather than the classic maximum-deviation GSEA statistic. Hit weights are proportional to `rank^tau` with `tau = 0.25`, and miss steps subtract a constant `1 / nMiss` from the running sum.

#### Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `EstimateInfiltration` | `O(N log N)` | `O(N)` | Dominated by ranking `N` genes (one ranking, shared by both signatures) |

### 4.B NNLS-based immune cell deconvolution

#### High-Level Steps

1. Use the built-in signature matrix unless a custom matrix is supplied.
2. Collect the genes shared between the expression profile and the signature matrix.
3. Assemble the mixture vector and signature matrix for those overlapping genes.
4. Solve the non-negative least-squares problem with the Lawson-Hanson active-set method.
5. Normalize the resulting fractions to sum to `1` when their total is positive.
6. Reconstruct the expression profile and report Pearson correlation and RMSE.

#### Decision Rules / Reference Tables

The built-in signature matrix contains 22 immune cell phenotypes with representative marker genes. The solver operates only on overlapping genes, so cell types remain in the result even when overlap is insufficient for a meaningful fit, but their estimated fractions become zero in the no-overlap branch.

#### Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `DeconvoluteImmuneCells` | `O(p^3 * k)` | `O(n * m)` | `p` = passive-set size, `k` = NNLS iterations, `n` = overlapping genes, `m` = cell types |

### 4.C CIBERSORT ν-SVR deconvolution

#### High-Level Steps

1. Use the built-in illustrative matrix unless a custom matrix (bundled ABIS, caller-supplied LM22) is provided.
2. (`RunCibersort`) If `max(Y) < 50` take `Y = 2^Y`; quantile-normalise the samples (`preprocessCore`); `Ymedian = max(median(Y), 1)`.
3. Intersect the genes of the signature matrix and the mixture; sort by name; build `y` and `X` (genes × cell types).
4. Standardise: `X ← (X − mean(X)) / sd(X)` (whole matrix, sample sd), `y ← (y − mean(y)) / sd(y)`.
5. For each ν ∈ {0.25, 0.5, 0.75}: solve the linear ν-SVR (LIBSVM `solve_nu_svr`, C = 1, tolerance 1e-3), `q = coefs · SV`, `q[q<0] = 0`, `w = q / Σq`; `RMSE = sqrt(mean((X·w − y)²))`, `cor(X·w, y)`.
6. Keep the ν with the smallest RMSE (`which.min`: first minimum, NaN skipped).
7. (`RunCibersort`) P-value from `permutations` random mixtures through the same core (R's `set.seed`/`sample` stream); optional absolute mode (`sig.score`: `w · median(y_raw)/Ymedian`; `no.sumto1`: `w = q`).
8. Report fractions, the selected ν, the P-value and the fit diagnostics (CIBERSORT columns, standardised scale).

#### Decision Rules / Reference Tables

The ν-SVR is solved by `LibSvmNuSvr`, a port of LIBSVM's `Solver_NU`/`solve_nu_svr` (Chang & Lin, 2011; 3-clause BSD, notice shipped as `Resources/LIBSVM_NOTICE.txt`): the 2ℓ-variable dual `(α, α*)` with `Σα = Σα* = Cνℓ/2`, the same-sign maximal-violating-pair working set, shrinking with gradient reconstruction, float32 kernel rows, stopping at `max(Gmaxp+Gmaxp2, Gmaxn+Gmaxn2) < 0.001` and `max_iter = max(10⁷, 100ℓ)`; `C = 1` (`NuSvrCost`). Because SMO stops at a tolerance, a solver that maximises the same dual by another path differs from CIBERSORT by up to ~1e-3 in the fractions; only the LIBSVM path reproduces R. LM22 is the canonical 547-gene × 22-cell-type signature but is caller-supplied (Section 6.2).

#### Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `DeconvoluteImmuneCellsNuSvr` | `O(\|ν\| · t · n)` per sample | `O(n·m)` + kernel cache (100 MB default) | `n` = overlapping genes (2ℓ = 2n dual variables), `m` = cell types, `t` = SMO iterations (e.g. 51 349–266 531 on the 1296×17 ABIS problem), kernel rows computed on demand (`m`-dimensional dot products) |
| `RunCibersort` | `O(samples · \|ν\| · t · n + permutations · \|ν\| · t · n)` | `O(n·samples)` | permutations dominate (each is a full 3-ν core algorithm) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ImmuneAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs)

- `ImmuneAnalyzer.EstimateInfiltration(IReadOnlyDictionary<string, double>, IReadOnlyList<string>?, IReadOnlyList<string>?)`: Computes immune and stromal enrichment plus ESTIMATE score and a *relative* tumor purity.
- `ImmuneAnalyzer.EstimateTumorPurity(double)`: Opt-in closed-form transform from a cohort-/Affymetrix-scaled ESTIMATE score to an *absolute* tumor purity via the Yoshihara et al. (2013) cosine model; returns `NaN` for out-of-domain (negative-cosine) scores.
- `ImmuneAnalyzer.DeconvoluteImmuneCells(IReadOnlyDictionary<string, double>, IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>?, int)`: Fits cell-type fractions with NNLS and reports fit diagnostics.
- `ImmuneAnalyzer.EstimateInfiltration(profile, immuneGenes, stromalGenes, IReadOnlyCollection<string>? commonGenes)`: the same, restricted to the genes of `commonGenes` (ESTIMATE's `filterCommonGenes`).
- `ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr(IReadOnlyDictionary<string, double>, IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>?, IReadOnlyList<double>?)`: CIBERSORT core algorithm for ONE profile — global standardisation, LIBSVM ν-SVR for ν ∈ {0.25, 0.5, 0.75}, zero-clip + sum-to-1, lowest-RMSE (`which.min`); identical to R `CoreAlg`.
- `ImmuneAnalyzer.RunCibersort(mixtures, signatureMatrix?, permutations, quantileNormalize, absoluteMode, seed, autoAntiLog, nuValues?)`: the complete CIBERSORT pipeline for a matrix of samples (log detection, quantile normalisation, core algorithm, permutation P-value, absolute modes).
- `ImmuneAnalyzer.LoadSignatureMatrix(IEnumerable<string>)`: Parses an LM22-format TSV (header + gene rows; optional double quotes) into the `cellType → (gene → value)` matrix used by the deconvolution methods; rejects duplicate gene / cell-type names, empty names and non-finite values.
- `ImmuneAnalyzer.SignatureGeneSymbolAliases`: original → current HGNC symbol for the six renamed ESTIMATE signature genes.
- `ImmuneAnalyzer.LoadBundledAbisSignatureMatrix()`: Loads the bundled **ABIS-Seq** signature matrix (Monaco et al., 2019, CC BY 4.0; 1296 genes × 17 immune cell types) — a real, published, permissively-licensed reference matrix that makes ν-SVR deconvolution work out-of-the-box (Section 6.2).

### 5.2 Current Behavior

The repository ships the full 141-gene ESTIMATE immune and stromal signatures as defaults (the symbols of the original `SI_geneset.gmt`; six renamed genes are also matched under their current HGNC symbol). For NNLS and, if no matrix is passed, ν-SVR, the *default* signature matrix (`DefaultSignatureMatrix`) is an **illustrative toy**: the 22 LM22 cell-type names with five hand-assigned marker weights each — it is not LM22, not derived from data, and the fractions it yields are for demonstrations only. A real published reference matrix ships: the **ABIS-Seq** matrix of Monaco et al. (2019) (1296 genes × 17 immune cell types, CC BY 4.0; two gene names corrected to the authors' file in 2026-12) is bundled and loaded via `LoadBundledAbisSignatureMatrix()`, so `DeconvoluteImmuneCellsNuSvr(profile, ImmuneAnalyzer.LoadBundledAbisSignatureMatrix())` works out-of-the-box. The NNLS solver normalises fitted fractions to sum to `1` and reports correlation and RMSE against the reconstruction. The CIBERSORT path (`DeconvoluteImmuneCellsNuSvr`, `RunCibersort`) reproduces the CIBERSORT R script (e1071/LIBSVM, preprocessCore, R random stream) to the solver tolerance — in the verification cases to 1e-15 (Section 5.3.C) — and accepts the bundled ABIS matrix, the illustrative default, or a caller-supplied LM22 via `LoadSignatureMatrix`. Fractions of cell types absent from a mixture are not exactly 0 (the real algorithm returns ~1e-6, tolerance of the SMO).

### 5.3 Conformance to Theory / Spec

#### 5.3.A ESTIMATE-style infiltration scoring

**Implemented (verified against an independent base-R re-expression of the ESTIMATE package, `tools/review/oracles/B26/estimate_oracle.R`; agreement ≤ 5e-12 on three tied-integer, 982-gene profiles, with and without `commonGenes`):**

- ssGSEA of `estimateScore()`: average ranks for ties, `rank^0.25` hit weights normalised over the hits, `1/N_miss` miss penalty, score = sum of the running sum over all N positions.
- ESTIMATE score as the sum of immune and stromal enrichment scores.
- The ESTIMATE common-gene restriction (`filterCommonGenes`) via the `commonGenes` overload.
- Tumor-purity calculation with the Yoshihara et al. cosine formula `purity = cos(0.6049872018 + 0.0001467884 × ESTIMATEScore)` (the default `TumorPurity` field clamps to `[0, 1]`).
- **Opt-in absolute purity** via `EstimateTumorPurity(double)`: applies the same Yoshihara cosine to a caller-supplied, Affymetrix/ABSOLUTE-calibrated ESTIMATE score, and — mirroring the ESTIMATE/`tidyestimate` reference implementation (`purity = ifelse(purity < 0, NA, purity)`) — returns `NaN` when the cosine is negative (out of the calibrated domain) instead of clamping.
- The 141 + 141 signature genes, identical in content and order to Supplementary Data 1 of Yoshihara et al. (2013) (checked with `tools/review/oracles/B26/estimate_signature_check.py`), plus the current HGNC symbols of the six renamed genes (`SignatureGeneSymbolAliases`).

**Intentionally simplified:**

- The 10,412-gene common-gene list of the ESTIMATE package is **not embedded** (BLOCKED: it is not in the paper's supplementary data and ships only in the GPL-2 `estimate` / GPL (>= 2) `tidyestimate` packages, while this repository is MIT — proof in `docs/Evidence/ONCO-IMMUNE-001-Evidence.md`); without it the genes of the profile define N, and the score scales with N. **Consequence:** the scores are relative, profile-specific quantities; to reproduce the ESTIMATE package, pass its common-gene list through the `commonGenes` overload.
- The default `EstimateInfiltration.TumorPurity` field applies the Yoshihara cosine to such a score, which is not on the scale the coefficients were calibrated for; **consequence:** that default field is a **relative** indicator. For an **absolute** Affymetrix-calibrated purity, callers supply a true ESTIMATE score to the opt-in `EstimateTumorPurity`. The coefficients are valid for Affymetrix data only (RNA-seq needs a platform-specific calibration).

**Not implemented:**

- (none)

#### 5.3.B NNLS-based immune cell deconvolution

**Implemented (verified against `scipy.optimize.nnls` 1.18.1: 280 random systems of seven kinds — worst residual excess 3.6e-15, solution difference ≤ 1.1e-14 on unique-solution systems; 12 ABIS-sized 1296 × 17 systems — worst residual excess 5.7e-14):**

- Linear mixture modeling of bulk expression against a signature matrix.
- Non-negative least-squares fitting (Lawson–Hanson, including step 6: a candidate that gets a non-positive coefficient in the passive-set fit is rejected, as in SciPy's `nnls.c`) and normalization of the fitted fraction vector.
- Reconstruction-quality reporting via Pearson correlation (scale-free) and RMSE (against the reconstruction from the normalised fractions).

**Intentionally simplified:**

- The passive-set problem is solved through the normal equations (`AᵀA`) with guarded iterative refinement on the residual of the original system (SciPy uses Householder QR updates), which squares the condition number: for signature columns that agree to ~1e-7 the normal equations cannot resolve a column that QR still accepts, it is rejected as dependent, and the residual can exceed scipy's by up to ~8e-8 absolute (1.6e-5 relative in the worst of 60 harsh systems). **Consequence:** none for real signature matrices (the ABIS matrix has cond(A) = 214); documented.
- The built-in default signature matrix is an illustrative toy (the 22 LM22 cell-type names with five hand-assigned marker weights each), not LM22 and not data-derived; **consequence:** out-of-the-box deconvolution is for demonstrations — pass the bundled ABIS or a caller-supplied matrix.

**Not implemented:**

- (none) — CIBERSORT's ν-SVR fitting is provided by `DeconvoluteImmuneCellsNuSvr` / `RunCibersort` (Section 5.3.C).

#### 5.3.C CIBERSORT ν-SVR deconvolution

**Implemented (verified against R 4.3.3 `e1071::svm` / LIBSVM and `preprocessCore`, see `docs/Evidence/IMMUNE-NUSVR-001-Evidence.md`):**

- The CIBERSORT core algorithm (`CoreAlg` of the R script v1.04): global signature standardisation, linear ν-SVR (LIBSVM `Solver_NU`, port in `LibSvmNuSvr.cs`) for ν ∈ {0.25, 0.5, 0.75}, zero-clip and sum-to-1, lowest-RMSE selection with `which.min` semantics. Coefficients of the port equal those of R to the last bit on the 1296 × 17 ABIS problem; fractions equal R to ≤ 1.1e-16 (12 ABIS mixtures), ≤ 5.6e-17 on 12 real PBMC TPM samples (17,487 genes; inputs rounded to 1/1024 to avoid R's text-parsing ulp differences), ≤ 3.6e-15 on the planted toy/default/ABIS cases.
- The complete pipeline `RunCibersort`: `max < 50 ⇒ 2^Y` log detection, quantile normalisation (`preprocessCore`, including its tie rule), permutation P-value with R's `set.seed` Mersenne-Twister stream and `sample()` rejection sampling (P-values identical to R), `sig.score` and `no.sumto1` absolute modes.
- An LM22-format TSV loader (`LoadSignatureMatrix`) for the caller-supplied 547-gene × 22-cell-type matrix (strict: duplicate gene / cell-type names, empty names and non-finite values are rejected).
- A **bundled, permissively-licensed reference matrix**: the ABIS-Seq matrix (Monaco et al., 2019, CC BY 4.0; 1296 genes × 17 cell types) ships as an embedded resource and is loaded via `LoadBundledAbisSignatureMatrix()`; its two Excel-corrupted gene names were restored to `MARCH3`/`MARC2` from the authors' own file.

**Intentionally simplified:**

- The matrix used when `signatureMatrix` is `null` is the illustrative toy, not LM22; **consequence:** the *default* ν-SVR fractions are for demonstrations only — pass `LoadBundledAbisSignatureMatrix()` or a caller-supplied LM22.
- Degenerate inputs (constant mixture or constant matrix, all-ν-degenerate weights) return zero fractions instead of stopping with an error as the R script does.
- A permutation P-value with `permutations = 0` is `NaN` (the script prints 9999).

**Not implemented:**

- The CIBERSORT **LM22** matrix itself (caller-supplied for licence reasons — Stanford no-redistribution, Section 6.2). The *algorithm* is identical to the script; fractions for a given LM22 matrix therefore equal the script's up to the solver tolerance, but this was verified with ABIS and synthetic matrices, not with LM22 (not available to the reviewers under its licence).
- Cell-type fractions of absent types are small but non-zero (~1e-6) in both R and this implementation — the SMO tolerance, not a defect.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Illustrative *default* matrix instead of LM22 | Assumption | The `null`-default fractions are demonstrations only | accepted | `LoadBundledAbisSignatureMatrix()` (Monaco 2019, CC BY 4.0) or `LoadSignatureMatrix` |
| 2 | **LM22 specifically** not bundled (Stanford no-redistribution licence) | Deviation | CIBERSORT's canonical LM22 signature is caller-supplied, not embedded | accepted | Stanford licence forbids redistribution (Section 6.2); the permissive ABIS matrix is bundled instead, plus an LM22 loader |
| 3 | CIBERSORT results are reproduced to the solver tolerance, not by running the licensed script | Verified | None observed: ≤ 5.6e-17 against R on real data | resolved | Real `e1071`/`preprocessCore`/R-RNG comparison (Evidence file); ν-SVR is path dependent, so only the LIBSVM path reproduces R |
| 4 | ESTIMATE common-gene list (10,412) not embedded | Deviation | Scores scale with the number of ranked genes unless the list is passed | accepted | GPL data of the ESTIMATE package; `commonGenes` overload |
| 5 | NaN expression = not measured (`EstimateInfiltration`) | Behaviour decision | NaN genes take no rank | documented | Previously an undefined sort order |
| 6 | Normal-equations NNLS (with refinement) | Numerical limit | Relative residual up to 1.6e-5 for columns equal to within 1e-7 | accepted | Not relevant for real signature matrices |
| 7 | `Rmse` of `DeconvoluteImmuneCellsNuSvr` is CIBERSORT's standardised-scale RMSE | Behaviour change (2026-12-23) | Previously reported on the raw scale | documented | `Correlation` likewise |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty expression profile for `EstimateInfiltration` | Zero immune/stromal/ESTIMATE scores and tumor purity `≈ 0.8225` | The method evaluates the published purity formula at score `0` |
| No overlapping ESTIMATE signature genes | Corresponding enrichment score is `0` | The ssGSEA helper returns zero when the hit set is empty |
| NaN expression value for `EstimateInfiltration` | The gene is ignored (not ranked, not counted in N); ±Infinity is an ordinary extreme value | NaN has no rank; documented behaviour |
| Tied expression values for `EstimateInfiltration` | Average rank, ties ordered by gene symbol | `rank(ties.method = "average")` of R; deterministic regardless of the dictionary order |
| No overlapping genes for deconvolution | All returned cell fractions are `0`, `Correlation = 0`, `Rmse = 0` | The method exits through a no-overlap branch |
| No overlapping genes for ν-SVR | All fractions `0`, `BestNu = 0`, `Correlation = 0`, `Rmse = 0` | Same no-overlap branch as NNLS |
| Non-finite (NaN/±Infinity) expression value for ν-SVR / `RunCibersort` | `ArgumentException` | The linear-mixture model is defined only for finite expression; non-finite input is rejected up front so no NaN/Infinity leaks into the contracted-finite `CellFractions`/`Correlation`/`Rmse` |
| Constant mixture or constant signature matrix for ν-SVR | Zero fractions, `BestNu` = first ν, `Correlation = 0`, `Rmse = 0` | Standardisation divides by zero (the R script stops with an error); no regression problem exists |
| ν whose weights are all ≤ 0 | Never selected while another ν is valid (all-degenerate → zero fractions) | `which.min` ignores the NaN RMSE of 0/0 |
| Near-constant / zero-variance mixture or reconstruction | `Correlation = 0` (undefined), other fields finite | The Pearson helper returns `0` for a non-positive or non-finite variance |
| `RunCibersort` samples with different genes, no sample, `permutations < 0`, unknown absolute mode, ν ∉ (0, 1] | `ArgumentException` / `ArgumentOutOfRangeException` | Input validation |
| `RunCibersort` with `permutations = 0` | `PValue = NaN`, `AbsoluteScore = NaN` in relative mode | The script prints 9999 / no absolute column |
| LM22-format TSV malformed (empty / ragged / non-numeric / non-finite), duplicate gene or cell-type name, empty name | `FormatException` | The loader validates the header and every row; quoted fields (`"Gene symbol"`) are unquoted |

### 6.2 Limitations

The deconvolution path is only as strong as its signature matrix. The built-in ESTIMATE signatures are complete (original symbols plus aliases); the `null`-default deconvolution matrix is an illustrative toy, but a real published reference matrix ships out-of-the-box.

**Bundled ABIS-Seq matrix (Monaco 2019, CC BY 4.0).** The ABIS-Seq immune signature matrix of Monaco et al. (2019) — 1296 genes × 17 immune cell types — is bundled as an embedded resource ([Resources/ABIS_sigmatrixRNAseq.tsv](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Resources/ABIS_sigmatrixRNAseq.tsv)) and exposed via `LoadBundledAbisSignatureMatrix()`. The matrix is Table S5 (sheet "ABIS-Seq") of the open-access Cell Reports article, which is published under the Creative Commons Attribution 4.0 (CC BY 4.0) licence — *"© 2019 The Authors. This is an open access article under the CC BY license"* — so it may be redistributed with attribution. Attribution: Monaco G, Lee B, Xu W, et al., *Cell Reports* 26(6):1627–1640.e7, 2019, doi:10.1016/j.celrep.2019.01.041 (the provenance/licence is also recorded in the resource file header). Two gene names that the spreadsheet stored as Excel date serials (`43161`, `43162`) were restored to `MARC2` and `MARCH3` from the authors' repository file.

**LM22 licence (CIBERSORT).** The canonical CIBERSORT signature matrix LM22 (547 genes × 22 cell types) is distributed by Stanford under a non-commercial licence that explicitly forbids redistribution — *"RECIPIENT shall not distribute the Program or transfer it to any other person or organization without prior written permission from STANFORD"* — and is gated behind registration at https://cibersort.stanford.edu. It is therefore **not bundled** in this library (unlike the CC BY 4.0 ABIS matrix above). Callers obtain `LM22.txt` under their own CIBERSORT licence and load it with `LoadSignatureMatrix`. The CIBERSORT algorithm is fully implemented and reproduces R (`e1071`, `preprocessCore`, `set.seed`/`sample`) to the solver tolerance (Section 5.3.C); it was verified with the bundled ABIS matrix, real PBMC data and synthetic matrices — not with LM22 itself.

**LIBSVM licence.** `LibSvmNuSvr.cs` is a port of LIBSVM (3-clause BSD, Chang & Lin); the copyright notice ships as `Resources/LIBSVM_NOTICE.txt` (packed in the NuGet package). The Stanford `CIBERSORT.R`, `preprocessCore` (LGPL) and ESTIMATE (GPL) sources were read only; no code or data of them is part of the repository.

The opt-in `EstimateTumorPurity` transform is calibrated, per Yoshihara et al. (2013), against ABSOLUTE purity on TCGA **Affymetrix** data by nonlinear least squares; it is valid for Affymetrix-derived ESTIMATE scores and should not be applied to RNA-seq-derived scores. It is the caller's responsibility to pass a true ESTIMATE-scale score (e.g. from the ESTIMATE R package); applying it to this library's un-normalised ssGSEA integral would reproduce only the relative `EstimateInfiltration.TumorPurity` value.

## 8. References

1. Yoshihara, K., et al. 2013. Inferring tumour purity and stromal and immune cell admixture from expression data. Nature Communications 4:2612. https://doi.org/10.1038/ncomms3612.
2. Barbie, D. A., et al. 2009. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature 462:108-112. https://doi.org/10.1038/nature08460.
3. Hänzelmann, S., R. Castelo, and J. Guinney. 2013. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics 14:7.
4. Lawson, C. L., and R. J. Hanson. 1995. Solving Least Squares Problems. SIAM Classics in Applied Mathematics.
5. Abbas, A. R., et al. 2009. Deconvolution of blood microarray data identifies cellular activation patterns in systemic lupus erythematosus. PLoS One 4:e6098.
6. Newman, A. M., et al. 2015. Robust enumeration of cell subsets from tissue expression profiles. Nature Methods 12(5):453-457. https://doi.org/10.1038/nmeth.3337.
7. Newman, A. M., et al. 2019. Determining cell type abundance and expression from bulk tissues with digital cytometry. Nature Biotechnology 37(7):773-782. https://doi.org/10.1038/s41587-019-0114-2.
8. Subramanian, A., et al. 2005. Gene set enrichment analysis. Proceedings of the National Academy of Sciences 102(43):15545-15550. https://doi.org/10.1073/pnas.0506580102.
9. Schölkopf, B., A. J. Smola, R. C. Williamson, and P. L. Bartlett. 2000. New support vector algorithms. Neural Computation 12(5):1207-1245. https://doi.org/10.1162/089976600300015565. (ν-SVR dual: Smola & Schölkopf 2004 tutorial eqs 60–62, https://alex.smola.org/papers/2003/SmoSch03b.pdf.)
10. Chen, B., et al. 2018. Profiling Tumor Infiltrating Immune Cells with CIBERSORT. Methods in Molecular Biology 1711:243-259. https://pmc.ncbi.nlm.nih.gov/articles/PMC5895181/.
11. CIBERSORT licence (Stanford University). Non-commercial, no-redistribution terms; registration at https://cibersort.stanford.edu. Verbatim clauses: https://gist.github.com/dhimmel/58dcd9b512e669f20a65ddf73997b733.
12. Monaco, G., B. Lee, W. Xu, et al. 2019. RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types. Cell Reports 26(6):1627-1640.e7. https://doi.org/10.1016/j.celrep.2019.01.041. (Open access, CC BY 4.0; PMC6367568. Bundled ABIS-Seq matrix = Table S5, sheet "ABIS-Seq", `mmc6.xlsx`.)
13. Chang, C.-C., and C.-J. Lin. 2011. LIBSVM: a library for support vector machines. ACM Transactions on Intelligent Systems and Technology 2(3):27. https://www.csie.ntu.edu.tw/~cjlin/libsvm/ (BSD 3-clause; `svm.cpp`: `Solver_NU`, `solve_nu_svr`).
14. Bolstad, B. M., R. A. Irizarry, M. Åstrand, and T. P. Speed. 2003. A comparison of normalization methods for high density oligonucleotide array data based on variance and bias. Bioinformatics 19(2):185-193. (`preprocessCore` `qnorm.c`.)
15. Meyer, D., et al. e1071: Misc Functions of the Department of Statistics (CRAN), `svm(type = "nu-regression")` — the R interface to LIBSVM used by the CIBERSORT script.
