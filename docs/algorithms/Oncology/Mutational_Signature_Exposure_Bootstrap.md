# Mutational Signature Exposure Bootstrap Confidence Intervals

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-SIG-003 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

## 1. Overview

This algorithm quantifies the uncertainty of mutational-signature exposures (activities) by the **parametric bootstrap**. Given an observed integer mutational catalog and a set of caller-supplied reference signatures, it repeatedly resamples the catalog, refits each resample to the signatures by non-negative least squares (NNLS), and reports a two-sided percentile confidence interval for each signature's exposure [1][3]. Three resampling schemes are selected by the `resampling` parameter: **fixed-N multinomial** (default, the sigminer scheme [3]), **independent binomial** Binomial(N, pₖ) per channel (the MSA default [1][8]) and **Poisson** Poisson(dₖ) per channel. It is a Monte-Carlo method made reproducible by a fixed seed. It complements the point estimate of ONCO-SIG-002 (`FitSignatures`) [1][2].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A single-base-substitution (SBS) mutational catalog d is a vector of per-channel mutation counts (e.g. 96 trinucleotide channels). Signature *refitting* decomposes d into non-negative contributions x (exposures) of known reference signatures S: minₓ‖S·x − d‖², x ≥ 0 (ONCO-SIG-002). A point estimate alone does not convey how robust each exposure is to sampling noise in a finite mutation count; bootstrap resampling provides that confidence measure [1][2].

### 2.2 Core Model

Let d ∈ ℤ≥0ⁿ be the observed catalog with total N = Σₖ dₖ and per-channel probabilities pₖ = dₖ / N. The parametric bootstrap models the mutations as accumulating by Poisson/multinomial processes per channel [1]. For each replicate b = 1…R, draw a resampled catalog d⁽ᵇ⁾ by the selected scheme, then refit x⁽ᵇ⁾ = argminₓ‖S·x − d⁽ᵇ⁾‖², x ≥ 0 (NNLS) [1]:

- **Multinomial** (default): d⁽ᵇ⁾ ~ Multinomial(N, p) — distribute N mutations over the channels with probabilities pₖ [1][3]. (sigminer realises this as `sample(K, N, replace=TRUE, prob=d/Σd)` then tabulating [3].) The total burden is held fixed at N.
- **Binomial** (MSA default [1][8]): d⁽ᵇ⁾ₖ ~ Binomial(N, pₖ), independently per channel (`np.random.binomial(N, p)`), so "the total mutational burden is no longer fixed" [1]; Var = dₖ(1−pₖ).
- **Poisson**: d⁽ᵇ⁾ₖ ~ Poisson(dₖ), independently per channel; Var = dₖ. This is the per-class Poisson accumulation model Senkin assumes [1]; the MSA code samples the binomial scheme [8].

For signature j, the bootstrap distribution {x⁽ᵇ⁾ⱼ}ᵇ gives the two-sided confidence interval at level c by the **percentile method** [4]:

```
lower_j = Q_j( (1−c)/2 )
upper_j = Q_j( 1 − (1−c)/2 )
```

where Q_j is the empirical quantile of the replicate exposures. For c = 0.95 these are the 2.5th and 97.5th percentiles [1][4]. The point estimate is xⱼ from the NNLS fit of the un-resampled observed catalog d [1][2].

The empirical quantile Q(p) over a sorted sample x₍₀₎ ≤ … ≤ x₍ₙ₋₁₎ uses the type-7 convention with 0-based rank h = p·(n−1) [5]:

```
Q(p) = x₍⌊h⌋₎ + (h − ⌊h⌋)·(x₍⌊h⌋₊₁₎ − x₍⌊h⌋₎)
```

**Presence p-value** (`BootstrapExposurePValues`, sigminer `report_bootstrap_p_value` [3]). With relative exposures
r⁽ᵇ⁾ⱼ = x⁽ᵇ⁾ⱼ / Σᵢ x⁽ᵇ⁾ᵢ and a threshold θ, p is the one-sided one-sample t-test of H₁: mean(rⱼ) > θ, i.e.
P(T_{R−1} > (r̄ⱼ − θ)/(sⱼ/√R)). Where R's `t.test` gives no result (R = 1, constant exposures), p is the share of
replicates with rⱼ < θ. The test treats replicates as independent observations, so p shrinks as R grows.

**Signature-set selection** (`OptimiseSignatureSet`, MSA `optimise_signatures` [8]). With the similarity
s(A) = 1 − ‖d − S_A·x‖₂/‖d‖₂ of the NNLS fit to a set A, *removal* drops the signature with the smallest loss of s while the loss
is below the weak threshold; *addition* adds the signature with the largest gain while the gain exceeds the strong threshold;
*add-remove* alternates both until s stops changing (at most 100 rounds).

**Sum-constrained refit** (`BootstrapRefit.SumConstrainedLeastSquares`, sigminer's default `method = "QP"` [3]): minimise
q(e) = ‖S·e − d/N‖² over e ≥ 0, Σe = 1. On Σe = 1, q(e) = ‖(S − (d/N)·1ᵀ)e‖². For x = s·e, ‖(S − (d/N)·1ᵀ)x‖² + (1ᵀx − 1)² =
s²q + (s − 1)², whose minimum over s is q/(1 + q), increasing in q; one NNLS fit with an extra row of ones therefore gives the minimiser.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Mutations accumulate as independent Poisson/multinomial processes per channel [1] | Resampling variance misestimates true uncertainty; intervals miscalibrated |
| ASM-02 | The supplied reference signatures span the true generating process | NNLS misattributes; bootstrap intervals reflect model misspecification, not just noise |
| ASM-03 | The catalog is given as integer counts (not proportions) | The multinomial sample size N is undefined; resampling cannot proceed |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | All exposures and bounds ≥ 0 | NNLS enforces x ≥ 0 [6]; resampled counts ≥ 0 |
| INV-02 | lower_j ≤ upper_j | (1−c)/2 < 1−(1−c)/2 and Q is monotone in p [4] |
| INV-03 | Determinism for fixed (d, S, R, c, seed, scheme) | RNG seeded from a fixed value |
| INV-04 | One interval per signature, in signature order; PointEstimate_j = NNLS exposure of d (scheme-independent) | by construction [1] |
| INV-05 | N = 0 ⇒ every interval is [0,0] with point 0 (both schemes) | all resamples are zero; NNLS of zero vector is zero |
| INV-06 | All schemes: a channel with observed count 0 resamples to 0 every replicate | p = 0 / λ = 0 |
| INV-07 | p-value of `BootstrapExposurePValues` does not depend on the replicate totals (default denominator) | exposures are divided by their own replicate's total |

### 2.5 Comparison with Related Methods

| Aspect | Multinomial bootstrap (this) | Bayesian credible intervals (sigfit/signeR) |
|--------|------------------------------|---------------------------------------------|
| Uncertainty source | Resampling the observed count vector | Posterior over exposures given a generative model |
| Refit engine | NNLS per replicate | MCMC / variational inference |
| Output | Percentile CI per signature | Posterior credible interval per signature |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| catalog | `IReadOnlyList<int>` | required | Observed per-channel mutation counts | non-null, length = channel count, each ≥ 0 |
| signatures | `IReadOnlyList<IReadOnlyList<double>>` | required | Reference signatures (one channel-vector each) | non-null, ≥ 1, equal-length, non-empty |
| replicates | `int` | 1000 | Number of bootstrap resamples | ≥ 1 |
| confidence | `double` | 0.95 | Two-sided confidence level | in (0, 1) |
| seed | `int` | 42 | RNG seed for resampling | any int; ≥ 0 for a NumPy stream |
| resampling | `BootstrapResampling` | `Multinomial` | Resampling scheme: fixed-N `Multinomial`, per-channel `Poisson`, or independent `Binomial` (MSA) | a defined enum value |
| stream | `RandomStream` | `DotNet` | `System.Random`, or the numbers NumPy draws for the seed: `NumPyRandomState` (MSA `--seed`), `NumPyPcg64` (`default_rng`), `NumPyPcg64Dxsm` | a defined enum value |

`BootstrapExposureReplicates` takes the same parameters without `confidence`, plus `selection` (`SignatureSelection?`, default null = fit all
signatures) and `refit` (`BootstrapRefit`, default NNLS weights). `BootstrapExposurePValues(exposures, thresholds, denominator)`
defaults to the thresholds 0.01, 0.05 and 0.1. `SignatureSelection` defaults to removal with weak = strong = 0.01.

### 3.2 Output / Return Value

`IReadOnlyList<ExposureConfidenceInterval>`, one per signature in signature order:

| Field | Type | Description |
|-------|------|-------------|
| PointEstimate | `double` | NNLS exposure of the observed (un-resampled) catalog |
| Mean | `double` | Mean of the signature's exposure over replicates |
| Lower | `double` | (1−c)/2 percentile of the replicate exposures |
| Upper | `double` | 1−(1−c)/2 percentile of the replicate exposures |
| Confidence | `double` | The confidence level c used |

### 3.3 Preconditions and Validation

Counts are 0-based channel-indexed integers. Validation: null `catalog`/`signatures` (or a null signature vector) → `ArgumentNullException`; empty/ragged signatures, catalog length ≠ channel count, or a negative count → `ArgumentException`; `replicates < 1`, `confidence ∉ (0,1)`, or an undefined `resampling` enum value → `ArgumentOutOfRangeException`. Channel count is taken from the first signature; all signatures must match it.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate inputs (including the `resampling` enum value); compute the observed count vector and N = Σ catalog.
2. Compute the point estimate by NNLS on the observed catalog (`FitSignatures`) — scheme-independent.
3. For each of R replicates: draw d⁽ᵇ⁾ by the selected scheme (Multinomial(N, p) or per-channel Poisson(dₖ)), refit by NNLS, record per-signature exposures.
4. For each signature: compute the mean and the [(1−c)/2, 1−(1−c)/2] type-7 percentiles of its replicate exposures.
5. Return one interval per signature.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Replicate count:** default 1000 (Senkin 2021, Fig. 2); ≥ 100 recommended (sigminer) [1][3].
- **Percentile bounds:** 2.5%/97.5% for the default 95% level [1][4].
- **Quantile estimator:** type-7 linear interpolation [5], via the canonical `StatisticsHelper.SampleQuantileType7` (equals `numpy.percentile`, which MSA uses [8]).
- **Multinomial draw:** NumPy `random_multinomial` — sequential conditional binomials, the last non-empty channel takes the remainder [9].
- **Binomial draw:** NumPy `random_binomial` — inversion for n·min(p,1−p) ≤ 30, BTPE otherwise [9][10].
- **NumPy streams:** `NumPyRandomState` seeds replicate i = 1, 2, … with `SeedSequence([seed, i]).generate_state(1)[0]`, as MSA `run_NNLS.py --seed` [8]; the PCG64 streams use one `Generator` for all replicates.
- **Automatic weak thresholds** (`AutomaticWeakThresholds`, MSA `-W auto`): 0 and 12 log-spaced values between the 5th and 95th percentile of the contributions at which a sample's signature set changes, rounded to 2 significant digits [8].
- **Poisson draw:** NumPy `random_poisson` — multiplication of uniforms [7] for λ < 10, Hörmann PTRS for λ ≥ 10 [9][11]; λ = 0 returns 0.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| BootstrapExposures | O(R·(n + NNLS(n,k))) | O(R·k + n) | sampler cost does not grow with N |
| Percentile (per signature) | O(R log R) | O(R) | one sort of the replicate distribution |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Signatures.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs),
[OncologyAnalyzer.SignatureBootstrapStatistics.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SignatureBootstrapStatistics.cs),
[OncologyAnalyzer.SignatureSetSelection.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SignatureSetSelection.cs);
random streams in [NumPyRandom.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/NumPyRandom.cs)

- `OncologyAnalyzer.BootstrapExposures(catalog, signatures, replicates, confidence, seed, resampling, stream)`: percentile intervals; `resampling` defaults to `Multinomial`.
- `OncologyAnalyzer.BootstrapExposureReplicates(...)`: all replicate exposures, errors and cosines (the list sigminer `sig_fit_bootstrap` returns, unrounded).
- `OncologyAnalyzer.ResampleCatalogs(...)`: the resampled catalogs alone.
- `OncologyAnalyzer.BootstrapExposurePValues(exposures, thresholds, denominator)`: presence p-values.
- `OncologyAnalyzer.OptimiseSignatureSet`, `SignatureRemovalTrajectory`, `SelectFromTrajectory`, `AutomaticWeakThresholds`: MSA signature-set selection.
- `OncologyAnalyzer.BootstrapResampling`: `Multinomial` (default), `Poisson`, `Binomial`.
- `OncologyAnalyzer.ExposureConfidenceInterval`: the per-signature result record.
- Reuses `FitSignatures` (ONCO-SIG-002), `NumPyDistributions` (samplers) and `StatisticsHelper` (`SampleQuantileType7`, `OneSampleTTestPValue`).

### 5.2 Current Behavior

Reference signatures are caller-supplied (Framework status). The point estimate is exactly `FitSignatures(observed).Exposures` and does not depend on the scheme. The samplers return the same variates as NumPy 2.5.3 when fed the same uniform stream. With the default `DotNet` stream the uniforms come from `System.Random`; with a NumPy stream the resampled catalogs equal those of NumPy for the same seed. This is not a search/matching unit, so the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Multinomial (N = Σ catalog, pₖ = dₖ/N) [3], independent binomial [1][8] and Poisson(dₖ) [1] resampling.
- NumPy samplers: inversion/BTPE binomial, multiplication/PTRS Poisson [9].
- NNLS refit per replicate [1].
- Percentile confidence interval [(1−c)/2, 1−(1−c)/2]; 2.5%/97.5% at 95% [1][4].
- Point estimate = NNLS fit of the observed catalog [1][2].
- Default 1000 replicates [1].
- NumPy `SeedSequence`, `PCG64`, `PCG64DXSM`, MT19937 and the `Generator` / `RandomState` samplers [9].
- sigminer `sig_fit_bootstrap` with `method = "QP"` or `"NNLS"`, and `report_bootstrap_p_value` [3].
- MSA `--optimise_signatures` with its three strategies, thresholds and `-W auto` [8].

**Intentionally simplified:** none.

**Not implemented:**

- MSA's other bootstrap options (`classic` row resampling, `bootstrap_residuals`, `multinomial_weight`, Poisson(1) weights) [8] and the Gaussian noise used by MSA to simulate data [1].
- sigminer's `SA`, `likelihood` and `lrt` fits, `auto_reduce` and `rel_threshold` [3].
- Bayesian credible intervals; **users should rely on:** sigfit or signeR.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Type-7 quantile convention | Assumption | Sets exact bound values | accepted | R/NumPy default; ASM not in §2.3 (it is a quantile-estimator choice), see Evidence Assumption 1 |
| 2 | Fixed default seed 42 | Assumption | Reproducibility | accepted | sources prescribe no seed; deterministic cases are seed-independent |
| 3 | Relative exposures in the p-value use each replicate's own total | Deviation | Same result as sigminer when all replicates have the same total (its default QP fits); different otherwise | accepted | sigminer 2.4.1 computes `x / colSums(x)` on a signatures × replicates matrix, which divides by another replicate's total; `RelativeExposureDenominator.SigminerRecycled` reproduces it |
| 4 | Start signatures of the addition strategies | Assumption | Signatures have no names here | accepted | MSA starts from SBS1 and SBS5 if present, else the first signature; pass their indices in `StartSignatures` |
| 5 | Order of removal among signatures with zero weight | Deviation | None on the result for a weak threshold > 0 | accepted | their contributions are ±1e-16, so MSA's order follows rounding; at a weak threshold of exactly 0 it may drop some of them |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| N = 0 (all-zero catalog) | All intervals [0,0], point/mean 0 | empty multinomial / all Poisson means 0 ⇒ zero resamples ⇒ NNLS(0)=0 (INV-05) |
| Single non-zero channel (Multinomial) | Every replicate exposure = point estimate; lower=upper=mean=point | multinomial over one outcome is deterministic |
| Single non-zero channel (Poisson) | Interval has positive width centred near the point estimate | variance = mean |
| Single non-zero channel (Binomial) | As Multinomial: every replicate equals the observed catalog | Binomial(N, 1) = N |
| Zero-count channel (Poisson) | That channel/signature is 0 in every replicate | Poisson(0) = 0 (INV-06) |
| replicates = 1 | lower = upper = mean = the single replicate exposure | percentile of a 1-element sample |
| Always-zero signature | p = 1 for every θ > 0 | sigminer: t = −∞ |
| Selection with at least as many signatures as channels | The kept set may differ from MSA's | the NNLS solution is not unique |
| null / ragged / mismatched / negative input / undefined scheme | Argument*Exception per §3.3 | input contract |

### 6.2 Limitations

Confidence intervals are conditional on the supplied signature set (ASM-02): an incomplete or wrong reference panel yields tight but biased intervals. The parametric bootstrap assumes per-channel Poisson/multinomial independence (ASM-01); over-dispersed or correlated processes are not modelled. The method requires integer counts, not proportions (ASM-03).

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
int[] catalog = { 30, 10, 0, 5 };
var signatures = new IReadOnlyList<double>[]
{
    new double[] { 1, 0, 0, 0 },   // signature A
    new double[] { 0, 1, 0, 1 },   // signature B
};

// Default fixed-N multinomial scheme:
var intervals = OncologyAnalyzer.BootstrapExposures(
    catalog, signatures, replicates: 1000, confidence: 0.95, seed: 42);

// Per-channel Poisson(observed); total burden not fixed (use .Binomial for the MSA default):
var poissonIntervals = OncologyAnalyzer.BootstrapExposures(
    catalog, signatures, replicates: 1000, confidence: 0.95, seed: 42,
    resampling: OncologyAnalyzer.BootstrapResampling.Poisson);

// intervals[0].PointEstimate == FitSignatures(catalog).Exposures[0]
// intervals[0].Lower <= intervals[0].Upper, both >= 0
```

**Numerical / biological walk-through:**

For catalog `[10]` and signature `[[1.0]]`: N = 10, p = [1]. Every multinomial draw assigns all 10 mutations to the single channel ⇒ d⁽ᵇ⁾ = [10] for all b. NNLS of [10] onto [[1.0]] gives exposure 10. The bootstrap distribution is the constant {10}, so lower = upper = mean = point = 10 at any confidence level.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_BootstrapExposures_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_BootstrapExposures_Tests.cs) — covers INV-01…INV-05
- Tests: [OncologyAnalyzer_SignatureBootstrapStatistics_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureBootstrapStatistics_Tests.cs), [OncologyAnalyzer_NumPyStreams_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_NumPyStreams_Tests.cs), [NumPyRandom_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Core/NumPyRandom_Tests.cs)
- Evidence: [ONCO-SIG-003-Evidence.md](../../../docs/Evidence/ONCO-SIG-003-Evidence.md)
- Related algorithms: [Mutational_Signature_Fitting](./Mutational_Signature_Fitting.md) (ONCO-SIG-002); [SBS96_Trinucleotide_Context_Catalog](./SBS96_Trinucleotide_Context_Catalog.md) (ONCO-SIG-001)

## 8. References

1. Senkin S. 2021. MSA: reproducible mutational signature attribution with confidence based on simulations. *BMC Bioinformatics* 22:540. https://pmc.ncbi.nlm.nih.gov/articles/PMC8567580/
2. Huang X., Wojtowicz D., Przytycka T.M. 2018. Detecting presence of mutational signatures in cancer with confidence. *Bioinformatics* 34(2):330–337. https://academic.oup.com/bioinformatics/article/34/2/330/4209996
3. Wang S. et al. sigminer `sig_fit_bootstrap`. https://shixiangwang.github.io/sigminer-doc/sigfit.html ; source https://raw.githubusercontent.com/ShixiangWang/sigminer/master/R/sig_fit_bootstrap.R
4. Efron B. 1979. Bootstrap Methods: Another Look at the Jackknife. *Annals of Statistics* 7(1):1–26. https://doi.org/10.1214/aos/1176344552
5. Hyndman R.J., Fan Y. 1996. Sample Quantiles in Statistical Packages. *The American Statistician* 50(4):361–365. https://doi.org/10.1080/00031305.1996.10473566
6. Lawson C.L., Hanson R.J. 1974. Solving Least Squares Problems, Ch. 23 (NNLS). https://en.wikipedia.org/wiki/Non-negative_least_squares
7. Knuth D.E. 1997. *The Art of Computer Programming*, Vol. 2: Seminumerical Algorithms, §3.4.1 (Poisson deviate generation). https://en.wikipedia.org/wiki/Poisson_distribution#Random_variate_generation
8. Senkin S. MSA source, `bin/run_NNLS.py`, `bin/common_methods.py`. https://gitlab.com/s.senkin/MSA
9. NumPy `random/src/distributions/distributions.c`. https://github.com/numpy/numpy
10. Kachitvichyanukul V., Schmeiser B.W. 1988. Binomial random variate generation. *CACM* 31(2):216–222.
11. Hörmann W. 1993. The transformed rejection method for generating Poisson random variables. *Insurance: Mathematics and Economics* 12:39–45.
