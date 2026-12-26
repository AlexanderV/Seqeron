# Mutational Signature Exposure Bootstrap Confidence Intervals

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-SIG-003 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-25 |

## 1. Overview

This algorithm quantifies the uncertainty of mutational-signature exposures (activities) by the **parametric bootstrap**. Given an observed integer mutational catalog and a set of caller-supplied reference signatures, it repeatedly resamples the catalog, refits each resample to the signatures by non-negative least squares (NNLS), and reports a two-sided percentile confidence interval for each signature's exposure [1][3]. The resampling scheme is selected by the `resampling` parameter: **fixed-N multinomial** (default, the sigminer scheme [3]), **independent binomial** Binomial(N, pₖ) per channel (the MSA default [1][8]), **Poisson** Poisson(dₖ) per channel, and four further schemes of MSA that resample channels or residuals (§2.2). It is a Monte-Carlo method made reproducible by a fixed seed. It complements the point estimate of ONCO-SIG-002 (`FitSignatures`) [1][2].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A single-base-substitution (SBS) mutational catalog d is a vector of per-channel mutation counts (e.g. 96 trinucleotide channels). Signature *refitting* decomposes d into non-negative contributions x (exposures) of known reference signatures S: minₓ‖S·x − d‖², x ≥ 0 (ONCO-SIG-002). A point estimate alone does not convey how robust each exposure is to sampling noise in a finite mutation count; bootstrap resampling provides that confidence measure [1][2].

### 2.2 Core Model

Let d ∈ ℤ≥0ⁿ be the observed catalog with total N = Σₖ dₖ and per-channel probabilities pₖ = dₖ / N. The parametric bootstrap models the mutations as accumulating by Poisson/multinomial processes per channel [1]. For each replicate b = 1…R, draw a resampled catalog d⁽ᵇ⁾ by the selected scheme, then refit x⁽ᵇ⁾ = argminₓ‖S·x − d⁽ᵇ⁾‖², x ≥ 0 (NNLS) [1]:

- **Multinomial** (default): d⁽ᵇ⁾ ~ Multinomial(N, p) — distribute N mutations over the channels with probabilities pₖ [1][3]. (sigminer realises this as `sample(K, N, replace=TRUE, prob=d/Σd)` then tabulating [3].) The total burden is held fixed at N.
- **Binomial** (MSA default [1][8]): d⁽ᵇ⁾ₖ ~ Binomial(N, pₖ), independently per channel (`np.random.binomial(N, p)`), so "the total mutational burden is no longer fixed" [1]; Var = dₖ(1−pₖ).
- **Poisson**: d⁽ᵇ⁾ₖ ~ Poisson(dₖ), independently per channel; Var = dₖ. This is the per-class Poisson accumulation model Senkin assumes [1]; the MSA code samples the binomial scheme [8].

The other values of MSA's `--bootstrap_method` [8] do not resample mutations. With n channels:

- **PoissonWeights** (`poisson`): d⁽ᵇ⁾ₖ = dₖ·wₖ, wₖ ~ Poisson(1). Mean dₖ, but Var = dₖ² instead of dₖ; a channel is 0 with probability e⁻¹.
- **Channels** (`classic`): d⁽ᵇ⁾ₖ = d_{i(k)}, i(k) uniform over the channels.
- **MultinomialWeights** (`multinomial_weight`): the counts dₖ, repeated Multinomial(n, 1/n) times and shuffled. The same distribution as **Channels**, from other random numbers.
- **Residuals** (`bootstrap_residuals`): d⁽ᵇ⁾ₖ = max(0, fₖ + r_{i(k)}) with the fit f = S·x and the residuals r = d − f.

**Channels** and **MultinomialWeights** presume exchangeable channels (MSA: "i.i.d. assumption"). E[d⁽ᵇ⁾ₖ] is then the mean of d for every k, so the replicates of a
mutational catalog scatter around a flat catalog, and their exposures say nothing about the uncertainty of the observed fit. For intervals use **Binomial**, **Multinomial** or **Poisson**.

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

**Likelihood fits** (sigminer 2.4.1 `R/sig_fit_refit.R` [3]). For a set A of signatures let e(A) be the sum-constrained fit, p(A) = S_A·e(A) (equal channels for the empty set) and
ℓ(A) = Σₖ dₖ·ln max(pₖ(A), 1e−12).

- `BootstrapRefit.LikelihoodStepwise` (`method = "likelihood"`, after MuSiCal [12]): start with all signatures; drop the member with the smallest loss of ℓ while the loss is below `LikelihoodToKeep` (8); add
  the outsider with the largest gain if that is at least `LikelihoodToAdd` (8); repeat until nothing changes, at most 64 rounds. sigminer states that 8 is its own calibration, not a published constant.
- `BootstrapRefit.LikelihoodRatioMinimalSet` (`method = "lrt"`, after PASA [13]): signature j is *present* if the test statistic 2(ℓ(all) − ℓ(all∖j)) has P(χ²₁ > ·) < α (`Significance`, 0.01). Among the subsets of the
  present signatures, by increasing size, take the first one A with P(χ²_{K−|A|} > 2(ℓ(all) − ℓ(A))) ≥ α from which no member can be left out at level α; if there is none, all present signatures. With more than 12
  present signatures only the nested sets of one greedy pass are tried.

**Options of both least-squares and likelihood fits** (`SigminerFitOptions`): `RelativeThreshold` sets exposures of at most that share of the total to 0 and does not rescale the others. `AutoReduce` (least squares only):
if the cosine similarity of fit and catalog is below 0.95, signatures with a share below 0.001 are left out and the rest is fitted again; the search goes on with 0.011, 0.021, … 0.501 while a step gains at least 0.01 of
similarity. Without some of its signatures a least-squares fit gains next to nothing (at most 6e−5 in 4 688 reductions), so in practice the option drops exposures below 0.1 %.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Mutations accumulate as independent Poisson/multinomial processes per channel [1] | Resampling variance misestimates true uncertainty; intervals miscalibrated |
| ASM-02 | The supplied reference signatures span the true generating process | NNLS misattributes; bootstrap intervals reflect model misspecification, not just noise |
| ASM-03 | The catalog carries a mutation count, i.e. its own sum is the number of mutations drawn. The integer overloads take counts; the `double` overloads take a catalog that need not be whole (a normalised or rescaled one) and draw its sum truncated towards zero, as MSA and SigProfiler do | A catalog of proportions summing to 1 resamples a single mutation, and one summing to less than 1 resamples to all zeros |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | All exposures and bounds ≥ 0 | NNLS enforces x ≥ 0 [6]; resampled counts ≥ 0 |
| INV-02 | lower_j ≤ upper_j | (1−c)/2 < 1−(1−c)/2 and Q is monotone in p [4] |
| INV-03 | Determinism for fixed (d, S, R, c, seed, scheme) | RNG seeded from a fixed value |
| INV-04 | One interval per signature, in signature order; PointEstimate_j = NNLS exposure of d (scheme-independent) | by construction [1] |
| INV-05 | N = 0 ⇒ every interval is [0,0] with point 0 (every scheme) | all resamples are zero; NNLS of zero vector is zero |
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
| resampling | `BootstrapResampling` | `Multinomial` | Resampling scheme: fixed-N `Multinomial`, per-channel `Poisson`, independent `Binomial` (MSA), or `PoissonWeights`, `MultinomialWeights`, `Channels`, `Residuals` (MSA) | a defined enum value; `ResampleCatalogs` refuses `Residuals` |
| stream | `RandomStream` | `DotNet` | `System.Random`, or the numbers NumPy draws for the seed: `NumPyRandomState` (MSA `--seed`), `NumPyPcg64` (`default_rng`), `NumPyPcg64Dxsm` | a defined enum value |

`BootstrapExposureReplicates` takes the same parameters without `confidence`, plus `selection` (`SignatureSelection?`, default null = fit all
signatures), `refit` (`BootstrapRefit`, default NNLS weights) and `fitOptions` (`SigminerFitOptions?`, default null = sigminer's defaults, which change nothing).
`RefitExposures(catalog, signatures, refit, fitOptions)` applies one such fit to one catalog; its default is `SumConstrainedLeastSquares`. `BootstrapExposurePValues(exposures, thresholds, denominator)`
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

Counts are 0-based channel-indexed integers. Validation: null `catalog`/`signatures` (or a null signature vector) → `ArgumentNullException`; empty/ragged signatures, catalog length ≠ channel count, or a negative count → `ArgumentException`; `replicates < 1`, `confidence ∉ (0,1)`, an undefined enum value, or a `RelativeThreshold` or `Significance` outside [0, 1] → `ArgumentOutOfRangeException`; `AutoReduce` with a likelihood fit → `ArgumentException` (sigminer stops as well). Channel count is taken from the first signature; all signatures must match it.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate inputs (including the `resampling` enum value); compute the observed count vector and N = Σ catalog.
2. Compute the point estimate by NNLS on the observed catalog (`FitSignatures`) — scheme-independent.
3. For each of R replicates: draw d⁽ᵇ⁾ by the selected scheme (§2.2: `Multinomial`, `Binomial`, `Poisson`, `PoissonWeights`, `MultinomialWeights`, `Channels` or `Residuals`), refit by the selected method (NNLS by default), record per-signature exposures.
4. For each signature: compute the mean and the [(1−c)/2, 1−(1−c)/2] type-7 percentiles of its replicate exposures.
5. Return one interval per signature.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Replicate count:** default 1000 (Senkin 2021, Fig. 2); ≥ 100 recommended (sigminer) [1][3].
- **Percentile bounds:** 2.5%/97.5% for the default 95% level [1][4].
- **Quantile estimator:** type-7 linear interpolation [5], via the canonical `StatisticsHelper.SampleQuantileType7` (equals `numpy.percentile`, which MSA uses [8]).
- **Multinomial draw:** NumPy `random_multinomial` — sequential conditional binomials, the last non-empty channel takes the remainder [9].
- **Binomial draw:** NumPy `random_binomial` — inversion for n·min(p,1−p) ≤ 30, BTPE otherwise [9][10].
- **NumPy streams:** `NumPyRandomState` seeds replicate i = 1, 2, … with `SeedSequence([seed, i]).generate_state(1)[0]`, as MSA `run_NNLS.py --seed` [8]; the PCG64 streams use one `Generator` for all replicates.
  The numbers are those of a table with one sample. In a larger table MSA goes on with the same generator, so only the first sample gets them; `Channels` and `Residuals` draw one set of rows for the whole table, so every sample does; `PoissonWeights` draws row by row over all samples, so none does.
- **Channel indices and shuffling:** NumPy `choice(n, n)` — bounded integers, by masked rejection for `RandomState` and Lemire's multiplication for `Generator` — and `shuffle` [9].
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
[OncologyAnalyzer.SignatureSetSelection.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SignatureSetSelection.cs),
[OncologyAnalyzer.SigminerFits.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SigminerFits.cs);
random streams in [NumPyRandom.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/NumPyRandom.cs)

- `OncologyAnalyzer.BootstrapExposures(catalog, signatures, replicates, confidence, seed, resampling, stream)`: percentile intervals; `resampling` defaults to `Multinomial`.
  Catalog and signatures can have channel labels (`Sbs96CatalogBuild.Catalog`, `ReadSignatureMatrix`; F176): the channels are aligned by label and resampled in ordinal order of the labels, the order of the COSMIC files.
- `OncologyAnalyzer.BootstrapExposureReplicates(...)`: all replicate exposures, errors and cosines (the list sigminer `sig_fit_bootstrap` returns, unrounded). It and `RefitExposures` also take labelled catalogs and signatures.
- `OncologyAnalyzer.ResampleCatalogs(...)`: the resampled catalogs alone; `ResampleResiduals(catalog, fitted, ...)` for the residual scheme, which needs a fit.
- `OncologyAnalyzer.RefitExposures(catalog, signatures, refit, fitOptions)`: one fit as sigminer `sig_fit(type = "absolute")`, unrounded.
- `OncologyAnalyzer.BootstrapExposurePValues(exposures, thresholds, denominator)`: presence p-values.
- `OncologyAnalyzer.OptimiseSignatureSet`, `SignatureRemovalTrajectory`, `SelectFromTrajectory`, `AutomaticWeakThresholds`: MSA signature-set selection.
- `OncologyAnalyzer.BootstrapResampling`: `Multinomial` (default), `Poisson`, `Binomial`, `PoissonWeights`, `MultinomialWeights`, `Channels`, `Residuals`.
- `OncologyAnalyzer.ExposureConfidenceInterval`: the per-signature result record.
- Reuses `FitSignatures` (ONCO-SIG-002), `NumPyDistributions` (samplers) and `StatisticsHelper` (`SampleQuantileType7`, `OneSampleTTestPValue`, `RegularizedGammaQ`).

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
- sigminer `sig_fit` and `sig_fit_bootstrap` with `method = "QP"`, `"NNLS"`, `"likelihood"` or `"lrt"`, `auto_reduce`, `rel_threshold`, and `report_bootstrap_p_value` [3].
- All six values of MSA `--bootstrap_method`, with the numbers of `run_NNLS.py --seed` [8].
- MSA `--optimise_signatures` with its three strategies, thresholds and `-W auto` [8].

**Intentionally simplified:** none.

**Not implemented:**

- The Gaussian noise used by MSA to simulate data [1].
- sigminer's `method = "SA"` [3]: simulated annealing on the objective that `SumConstrainedLeastSquares` minimises exactly.
- Bayesian credible intervals; **users should rely on:** sigfit or signeR.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Type-7 quantile convention | Assumption | Sets exact bound values | accepted | R/NumPy default; ASM not in §2.3 (it is a quantile-estimator choice), see Evidence Assumption 1 |
| 2 | Fixed default seed 42 | Assumption | Reproducibility | accepted | sources prescribe no seed; deterministic cases are seed-independent |
| 3 | Relative exposures in the p-value use each replicate's own total | Deviation | Same result as sigminer when all replicates have the same total (its default QP fits); different otherwise | accepted | sigminer 2.4.1 computes `x / colSums(x)` on a signatures × replicates matrix, which divides by another replicate's total; `RelativeExposureDenominator.SigminerRecycled` reproduces it |
| 4 | Start signatures of the addition strategies | Assumption | Signatures have no names here | accepted | MSA starts from SBS1 and SBS5 if present, else the first signature; pass their indices in `StartSignatures` |
| 5 | Order of removal among signatures with zero weight | Deviation | None on the result for a weak threshold > 0 | accepted | their contributions are ±1e-16, so MSA's order follows rounding; at a weak threshold of exactly 0 it may drop some of them |
| 6 | `LikelihoodStepwise`: order in which signatures without weight are left out | Deviation | Rarely another set than sigminer's (1 of 4 200 random catalogs) | accepted | leaving such a signature out costs exactly nothing; sigminer compares costs of ±1e−13 left by the rounding of quadprog, here the first one in the order of the input goes first. With its costs rounded to 9 decimals sigminer gives the result of this implementation |
| 7 | Linearly dependent signatures in the sum-constrained and likelihood fits | Deviation | sigminer stops (QP) or takes the set as infinitely unlikely (likelihood, lrt) | accepted | quadprog needs a positive definite matrix; NNLS does not |
| 8 | Residuals with a sigminer fit | Assumption | sigminer has no residual bootstrap | accepted | the residuals are those of the chosen fit; with both NNLS methods those of the plain NNLS weights, as in MSA |
| 9 | Exposures are not rounded | Deviation | sigminer rounds them to 6 decimals, inside `auto_reduce` as well | accepted | |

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
| Two signatures that can replace each other (`LikelihoodRatioMinimalSet`) | Neither is present; the exposure goes to the others | each presence test keeps the other one |
| Catalog and signatures without a common channel | All exposures 0 with the NNLS fits, also with `AutoReduce` | NNLS; sigminer stops at the undefined cosine similarity |
| null / ragged / mismatched / negative input / undefined scheme | Argument*Exception per §3.3 | input contract |

### 6.2 Limitations

Confidence intervals are conditional on the supplied signature set (ASM-02): an incomplete or wrong reference panel yields tight but biased intervals. The parametric bootstrap assumes per-channel Poisson/multinomial independence (ASM-01); over-dispersed or correlated processes are not modelled. The catalog must carry a mutation count: a vector of proportions resamples one mutation (ASM-03).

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
- Tests against stored output of MSA and sigminer: [OncologyAnalyzer_SignatureRefitOracle_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureRefitOracle_Tests.cs); generators in [TestData/Oncology](../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Oncology/README.md)
- Tests: [OncologyAnalyzer_SignatureChainOracle_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureChainOracle_Tests.cs) — the interval and the presence decision at the end of the chain that starts at called variants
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
12. Jin H. et al. 2024. Accurate and sensitive mutational signature analysis with MuSiCal. *Nature Genetics* 56:541–552. https://doi.org/10.1038/s41588-024-01659-0 (cited by sigminer for `method = "likelihood"`; not opened)
13. Jiang N., Wu Y., Rozen S.G. 2025. Benchmarking 13 tools for mutational signature attribution, including a new and improved algorithm. *Briefings in Bioinformatics* 26(1):bbaf042. https://doi.org/10.1093/bib/bbaf042 (cited by sigminer for `method = "lrt"`; not opened)
