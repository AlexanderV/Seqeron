| Field | Value |
|-------|-------|
| Algorithm Group | Population Genetics |
| Test Unit ID | POP-FST-001 |
| Related Projects | Seqeron |
| Implementation Status | Implemented |
| Last Reviewed | 2026-12-23 |

## 1. Overview

This document covers the F-statistics suite $F_{ST}$, $F_{IS}$, and $F_{IT}$ as used by the repository's population-genetics code. These statistics describe population differentiation and inbreeding by comparing allele-frequency variance or observed versus expected heterozygosity across populations (Wright 1950; Wright 1965; Holsinger and Weir 2009). In this repository, `CalculateFst` implements a two-population Wright variance-based $F_{ST}$ calculation, while `CalculateFStatistics` returns heterozygosity-based $F_{IS}$, $F_{IT}$, and $F_{ST}$ components from per-locus summaries. `CalculatePairwiseFst` lifts the pairwise $F_{ST}$ calculation to a symmetric all-pairs matrix.

## 2. Scientific / Formal Basis

> A = F_ST, B = F_IS, C = F_IT

### 2.A F_ST

#### Domain Context

$F_{ST}$ measures population differentiation attributable to subpopulation structure. In the standard interpretation cited by the repository evidence, $F_{ST} = 0$ corresponds to no differentiation and $F_{ST} = 1$ corresponds to complete differentiation (Wright 1965; Wikipedia "Fixation index").

#### Core Model

Wright's variance-based definition is:

$$
F_{ST} = \frac{\sigma_S^2}{\bar{p}(1-\bar{p})}
$$

where $\bar{p}$ is the population-size-weighted mean allele frequency and $\sigma_S^2$ is the weighted variance among subpopulations (Wright 1965; Wikipedia "Fixation index"). For two populations with sizes $n_1, n_2$ and allele frequencies $p_1, p_2$:

- $\bar{p} = (n_1 p_1 + n_2 p_2) / (n_1 + n_2)$
- $\sigma_S^2 = \bigl(n_1 (p_1 - \bar{p})^2 + n_2 (p_2 - \bar{p})^2\bigr) / (n_1 + n_2)$

When $F_{ST}$ is expressed alongside $F_{IS}$ and $F_{IT}$, the heterozygosity form is:

$$
F_{ST} = 1 - \frac{H_S}{H_T}
$$

where $H_S$ is expected heterozygosity within subpopulations and $H_T$ is expected heterozygosity in the total population (Wikipedia "F-statistics").

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-FST-01 | $0 \leq F_{ST} \leq 1$ | The repository evidence and tests treat Wright's variance-based $F_{ST}$ in this range (Wikipedia "Fixation index"; POP-FST-001 evidence and tests). |
| INV-FST-02 | If the compared populations have identical allele frequencies at every compared locus, then $F_{ST} = 0$ | The among-population variance term $\sigma_S^2$ is zero when each compared locus has the same allele frequency in both populations (Wright 1965; POP-FST-001 tests). |
| INV-FST-03 | For equal-size two-population comparisons where every compared locus has $p_1 = 1$ and $p_2 = 0$, $F_{ST} = 1$ | Each locus contributes $\bar{p} = 0.5$, $\sigma_S^2 = 0.25$, and $\bar{p}(1-\bar{p}) = 0.25$, so the ratio is exactly $1$ (Wright 1965; POP-FST-001 tests). |

#### Comparison with Related Methods

| Aspect | Wright variance-based $F_{ST}$ | Weir-Cockerham $\theta$ |
|--------|-------------------------------|--------------------------|
| Definition basis | Ratio of among-subpopulation variance to total expected heterozygosity (Wright 1965; Wikipedia "Fixation index") | ANOVA variance components with finite-sample correction (Weir and Cockerham 1984; Holsinger and Weir 2009) |
| Statistical role | Direct population-parameter formulation from allele frequencies and population-size weights | Finite-sample estimator for sampled population data |

#### Finite-sample estimators

**Hudson** (Hudson et al. 1992; Bhatia et al. 2013, eq. 10), with $2n_i$ sampled alleles for $n_i$ diploid individuals:

$$
\hat F_{ST} = \frac{\sum_l \left[(p_1-p_2)^2 - \frac{p_1(1-p_1)}{2n_1-1} - \frac{p_2(1-p_2)}{2n_2-1}\right]}{\sum_l \left[p_1(1-p_2)+p_2(1-p_1)\right]}
$$

**Weir & Cockerham (1984)**, eqs. 2–4 with $r = 2$ populations, $\bar n = \sum n_i/r$, $n_c = (r\bar n - \sum n_i^2/(r\bar n))/(r-1)$, $\bar p$ and $\bar h$ the sample-size-weighted allele frequency and observed heterozygosity, $s^2 = \sum n_i (p_i-\bar p)^2/((r-1)\bar n)$:

$$
a = \frac{\bar n}{n_c}\left\{s^2 - \frac{1}{\bar n-1}\left[\bar p(1-\bar p) - \frac{r-1}{r}s^2 - \frac{\bar h}{4}\right]\right\},\;
b = \frac{\bar n}{\bar n-1}\left[\bar p(1-\bar p) - \frac{r-1}{r}s^2 - \frac{2\bar n-1}{4\bar n}\bar h\right],\;
c = \frac{\bar h}{2}
$$

$\theta = \sum a/\sum(a+b+c)$, $F = 1 - \sum c/\sum(a+b+c)$, $f = 1 - \sum c/\sum(b+c)$ (sums over loci).

### 2.B F_IS

#### Domain Context

$F_{IS}$ measures the inbreeding coefficient of an individual relative to its subpopulation by comparing observed heterozygosity with the subpopulation expectation (Wikipedia "F-statistics").

#### Core Model

The heterozygosity-based definition is:

$$
F_{IS} = 1 - \frac{H_I}{H_S}
$$

where $H_I$ is observed heterozygosity and $H_S$ is expected heterozygosity within subpopulations (Wikipedia "F-statistics").

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-FIS-01 | $-1 \leq F_{IS} \leq 1$ | The repository tests assert this range and the evidence file documents that $F_{IS}$ can be negative under excess heterozygosity (Wikipedia "F-statistics"; POP-FST-001 evidence and tests). |
| INV-FIS-02 | $F_{IS}$ may be negative when observed heterozygosity exceeds the within-subpopulation expectation | The definition $1 - H_I / H_S$ becomes negative whenever $H_I > H_S$ (Wikipedia "F-statistics"; POP-FST-001 tests). |

### 2.C F_IT

#### Domain Context

$F_{IT}$ measures the inbreeding coefficient of an individual relative to the total population by comparing observed heterozygosity with the total-population expectation (Wikipedia "F-statistics").

#### Core Model

The heterozygosity-based definition is:

$$
F_{IT} = 1 - \frac{H_I}{H_T}
$$

where $H_I$ is observed heterozygosity and $H_T$ is expected heterozygosity in the total population (Wikipedia "F-statistics"). The partition identity relating the suite is:

$$
(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})
$$

(Wright 1965; Wikipedia "F-statistics").

#### Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-FIT-01 | $-1 \leq F_{IT} \leq 1$ | The POP-FST-001 tests assert this range for the heterozygosity-based implementation, consistent with the cited definition (Wikipedia "F-statistics"). |
| INV-FIT-02 | $(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})$ | Wright's partition identity is algebraic for the heterozygosity definitions and is tested as an exact equality in POP-FST-001. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `[CalculateFst] population1`, `population2` | `IEnumerable<(double AlleleFreq, int SampleSize)>` | required | Per-locus allele frequency and number of diploid individuals, matched by position | Equal non-zero counts; `SampleSize` ≥ 0; frequency in [0, 1] when `SampleSize` > 0 |
| `[CalculateFst], [CalculatePairwiseFst] estimator` | `FstEstimator` | `Wright` | `Wright` or `Hudson` | |
| `[CalculatePairwiseFst] populations` | `IEnumerable<(string PopulationId, IReadOnlyList<(double, int)> Variants)>` | required | Per-population locus lists | As above |
| `[CalculateFStatistics] pop1Name`, `pop2Name` | `string` | required | Labels copied into the result | |
| `[CalculateFStatistics] variantData` | `IEnumerable<(int HetObs1, int N1, int HetObs2, int N2, double AlleleFreq1, double AlleleFreq2)>` | required | Per-locus heterozygote counts, sample sizes, allele frequencies | 0 ≤ `HetObs` ≤ n; genotype counts must exist: an integer allele count c with \|c/(2n) − p\| ≤ 0.0005 such that `HetObs` ≤ min(c, 2n − c) and c − `HetObs` is even (p = 0 or 1: `HetObs` = 0) |
| `[CalculateFStatistics] estimator` | `FStatisticsEstimator` | `Wright` | `Wright` or `WeirCockerham` | |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `[CalculateFst] return value` | `double` | $F_{ST}$; NaN when undefined |
| `[CalculatePairwiseFst] return value` | `double[,]` | Symmetric matrix, zero diagonal (convention) |
| `[CalculateFStatistics] FStatistics.Fst/Fis/Fit` | `double` | Components (θ, f, F for Weir & Cockerham); NaN when the denominator is 0 |

### 3.3 Preconditions and Validation

Violations of the constraints above throw `ArgumentOutOfRangeException`; unequal non-zero locus counts throw `ArgumentException`. A locus with sample size 0 in either population is skipped (Weir & Cockerham also skips mean sample size ≤ 1). Empty input, or no variation (0/0), gives `NaN`, as in scikit-allel and hierfstat.

## 4. Algorithm

### 4.A F_ST

#### High-Level Steps

1. For each compared locus, compute the population-size-weighted mean allele frequency $\bar{p}$.
2. Compute the weighted among-population variance $\sigma_S^2$ for that locus.
3. Compute the expected heterozygosity contribution $\bar{p}(1-\bar{p})$ for that locus.
4. Sum the variance terms and the heterozygosity terms across loci.
5. Return the ratio of the summed variance to the summed heterozygosity (Wright 1965; Wikipedia "Fixation index").

#### Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Pairwise scalar $F_{ST}$ across $L$ compared loci | O(L) | O(1) | One weighted mean, variance, and heterozygosity calculation per compared locus |
| Pairwise $F_{ST}$ matrix across $k$ populations and $L$ compared loci per pair | O(k^2 x L) | O(k^2) | One scalar $F_{ST}$ calculation per unordered population pair |

### 4.B F_IS

#### High-Level Steps

1. Aggregate observed heterozygosity across the provided loci.
2. Aggregate expected heterozygosity within each subpopulation using $2p(1-p)$ for each population and locus.
3. Normalize both aggregates by the total sample count to obtain $H_I$ and $H_S$.
4. Return $1 - H_I/H_S$ (Wikipedia "F-statistics").

#### Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Heterozygosity-based $F_{IS}$ across $L$ loci | O(L) | O(1) | One pass over the supplied locus summaries |

### 4.C F_IT

#### High-Level Steps

1. Aggregate observed heterozygosity across the provided loci.
2. Compute the total-population allele frequency $\bar{p}$ for each locus from the two population frequencies and sample sizes.
3. Aggregate total expected heterozygosity using $2\bar{p}(1-\bar{p})$.
4. Normalize by the total sample count to obtain $H_I$ and $H_T$.
5. Return $1 - H_I/H_T$ and preserve the partition identity with $F_{IS}$ and $F_{ST}$ (Wright 1965; Wikipedia "F-statistics").

#### Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Heterozygosity-based $F_{IT}$ across $L$ loci | O(L) | O(1) | One pass over the supplied locus summaries |

### 4.D Weir & Cockerham for r populations and multi-allelic loci; Nei & Chesser G_ST

`CalculateWeirCockerham(loci)` takes genotypes (locus → population → individual → `(allele1, allele2)`, allele < 0 = missing, an individual with a missing allele is left out of that locus). Per locus, populations without a genotyped individual are dropped; $r$ is the number left, $n_i$ their numbers of individuals, $\bar n = \sum n_i / r$, $n_c = (\sum n_i - \sum n_i^2/\sum n_i)/(r-1)$. For **each allele** $u$: $\tilde p_{i}$ its frequency in population $i$, $\bar p = \sum n_i \tilde p_i/\sum n_i$, $s^2 = \sum n_i(\tilde p_i-\bar p)^2/((r-1)\bar n)$, $\bar h$ = (heterozygous individuals carrying $u$)/$\sum n_i$, and $a, b, c$ as in section 2.A (eqs. 2-4 of Weir & Cockerham 1984, unchanged for $r > 2$). The components are summed over the alleles of a locus (per-locus θ, F, f) and over all analysed loci (overall ratios of sums). A locus with $r < 2$ or $\bar n \le 1$ is skipped and reported as not analysed.

`CalculateNeiGst(loci, estimator)` returns per locus and overall the gene diversities. **Nei & Chesser (1983)** (`NeiChesser1983`, hierfstat `basic.stats`): with $\tilde n$ the harmonic mean of the $n_i$ ($s$ populations), $\bar H_o$ the mean observed heterozygosity, $\overline{\sum p^2}$ the mean over populations of $\sum_u p_{iu}^2$ and $\bar x_u$ the mean allele frequency,

$$ \tilde H_S = \frac{\tilde n}{\tilde n-1}\left[1-\overline{\textstyle\sum p^2}-\frac{\bar H_o}{2\tilde n}\right],\quad \tilde H_T = 1-\sum_u \bar x_u^2+\frac{\tilde H_S}{\tilde n s}-\frac{\bar H_o}{2\tilde n s},\quad D_{ST}=\tilde H_T-\tilde H_S,\quad G_{ST}=D_{ST}/\tilde H_T $$

$D'_{ST}=\frac{s}{s-1}D_{ST}$, $H'_T = \tilde H_S + D'_{ST}$, $G'_{ST}=D'_{ST}/H'_T$ (hierfstat `Fstp`), Jost's $D = D'_{ST}/(1-\tilde H_S)$ (`Dest`), $F_{IS}=1-\bar H_o/\tilde H_S$. Overall values use the means over loci of $H_o, H_S, H_T, D_{ST}, H'_T, D'_{ST}$ (a locus whose statistic is infinite or undefined is left out of that mean); an overall ratio with a zero denominator (e.g. $\tilde H_S = 1$) is NaN, like a per-locus one. `AlleleSampling` (R mmod): $\tilde H_S = \frac{2\tilde n}{2\tilde n-1}\overline{(1-\sum p^2)}$, $\tilde H_T = (1-\sum\bar x_u^2)+\tilde H_S/(2\tilde n s)$ (no observed-heterozygosity term), Hedrick's $G'_{ST}=s D_{ST}/((s H_T-H_S)(1-H_S))$ and Jost's $D=D_{ST}/(1-H_S)\cdot s/(s-1)$.

**Haploid data** (`CalculateWeirCockerhamHaploid`, `CalculateNeiGstHaploid`; hierfstat `wc` / `basic.stats` with `diploid=FALSE`). Weir & Cockerham has two components per allele, b = MSW = Σ n_i p_i(1−p_i)/(N−r) and a = (MSA − MSW)/n_c with MSA = Σ n_i (p_i − p̄)²/(r−1); θ = Σa/Σ(a+b); c, F_IT, F_IS are undefined. Gene diversities: H̃s = ñ/(ñ−1)·(1 − mean Σp²), H̃t = 1 − Σx̄² + H̃s/(ñ·s); H_o, F_IS undefined; the other statistics as above. The mmod allele-sampling form assumes 2ñ gametes and is not offered for haploids.

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs): `CalculateFst`, `CalculatePairwiseFst` (calls `CalculateFst`), `CalculateFStatistics`, record `FStatistics`, enums `FstEstimator`, `FStatisticsEstimator`.

### 5.2 Current Behavior

All multi-locus values are ratios of sums. The `Wright` options are plug-in values (sample frequencies treated as population frequencies, sample-size weights); they are biased for small samples. Hudson and Weir & Cockerham correct for sampling.

### 5.3 Conformance to Theory / Spec

Genotype-level `CalculateWeirCockerham` / `CalculateNeiGst` (2026-12-23, audit A15, A16): 150 random data sets (1-5 loci, 2-5 populations, 2-6 alleles, 3-30 individuals per population and locus, up to 25 % missing genotypes) agree with hierfstat 0.5-11 `wc` (θ, f; max |Δ| 7e-16), scikit-allel 1.3.13 `weir_cockerham_fst` (F, θ, f; 149 data sets to 3e-16; the 150th has a population with no genotype at one locus, which scikit-allel counts in r and hierfstat drops, as here), hierfstat `basic.stats` (Ho, Hs, Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest; max |Δ| 1.5e-15) and R mmod 1.3.3 `Gst_Nei`, `Gst_Hedrick`, `D_Jost` (max |Δ| 2e-15). The two-population summary-count method was cross-checked on 200 random data sets (1–7 loci, 2–59 individuals per population): Weir & Cockerham θ, f, F and Hudson $F_{ST}$ agree with scikit-allel 1.3.13 (max difference 4.4e-16); θ and f agree with hierfstat 0.5-11 `wc` (1e-15).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior |
|------|-------------------|
| Either population sequence empty | `NaN` |
| Every locus fixed for one shared allele | `NaN` (0/0) |
| Identical polymorphic populations | Wright = 0; Hudson and θ slightly negative (sampling correction) |
| Fixed opposite alleles | $F_{ST}$ = 1; $F_{IS}$ = `NaN` ($H_S$ = 0) |
| Excess heterozygosity | $F_{IS}$ < 0 |

### 6.2 Limitations

`CalculateFStatistics` compares two populations at biallelic loci from summary counts; for more populations, multi-allelic loci or genotype input use `CalculateWeirCockerham` (section 4.D). `CalculateNeiGst` takes diploid genotypes; haploid data go to `CalculateNeiGstHaploid`. Loci are matched by position, not by identifier. $F_{ST}$ is not a metric distance.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PopulationGeneticsAnalyzer_FStatistics_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_FStatistics_Tests.cs) - covers the exact-value checks, range checks, pairwise matrix symmetry, monomorphic cases, and negative `Fis` scenarios documented here.
- Test spec: [POP-FST-001.md](../../../tests/TestSpecs/POP-FST-001.md) - defines the POP-FST-001 contract and expected invariants for the suite.
- Evidence: [POP-FST-001-Evidence.md](../../../docs/Evidence/POP-FST-001-Evidence.md) - collects the literature and derivations used by the tests.
- Related algorithms: [Allele_Frequency.md](Allele_Frequency.md), [Hardy_Weinberg_Test.md](Hardy_Weinberg_Test.md), [Diversity_Statistics.md](Diversity_Statistics.md)

## 8. References

1. Wright, S. 1950. Genetical structure of populations. Nature 166. https://doi.org/10.1038/166247a0
2. Wright, S. 1965. The interpretation of population structure by F-statistics with special regard to systems of mating. Evolution 19. https://doi.org/10.2307/2406450
3. Weir, B. S., and C. C. Cockerham. 1984. Estimating F-statistics for the analysis of population structure. Evolution 38. https://doi.org/10.2307/2408641
4. Holsinger, K. E., and B. S. Weir. 2009. Genetics in geographically structured populations: defining, estimating and interpreting FST. Nature Reviews Genetics 10. https://doi.org/10.1038/nrg2611
5. Wikipedia contributors. 2026. Fixation index. Wikipedia. https://en.wikipedia.org/wiki/Fixation_index
6. Wikipedia contributors. 2026. F-statistics. Wikipedia. https://en.wikipedia.org/wiki/F-statistics
7. Bhatia, G., Patterson, N., Sankararaman, S., and A. L. Price. 2013. Estimating and interpreting FST: the impact of rare variants. Genome Research 23:1514–1521.
8. scikit-allel 1.3.13 `allel.stats.fst`; hierfstat 0.5-11 `R/nwc.R` (`wc`).
