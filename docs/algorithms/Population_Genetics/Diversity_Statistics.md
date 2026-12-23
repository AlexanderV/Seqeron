# Diversity Statistics

| Field | Value |
|-------|-------|
| Algorithm Group | Population Genetics |
| Test Unit ID | POP-DIV-001 |
| Related Projects | N/A |
| Implementation Status | Implemented (complete deletion; per-site available case) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Diversity statistics summarize how much sequence variation is present within a sample of aligned sequences.[1][2][3] This document covers nucleotide diversity (`pi`), Watterson's theta (`theta_W`), Tajima's D, and the two heterozygosity fields returned by the repository's `DiversityStatistics` record.[1][2][3][4] In the repository, `PopulationGeneticsAnalyzer.CalculateDiversityStatistics(...)` computes all of these deterministic summary statistics from one aligned sequence set.[6][7][8]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

These statistics quantify different aspects of within-population sequence variation and are commonly used to study mutation, neutrality, and population history.[1][2][3] Nucleotide diversity averages pairwise sequence differences, Watterson's theta rescales the number of segregating sites by the harmonic number `a_n`, and Tajima's D compares the two estimators to detect departures from the neutral model.[1][2][3]

### 2.2 Core Model

Nucleotide diversity is the average number of nucleotide differences per site between all unordered sequence pairs:[1][5]

$$
\pi = \frac{\sum_{i<j} d_{ij}}{\binom{n}{2} L}
$$

where `d_ij` is the number of differing positions between sequences `i` and `j`, `n` is the number of sequences, and `L` is the number of analysed sites.[1][5]

**Missing data (complete deletion).** A column is analysed only when every sequence has a determined state there: A, C, G, T (U read as T, case-insensitive) or a digit allele code. A gap, `N`, IUPAC ambiguity code or any other character in any sequence removes the column from `L`, `S`, `\hat{k}` and heterozygosity alike, so that all statistics refer to the same sites and the same `n` (Tajima's D assumes this). This is `ape::dist.dna(pairwise.deletion = FALSE)`, the default of `pegas::nuc.div`.[9]

Watterson's theta is the per-site estimator based on the number of segregating sites `S`:[2][5]

$$
	heta_W = \frac{S}{a_n L}
$$

with

$$
a_n = \sum_{i=1}^{n-1} \frac{1}{i}
$$

The unnormalized Watterson estimate used inside Tajima's D is `S / a_1`.[2][3][5]

Tajima's D compares the average number of pairwise differences `\hat{k}` with the Watterson estimate:[3][5]

$$
D = \frac{\hat{k} - \frac{S}{a_1}}{\sqrt{e_1 S + e_2 S(S-1)}}
$$

where `\hat{k}` is the average number of pairwise differences per pair of sequences, not the per-site value `\pi`.[3][5][6][8] The variance terms use the standard constants

$$
a_1 = \sum_{i=1}^{n-1} \frac{1}{i}, \quad a_2 = \sum_{i=1}^{n-1} \frac{1}{i^2}
$$

$$
b_1 = \frac{n+1}{3(n-1)}, \quad b_2 = \frac{2(n^2+n+3)}{9n(n-1)}
$$

$$
c_1 = b_1 - \frac{1}{a_1}, \quad c_2 = b_2 - \frac{n+2}{a_1 n} + \frac{a_2}{a_1^2}
$$

$$
e_1 = \frac{c_1}{a_1}, \quad e_2 = \frac{c_2}{a_1^2 + a_2}
$$

Negative Tajima's D indicates an excess of rare alleles relative to the neutral expectation, whereas positive Tajima's D indicates a deficit of rare alleles.[3][5][6] The original document also noted the common rule of thumb that values beyond approximately `+/-2` are often treated as notable departures from neutrality.[5]

Expected heterozygosity, or basic gene diversity, is:[4][5]

$$
H_e = 1 - \sum_{i=1}^{m} f_i^2
$$

Nei's unbiased gene diversity rescales that quantity by `n/(n-1)`:[4]

$$
\hat{H} = \frac{n}{n-1}\left(1 - \sum_i p_i^2\right)
$$

Averaged over sites, Nei's unbiased gene diversity of a haploid sample is identical to `pi`. Observed heterozygosity (the fraction of heterozygous individuals) is a different quantity that needs genotypes; it is undefined for haploid sequences.[9][10]

Tajima's D is 0/0, hence undefined, when `S = 0`, and when `n < 4`: for `n = 2` and `n = 3` the constants `e_1` and `e_2` are identically zero.[9]

The two P-values follow Tajima (1989) as implemented in `pegas::tajima.test`: `2 Φ(-|D|)`, and the two-sided probability under a beta distribution with shapes fitted so that `D` ranges over `[D_min, D_max]`, `D_min = (2/n - 1/a_1)/sqrt(e_2)`, `D_max = ((n+1)/(2n) - 1/a_1)/sqrt(e_2)`.[9]

**Missing data (available case, `MissingDataHandling.AvailableCase`).** Every column with at least one determined allele is analysed. With `n_i` determined and `k_i` distinct alleles at column `i`, `c_i` the allele counts and `L` the number of analysed columns:

$$
\pi = \frac{\sum_i d_i}{\sum_i \binom{n_i}{2}}, \qquad d_i = \binom{n_i}{2} - \sum_a \binom{c_{ia}}{2}
$$

(pixy; Korunes and Samuk 2021).[11] This is a ratio of sums, not the mean of the per-column ratios. Watterson's theta and Tajima's D follow Bailey, Stevison and Samuk (2025) as implemented in pixy 2.2.6:[12]

$$
\theta_W = \frac{1}{L}\sum_i \frac{k_i - 1}{a_1(n_i)}, \qquad
D = \frac{\hat{k} - \sum_i (k_i-1)/a_1(n_i)}{\sqrt{e_1 s + e_2 s (s-1)}}
$$

with `\hat{k} = sum_i d_i / C(n_i, 2)` (the per-column mean differences of `scikit-allel`'s `mean_pairwise_difference`), `s = sum_i (k_i - 1)` the minimum number of mutations (Tajima 1996; equal to `S` for biallelic data) and `e_1`, `e_2` evaluated once at `n = round(sum_i n_i / L)`. `D` is `NaN` when `s = 0` or that rounded `n` is below 4 (pixy only excludes `n < 2`; at `n = 2, 3` the constants are zero). Gene diversity (and its `n/(n-1)` form) is averaged over the columns with at least two determined alleles. No P-value is defined: the Tajima (1989) null distributions assume a single `n`.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `pi >= 0` and `theta_W >= 0` | Both are normalized counts of differences or segregating sites.[1][2][5] |
| INV-02 | `pi = 0` for identical sequences | Every pairwise difference count `d_ij` is zero.[1][6] |
| INV-03 | `theta_W = 0` when `S = 0` | The numerator in Watterson's estimator is the number of segregating sites.[2][6] |
| INV-04 | `D = 0` when `\hat{k} = S / a_1` | Tajima's numerator is the difference between those two estimators.[3][5][6] |
| INV-05 | `\hat{H} = \frac{n}{n-1} H_e` for haploid per-site allele frequencies when `n > 1` | This is Nei's unbiased correction.[4][6] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Description | Constraints |
|------|------|-------------|-------------|
| `[CalculateNucleotideDiversity / CalculateDiversityStatistics] sequences` | `IEnumerable<IReadOnlyList<char>>` | Aligned sequences | Equal length, non-null (else `ArgumentException`) |
| `[same, overload] missingData` | `MissingDataHandling` | `CompleteDeletion` (default) or `AvailableCase` | Defined value (else `ArgumentOutOfRangeException`) |
| `[CalculateWattersonTheta] segregatingSites, sampleSize, sequenceLength` | `int` | `S`, `n`, `L` | Non-negative (else `ArgumentOutOfRangeException`) |
| `[CalculateTajimasD / TestTajimasD] averagePairwiseDifferences` | `double` | `\hat{k}` (not per site) | Non-negative |
| `[CalculateTajimasD / TestTajimasD] segregatingSites, sampleSize` | `int` | `S`, `n` | Non-negative |
| `[CalculateObservedHeterozygosity] genotypeCalls` | `IEnumerable<IReadOnlyList<int>>` | Allele indices per individual | Calls with a negative (missing) allele are excluded |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `NucleotideDiversity` | `double` | `pi` per analysed site |
| `WattersonTheta` | `double` | `theta_W` per analysed site |
| `TajimasD` | `double` | Tajima's D |
| `SegregratingSites` | `int` | `S` over analysed sites (the field name keeps its historical typo) |
| `SampleSize` | `int` | `n` |
| `HeterozygosityObserved` | `double` | Always `NaN`: not observable from haploid sequences |
| `HeterozygosityExpected` | `double` | Per-site mean of `1 - sum p_i^2` |
| `HeterozygosityExpectedUnbiased` | `double` | Per-site mean of `n/(n-1) (1 - sum p_i^2)` (equals `pi`) |
| `AnalyzedSites` | `int` | `L`: complete columns, or (available case) columns with a determined allele |
| `MissingData` | `MissingDataHandling` | Handling used |
| `SumOfPairwiseDifferences` | `double` | `\hat{k}` |
| `MutationCount` | `long` | `sum (k_i - 1)` |
| `DifferingComparisons` / `TotalComparisons` | `long` | `sum d_i` / `sum C(n_i, 2)` |
| `MissingComparisons` | `long` | Available case: `C(n,2) * (alignment length) - TotalComparisons` (pixy `total_missing`); 0 under complete deletion |
| `TajimaTestResult` | `D, PValueNormal, PValueBeta` | From `TestTajimasD` |

### 3.3 Undefined values

Undefined statistics are `NaN`, never a fabricated 0: `pi` with `n < 2` or no complete column; `theta_W` with `n < 2` or `L = 0`; Tajima's D (and P-values) with `S = 0` or `n < 4`; observed heterozygosity with no genotyped individual. The MCP tools return `null` for `NaN`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate that the sequences are aligned (equal length).
2. For each column, stop at the first missing state (complete deletion); otherwise count alleles.
3. For a polymorphic column add 1 to `S`, `(n(n-1)/2 - sum_i c_i(c_i-1)/2) / (n(n-1)/2)` to `\hat{k}` and `1 - sum p_i^2` to the gene diversity. The sum over columns of `\hat{k}` equals the mean number of differences over all sequence pairs.
4. `pi = \hat{k} / L`, `theta_W = S / (a_1 L)`, `D` from `\hat{k}`, `S`, `n`.

### 4.2 Complexity

| Operation | Time | Space |
|-----------|------|-------|
| `CalculateNucleotideDiversity` / `CalculateDiversityStatistics` | `O(n L)` | `O(1)` beyond the input |
| `CalculateWattersonTheta`, `CalculateTajimasD`, `TestTajimasD` | `O(n)` | `O(1)` |

## 5. Implementation Notes

**Implementation location:** [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

The harmonic sums and Tajima constants are evaluated in floating point (`n^2` and `9n(n-1)` exceed 32-bit integers for large samples). The beta and normal tail probabilities use `StatisticsHelper.RegularizedIncompleteBeta` and `StatisticsHelper.Erfc`.

### 5.1 Scope

- Complete deletion (default): `S` counts segregating sites (not the minimum number of mutations) at multi-allelic columns, as in `pegas` and `scikit-allel`.
- Available case: theta and D use the mutation count `sum (k_i - 1)`, as pixy 2.2.6; `SegregratingSites` still reports the number of polymorphic columns.

## 6. Edge Cases

| Case | Expected Behavior |
|------|-------------------|
| Empty input or one sequence | All statistics `NaN`, `S = 0`, `SampleSize` = 0 or 1 |
| Identical sequences (n >= 2) | `pi = 0`, `theta_W = 0`, `S = 0`, `TajimasD = NaN` |
| `n = 2` or `n = 3` | `TajimasD = NaN` |
| No complete column | `AnalyzedSites = 0`, statistics `NaN` |
| Unequal lengths | `ArgumentException` |

## 7. Examples and Related Material

### 7.1 Worked Example

Using the five-sequence Tajima's D example preserved in the current document and the tests, the aligned sequences have length `20`, `4` segregating sites, and `20` total pairwise differences across `10` unordered pairs.[3][5][6][7] This gives

$$
\hat{k} = \frac{20}{10} = 2.0
$$

$$
\pi = \frac{2.0}{20} = 0.1
$$

$$
	heta_W = \frac{4}{2.0833 \times 20} \approx 0.096
$$

and

$$
D \approx 0.273
$$

which matches both the reference walk-through and the repository tests.[3][5][6][7]

## 8. References

1. Nei, M., and W.-H. Li. 1979. Mathematical Model for Studying Genetic Variation in Terms of Restriction Endonucleases. Proceedings of the National Academy of Sciences 76(10):5269-5273.
2. Watterson, G. A. 1975. On the number of segregating sites in genetical models without recombination. Theoretical Population Biology 7(2):256-276.
3. Tajima, F. 1989. Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. Genetics 123(3):585-595.
4. Nei, M. 1978. Estimation of average heterozygosity and genetic distance from a small number of individuals. Genetics 89(3):583-590.
5. Wikipedia contributors. Tajima's D. https://en.wikipedia.org/wiki/Tajima%27s_D
6. [POP-DIV-001.md](../../../tests/TestSpecs/POP-DIV-001.md)
7. [PopulationGeneticsAnalyzer_Diversity_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_Diversity_Tests.cs)
8. [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
9. Paradis, E. pegas (R/tajima.test.R, R/nuc.div.R, R/theta.R, R/heterozygosity.R). https://github.com/cran/pegas
10. Miles, A. et al. scikit-allel 1.3 (`allel.stats.diversity`, `heterozygosity_observed`).
11. Korunes, K. L., and K. Samuk. 2021. pixy: Unbiased estimation of nucleotide diversity and divergence in the presence of missing data. Molecular Ecology Resources. https://doi.org/10.1111/1755-0998.13326
12. Bailey, N., L. Stevison, and K. Samuk. 2025. Correcting for bias in estimates of theta_w and Tajima's D from missing data in next-generation sequencing. Molecular Ecology Resources, e14104. https://doi.org/10.1111/1755-0998.14104 ; code https://github.com/ksamuk/pixy (MIT)
