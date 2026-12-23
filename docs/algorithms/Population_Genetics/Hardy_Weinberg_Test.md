# Hardy-Weinberg Equilibrium Test

> The default p-value is the chi-square approximation; the exact test (and its mid-p variant) is selected with `method` and is preferable for sparse counts. See [Legacy / Baseline Methods](../CANONICAL_MAP.md).

| Field | Value |
|-------|-------|
| Algorithm Group | Population Genetics |
| Test Unit ID | POP-HW-001 |
| Related Projects | N/A |
| Implementation Status | Complete (biallelic autosomal and X; multi-allelic) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

The Hardy-Weinberg equilibrium (HWE) test asks whether observed biallelic genotype counts are consistent with the expected `p^2 : 2pq : q^2` proportions under the classical random-mating model.[1][2][5] The repository offers the chi-square goodness-of-fit test with one degree of freedom (default) and the exact test conditional on the allele counts, optionally with the mid-p adjustment.[3][6][10] It returns expected counts, the chi-square statistic, the p-value of the selected method, and a boolean decision at a caller-supplied significance level.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

The Hardy-Weinberg principle states that allele and genotype frequencies remain constant across generations under a specific set of modeling assumptions.[1][2][5] In practice, departures from the expected genotype proportions are used as a screening signal for non-random mating, population structure, selection, or technical artifacts such as genotyping error.[3][5][7]

### 2.2 Core Model

For a biallelic locus with allele frequencies `p` and `q`, where `p + q = 1`, the expected genotype frequencies are:[1][2][5]

$$
f(AA) = p^2, \quad f(Aa) = 2pq, \quad f(aa) = q^2
$$

From observed genotype counts `n_AA`, `n_Aa`, and `n_aa`, the allele frequencies are estimated as:[5][7]

$$
p = \frac{2n_{AA} + n_{Aa}}{2n}
$$

$$
q = 1 - p = \frac{2n_{aa} + n_{Aa}}{2n}
$$

where `n = n_AA + n_Aa + n_aa`.[5]

The chi-square goodness-of-fit statistic is:[3][5]

$$
\chi^2 = \sum_i \frac{(O_i - E_i)^2}{E_i}
$$

which expands in the biallelic HWE case to

$$
\chi^2 = \frac{(n_{AA} - p^2 n)^2}{p^2 n} + \frac{(n_{Aa} - 2pqn)^2}{2pqn} + \frac{(n_{aa} - q^2 n)^2}{q^2 n}
$$

For the biallelic test documented here, the degrees of freedom are `1 = 3 genotypes - 2 alleles`.[5][7]

### 2.2.1 Exact test

Conditional on `n` individuals and `n_A` copies of the rare allele, the number of heterozygotes `h` (same parity as `n_A`) has under HWE[6]

$$
P(h) = \frac{n!}{n_{rr}!\,h!\,n_{cc}!}\cdot\frac{2^{h}\,n_A!\,n_B!}{(2n)!},\qquad n_{rr}=\frac{n_A-h}{2},\; n_{cc}=n-h-n_{rr},
$$

with the recursion `P(h+2) = P(h) · 4·n_rr·n_cc / ((h+2)(h+1))`. The exact p-value is the sum of all `P(h)` not larger than `P(h_obs)`.[6] The mid-p value subtracts half of `P(h_obs)` (Graffelman & Moreno 2013);[10] when several configurations tie with the observed one, half of each tied probability is subtracted, the convention of PLINK 1.9.[11] With no observations the value is 1 (mid-p 0.5), and for a monomorphic sample 1 (mid-p 0.5), as PLINK prints.[11]

### 2.2.2 X-chromosomal markers

For a biallelic X marker males are hemizygous: `m_A`, `m_B` males and `f_AA`, `f_AB`, `f_BB` females, `n_t = n_m + 2 n_f` alleles. Under HWE in females and equal allele frequencies in the sexes, conditional on `n_A`, `n_m`, `n_f` (Graffelman & Weir 2016):[12]

$$
P(m_A, f_{AB}) = \frac{n_A!\,n_B!\,n_m!\,n_f!\,2^{f_{AB}}}{m_A!\,m_B!\,f_{AA}!\,f_{AB}!\,f_{BB}!\,n_t!}
$$

The exact p-value is the total probability of the tables no more probable than the observed one; mid-p subtracts half of the observed table's probability. Without males the density is the autosomal one. The chi-square test compares the five observed counts with `n_m p_A, n_m p_B, n_f p_A^2, 2 n_f p_A p_B, n_f p_B^2`, `p_A = n_A / n_t`, on 2 degrees of freedom (`φ` estimated).[12] A difference in allele frequency between the sexes rejects the null hypothesis as much as a departure from HW proportions in females.

### 2.2.3 Multi-allelic markers

Conditional on the allele counts `n_a` of `N` diploid genotypes, a genotype table `{n_ij}` with `H` heterozygotes has probability[13]

$$
P(\{n_{ij}\}) = \frac{N!\,\prod_a n_a!\,2^{H}}{\prod_{i\le j} n_{ij}!\,(2N)!}
$$

and the exact p-value is the total probability of the tables no more probable than the observed one (mid-p subtracts half of the observed probability). `Exact` enumerates all tables with these allele counts; `MonteCarlo` draws random pairings of the alleles and reports the fraction of replicates no more probable than the observed table (the conventional Monte Carlo method of Guo and Thompson 1992, with standard error `sqrt(p(1-p)/R)`; it can be 0).[14] For an X marker, male allele vectors are enumerated as well and the density becomes `n_m! n_f! prod n_a! 2^H / (prod m_a! prod f_ij! (n_m + 2 n_f)!)`, the multi-allelic form of 2.2.2. The reported chi-square uses `k(k-1)/2` degrees of freedom, or `k(k+1)/2 - 1` with both sexes.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Mating is random with respect to the locus under study | Heterozygote or homozygote proportions can shift away from `p^2 : 2pq : q^2`.[5] |
| ASM-02 | Genotypes have equal fitness | Selection can drive systematic deviations from HWE.[5] |
| ASM-03 | Allele frequencies are not altered by mutation during the modeled interval | Mutation can change `p` and `q` across generations.[5] |
| ASM-04 | The population is effectively closed to migration | Admixture or structure can induce departures from the expected genotype mix.[5] |
| ASM-05 | The population is large enough that drift is negligible in the model | Finite-population drift can move observed counts away from HWE expectations.[5] |
| ASM-06 | Allele frequencies are the same in both sexes | Sex-specific frequency differences can violate the simple pooled expectation.[5] |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `p + q = 1` | The two allele frequencies partition the full allele count at the locus.[5] |
| INV-02 | `p^2 + 2pq + q^2 = 1` | The expected genotype frequencies are the expansion of `(p + q)^2`.[1][2][5] |
| INV-03 | Expected genotype counts sum to `n` | Each expected count is one genotype frequency multiplied by the same sample size `n`.[5][7] |
| INV-04 | `chi-square >= 0` | Each term in the chi-square sum is a squared deviation divided by a positive expected count.[3][7] |
| INV-05 | The p-value lies in `[0, 1]` | It is a tail probability for every method.[3][6] |

### 2.5 Comparison with Related Methods

| Aspect | Chi-square HWE test | Exact HWE test |
|--------|----------------------|----------------|
| Decision basis | Asymptotic chi-square approximation with `df = 1` | Exact tail probability under the null model |
| Typical use | Larger samples and non-sparse expected counts | Small samples or sparse genotype counts |
| API | `method: ChiSquare` (default) | `method: Exact` / `ExactMidP` |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `variantId` | `string` | required | Identifier carried through to the result record | Preserved in the output.[7][8][9] |
| `observedAA` | `int` | required | Observed count of `AA` genotypes | `>= 0`, else `ArgumentOutOfRangeException` |
| `observedAa` | `int` | required | Observed count of `Aa` genotypes | `>= 0` |
| `observedaa` | `int` | required | Observed count of `aa` genotypes | `>= 0` |
| `significanceLevel` | `double` | `0.05` | Decision threshold for `InEquilibrium` | In `[0, 1]`, else `ArgumentOutOfRangeException` |
| `method` | `HardyWeinbergMethod` | `ChiSquare` | How `PValue` is computed: `ChiSquare`, `Exact`, `ExactMidP` | Undefined values throw |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `VariantId` | `string` | Input identifier echoed in the result.[7][8][9] |
| `ObservedAA` | `int` | Observed `AA` count passed into the test.[9] |
| `ObservedAa` | `int` | Observed `Aa` count passed into the test.[9] |
| `Observedaa` | `int` | Observed `aa` count passed into the test.[9] |
| `ExpectedAA` | `double` | Expected `AA` count `p^2 n` under HWE.[5][9] |
| `ExpectedAa` | `double` | Expected `Aa` count `2pqn` under HWE.[5][9] |
| `Expectedaa` | `double` | Expected `aa` count `q^2 n` under HWE.[5][9] |
| `ChiSquare` | `double` | Chi-square goodness-of-fit statistic.[3][9] |
| `PValue` | `double` | P-value of the selected method (chi-square: upper tail with `df = 1`). |
| `InEquilibrium` | `bool` | `true` when `PValue >= significanceLevel` in the current implementation.[7][8][9] |

### 3.3 Preconditions and Validation

Negative genotype counts, a significance level that is NaN or outside `[0, 1]`, and an undefined `method` throw `ArgumentOutOfRangeException` (Wigginton et al.'s `SNPHWE` code also rejects negative counts).[6] The sample size is summed in 64 bits. When `n = 0`, the result has `ChiSquare = 0` and `PValue = 1` (0.5 for mid-p), PLINK's convention for a variant without observations.[11] An expected count of zero is omitted from the chi-square sum.

## 4. Algorithm

### 4.1 High-Level Steps

1. Sum the three observed genotype counts to obtain `n`.
2. When `n = 0`, leave the statistic and expected counts at 0.
3. Compute allele frequencies `p` and `q` from the observed genotype counts.
4. Compute expected counts `p^2 n`, `2pqn`, and `q^2 n`.
5. Accumulate the chi-square statistic over the genotype categories whose expected counts are positive.
6. Compute the p-value: `Q(1/2, chi2/2)` (the `df = 1` upper tail, computed directly), or the exact / mid-p sum.
7. Set `InEquilibrium` according to whether `PValue >= significanceLevel`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

For the `df = 1` chi-square test documented in the original file, the commonly cited critical values are:[5][7]

| Significance level | Critical chi-square |
|--------------------|---------------------|
| `0.10` | `2.706` |
| `0.05` | `3.841` |
| `0.01` | `6.635` |

The repository exposes the more general p-value form of the same decision rule by returning `PValue` and comparing it with the caller's `significanceLevel`.[7][8][9]

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `TestHardyWeinberg` (chi-square) | `O(1)` | `O(1)` | |
| `TestHardyWeinbergMultiallelic` | exact: number of tables (≤ 2·10⁹ enumeration steps); Monte Carlo: `O(R (n + k))` ≤ 10⁹ | exact `O(k²)`, Monte Carlo `O(n + k²)` | k observed alleles; the enumeration uses an explicit stack (depth about k²/2). |
| `TestHardyWeinbergXLinked` | proportional to the tables with non-negligible probability | `O(1)` | |
| `TestHardyWeinberg` (exact / mid-p) | at most `O(min(n_A, n_B))`, about `O(sqrt(n))` for large samples | `O(1)` | Terms are followed from the mode until they underflow. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

- `PopulationGeneticsAnalyzer.TestHardyWeinberg(string, int, int, int, double, HardyWeinbergMethod)`: expected counts, chi-square, p-value and decision.
- The chi-square tail uses the shared `StatisticsHelper.RegularizedGammaQ` (Infrastructure); the exact test is a private helper of the analyzer.
- MCP tool `hardy_weinberg_test` (`method` = `chisquare` | `exact` | `midp`) delegates to the method above.

### 5.2 Current Behavior

`PValue = Q(1/2, chi2/2)` for the chi-square method, so small p-values do not cancel to 0 as `1 - CDF` would. The exact test keeps probabilities relative to the mode (starting weight 1e280) and treats configurations within a relative 1e-9 of the observed probability as tied. `InEquilibrium` is `PValue >= significanceLevel`.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Allele-frequency estimation from genotype counts using the standard biallelic formulas.[5][9]
- Expected counts `p^2 n`, `2pqn`, and `q^2 n` under Hardy-Weinberg equilibrium.[1][2][5][9]
- Chi-square goodness-of-fit testing (no continuity correction) and p-value-based decision.[3][5]
- The exact test of Wigginton, Cutler and Abecasis (2005) and its mid-p variant for biallelic autosomal genotype counts.[6][10][11]
- `TestHardyWeinbergMultiallelic`: exact enumeration and Monte Carlo tests for any number of alleles, autosomal or X (MCP `hardy_weinberg_multiallelic_test`); ties use a relative 1e-7.[13][14]
- `TestHardyWeinbergXLinked`: the exact (and mid-p) and chi-square tests of Graffelman and Weir (2016) for biallelic X markers (MCP `hardy_weinberg_x_test`). The joint distribution is walked from its mode with exact neighbour ratios; terms below 1e-18 of the observed probability are omitted, ties use a relative 1e-9.[12]

**Not implemented:**

- Exact-test shortcuts for very large tables (network algorithm, Aoki 2003; Markov chain of Guo and Thompson). Beyond `maxTables` (default 2e7, about 3 s) the conventional Monte Carlo method is the route.

### 5.4 Deviations and Assumptions

None.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `n = 0` | `ChiSquare = 0`, `PValue = 1` (mid-p 0.5) | PLINK 1.9 `--hardy` output for a variant with no observations.[11] |
| Single monomorphic sample `(1, 0, 0)` | Returns expected counts `(1, 0, 0)` with `ChiSquare = 0` | Observed and expected counts are identical.[7][8] |
| Fixed allele `(100, 0, 0)` or `(0, 0, 100)` | Returns `ChiSquare = 0` and `InEquilibrium = true` | The monomorphic expected counts match the observations exactly.[7][8] |
| Expected genotype count equals `0` | That genotype category is skipped in the chi-square sum | Avoids division by zero in the statistic.[7][9] |
| Borderline p-value case | `InEquilibrium` changes when `significanceLevel` changes | The repository compares `PValue` directly with the supplied threshold.[7][8] |

### 6.2 Limitations

The HWE test reports statistical deviation but not the cause of that deviation.[3][5] Biological causes such as inbreeding, population structure, selection, and non-random mating, as well as technical causes such as genotyping error, null alleles, or contamination, can all lead to rejection of equilibrium.[5] The repository does not provide diagnostics that separate biological from technical explanations.

## 7. Examples and Related Material

### 7.1 Worked Example

The repository tests preserve Ford's scarlet tiger moth example from the HWE references: `1469` `AA`, `138` `Aa`, and `5` `aa` individuals, for `n = 1612`.[4][5][7][8] The resulting expected counts are approximately `1467.40`, `141.21`, and `3.40`, and the chi-square statistic is approximately `0.8309`.[7][8] Because that value is below the `0.05` critical value `3.841`, the sample is not rejected as out of equilibrium at `alpha = 0.05`.[5][7][8]

## 8. References

1. Hardy, G. H. 1908. Mendelian Proportions in a Mixed Population. Science 28(706):49-50.
2. Weinberg, W. 1908. Uber den Nachweis der Vererbung beim Menschen. Jahreshefte des Vereins fur vaterlandische Naturkunde in Wurttemberg 64:368-382.
3. Emigh, T. H. 1980. A Comparison of Tests for Hardy-Weinberg Equilibrium. Biometrics 36(4):627-642.
4. Ford, E. B. 1971. Ecological Genetics. 3rd ed. Chapman and Hall.
5. Wikipedia contributors. Hardy-Weinberg principle. https://en.wikipedia.org/wiki/Hardy-Weinberg_principle
6. Wigginton, J. E., D. J. Cutler, and G. R. Abecasis. 2005. A Note on Exact Tests of Hardy-Weinberg Equilibrium. American Journal of Human Genetics 76(5):887-893.
7. [POP-HW-001.md](../../../tests/TestSpecs/POP-HW-001.md)
8. [PopulationGeneticsAnalyzer_HardyWeinberg_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_HardyWeinberg_Tests.cs)
9. [PopulationGeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
10. Graffelman, J., and V. Moreno. 2013. The mid p-value in exact tests for Hardy-Weinberg equilibrium. Stat Appl Genet Mol Biol 12(4):433-448.
11. PLINK 1.9 `--hardy` (`SNPHWE2` in `1.9/plink_stats.c`, chrchang/plink-ng).
12. Graffelman, J., and B. S. Weir. 2016. Testing for Hardy-Weinberg equilibrium at biallelic genetic markers on the X chromosome. Heredity 116:558-568 (PMC4868269).
13. Louis, E. J., and E. R. Dempster. 1987. An exact test for Hardy-Weinberg and multiple alleles. Biometrics 43(4):805-811.
14. Guo, S. W., and E. A. Thompson. 1992. Performing the exact test of Hardy-Weinberg proportion for multiple alleles. Biometrics 48(2):361-372.
