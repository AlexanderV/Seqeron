# Evidence Document: POP-DIV-001 (Diversity Statistics)

**Test Unit ID:** POP-DIV-001
**Algorithm:** Nucleotide Diversity, Watterson's Theta, Tajima's D
**Date:** 2026-03-08
**Status:** Complete — no deviations or assumptions

---

## 1. Sources Consulted

### Primary Sources

| # | Source | Type | URL | Accessed |
|---|--------|------|-----|----------|
| 1 | Wikipedia: Nucleotide diversity | Encyclopedia | https://en.wikipedia.org/wiki/Nucleotide_diversity | 2026-03-08 |
| 2 | Wikipedia: Watterson estimator | Encyclopedia | https://en.wikipedia.org/wiki/Watterson_estimator | 2026-03-08 |
| 3 | Wikipedia: Tajima's D | Encyclopedia | https://en.wikipedia.org/wiki/Tajima%27s_D | 2026-03-08 |
| 4 | Wikipedia: Zygosity (Heterozygosity) | Encyclopedia | https://en.wikipedia.org/wiki/Zygosity | 2026-03-08 |
| 5 | Nei & Li (1979) - PNAS | Original Paper | doi:10.1073/pnas.76.10.5269 | 2026-02-01 |
| 6 | Watterson (1975) - TPB | Original Paper | doi:10.1016/0040-5809(75)90020-9 | 2026-02-01 |
| 7 | Tajima (1989) - Genetics | Original Paper | doi:10.1093/genetics/123.3.585 | 2026-02-01 |
| 8 | Nei (1978) - Genetics | Original Paper | doi:10.1093/genetics/89.3.583 | 2026-03-08 |

---

## 2. Algorithm Definitions

### 2.1 Nucleotide Diversity (π)

**Definition (Wikipedia — Nei & Li 1979):**
> "Nucleotide diversity is a concept in molecular genetics which is used to measure the degree of polymorphism within a population. This measure is defined as the average number of nucleotide differences per site between two DNA sequences in all possible pairs in the sample population."

**Formula (Wikipedia):**
$$\pi = \frac{\sum_{i<j} d_{ij}}{\binom{n}{2} \cdot L}$$

Where:
- $d_{ij}$ = number of differences between sequences $i$ and $j$
- $L$ = sequence length
- $\binom{n}{2} = n(n-1)/2$ = number of pairwise comparisons

**Implementation matches formula exactly.**

### 2.2 Watterson's Theta (θ_W)

**Definition (Wikipedia — Watterson 1975):**
> "The Watterson estimator is a method for describing the genetic diversity in a population. It is estimated by counting the number of polymorphic sites."

**Formula (Wikipedia):**
$$\hat{\theta}_W = \frac{K}{a_n}$$

Where:
- $K$ = number of segregating sites
- $a_n = \sum_{i=1}^{n-1} \frac{1}{i}$ (the $(n-1)$-th harmonic number)

**Per-site version (used in implementation):**
$$\theta_W = \frac{S}{a_n \cdot L}$$

**Implementation matches formula exactly.**

### 2.3 Tajima's D

**Definition (Wikipedia — Tajima 1989):**
> "Tajima's D is computed as the difference between two measures of genetic diversity: the mean number of pairwise differences and the number of segregating sites, each scaled so that they are expected to be the same in a neutrally evolving population of constant size."

**Formula (Wikipedia — "Mathematical details" section):**
$$D = \frac{\hat{k} - \frac{S}{a_1}}{\sqrt{e_1 S + e_2 S(S-1)}}$$

Where:
- $\hat{k}$ = average number of pairwise differences (unnormalized, NOT per-site)
- $S$ = number of segregating sites
- $a_1 = \sum_{i=1}^{n-1} \frac{1}{i}$
- $a_2 = \sum_{i=1}^{n-1} \frac{1}{i^2}$

**Variance components (from Tajima 1989):**
- $b_1 = \frac{n+1}{3(n-1)}$
- $b_2 = \frac{2(n^2 + n + 3)}{9n(n-1)}$
- $c_1 = b_1 - \frac{1}{a_1}$
- $c_2 = b_2 - \frac{n+2}{a_1 \cdot n} + \frac{a_2}{a_1^2}$
- $e_1 = \frac{c_1}{a_1}$
- $e_2 = \frac{c_2}{a_1^2 + a_2}$

**Interpretation (Wikipedia):**

| Value | Mathematical reason | Biological interpretation |
|-------|---------------------|---------------------------|
| D = 0 | k̂ = S/a₁ (observed ≈ expected) | Neutral evolution, mutation-drift equilibrium |
| D < 0 | k̂ < S/a₁ (excess rare alleles) | Selective sweep, population expansion |
| D > 0 | k̂ > S/a₁ (lack of rare alleles) | Balancing selection, population contraction |

**Implementation matches Wikipedia formula exactly.** Method signature: `CalculateTajimasD(averagePairwiseDifferences, segregatingSites, sampleSize)` where the first argument is k̂ (NOT per-site π). The Watterson estimate S/a₁ is computed internally from the other two parameters.

### 2.4 Heterozygosity

Observed heterozygosity is the fraction of individuals carrying two different alleles; it needs genotypes and is
undefined for haploid sequences (pegas `H.loci` stops with "H() requires diploid data"). The former record value
"observed" was Nei's unbiased gene diversity (identical to π); it is now reported as
`HeterozygosityExpectedUnbiased` (pegas `H.default`: n(1 − Σp²)/(n − 1)), `HeterozygosityObserved` is NaN, and the
genotype-based quantity is `CalculateObservedHeterozygosity` (scikit-allel `heterozygosity_observed`).

---

## 3. Test Cases from Sources

### 3.1 Wikipedia Tajima's D Example

**Source:** https://en.wikipedia.org/wiki/Tajima%27s_D#Example

**Dataset:**
```
Position:  1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0
Person Y:  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
Person A:  0 0 1 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 1 0
Person B:  0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 1 0
Person C:  0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 1 0
Person D:  0 0 0 0 0 0 1 0 0 0 0 0 1 0 0 0 0 0 1 0
```

**Parameters (n=5, L=20):**
- S = 4 (positions 3, 7, 13, 19)
- a₁ = 1 + 1/2 + 1/3 + 1/4 = 25/12 ≈ 2.0833

**Pairwise differences (from Wikipedia):**
- Y-A: 3, Y-B: 2, Y-C: 2, Y-D: 3
- A-B: 1, A-C: 3, A-D: 2
- B-C: 2, B-D: 1, C-D: 1
- Total: 20, Comparisons: 10

**Computed values:**
- k̂ = 20/10 = 2.0
- π = k̂ / L = 2.0 / 20 = 0.1
- S/a₁ = 4/2.0833 ≈ 1.92 (Wikipedia: "M = 4/2.08 = 1.92")
- d = k̂ − S/a₁ = 2.0 − 1.92 = 0.08 (Wikipedia: "d = 2 − 1.92 = .08")
- θ_W (per-site) = S/(a₁ × L) = 4/(2.0833 × 20) ≈ 0.096

**Full D calculation (from Tajima 1989 formula):**
- a₂ = 1 + 1/4 + 1/9 + 1/16 ≈ 1.4236
- b₁ = 6/12 = 0.5, b₂ = 66/180 ≈ 0.3667
- c₁ = 0.5 − 0.48 = 0.02, c₂ ≈ 0.0227
- e₁ ≈ 0.0096, e₂ ≈ 0.00393
- Var = 0.0096×4 + 0.00393×12 ≈ 0.0856
- D = 0.08 / √0.0856 ≈ **0.273**

**Verified:** Implementation produces D ≈ 0.273 for these inputs. Tests TD-C01 and TD-C02 validate this.

---

## 4. Edge Cases and Boundary Conditions

| Edge Case | Behavior | Source |
|-----------|----------|--------|
| n < 2 | π, θ, D NaN | 0/0 |
| S = 0 | π = θ = 0, D NaN | pegas `tajima.test` |
| n < 4 | D NaN (e₁ = e₂ = 0 at n = 2, 3) | pegas `tajima.test` |
| gap / N / ambiguity | column removed (complete deletion) | ape `dist.dna(pairwise.deletion=FALSE)`, pegas `nuc.div` |
| unequal lengths | `ArgumentException` | alignment contract |

## 5. Reference cross-checks (2026-12-23)

Opened: pegas `R/tajima.test.R`, `R/nuc.div.R`, `R/theta.R`, `R/heterozygosity.R` (raw.githubusercontent.com/cran/pegas);
scikit-allel 1.3.13 `allel.stats.diversity` source; pegas 1.4 installed from CRAN, ape 5.7.1.
400 seeded random alignments (n 2–15, L 1–60, gaps/N/?/R/Y, mixed case):
scikit-allel on complete columns: |Δ| ≤ 3.6e-15 for π, θ, D, expected and unbiased heterozygosity;
pegas/ape: |Δ| ≤ 5.3e-15 (π, θ, D), ≤ 1e-14 (both P-values, 225 cases with D defined); S identical.

## 5a. Available-case missing data (WP8)

Opened: pixy 2.2.6 `pixy/calc.py`, `core.py`, `README.md` (github.com/ksamuk/pixy, MIT): `calc_pi`
(total differences / total comparisons), `calc_watterson_theta` (per-class `s/a1(n)`, denominator = sites
with an observed allele), `calc_tajima_d`/`calc_tajima_d_stdev` (e1, e2 at the rounded mean observed
count). Papers cited by pixy (Korunes & Samuk 2021; Bailey et al. 2025) were not opened.
Oracle run: 2000 seeded random alignments (n 2-25, L 1-40, 0-70 % missing, up to 4 alleles) with pixy's
own functions and scikit-allel 1.3.13: max relative difference 5.6e-15 for π, θ, D, k̂ and gene diversity;
difference/comparison/missing counts identical. Deviation: D is NaN when the rounded mean n is 2 or 3
(313 of the cases), where Tajima's constants are zero and pixy evaluates rounding noise or returns NA.

## 6. References

1. Nei, M.; Li, W.-H. (1979). PNAS 76(10):5269-73.
2. Watterson, G.A. (1975). Theor. Popul. Biol. 7(2):256-276.
3. Tajima, F. (1989). Genetics 123(3):585-95.
4. Nei, M. (1978). Genetics 89(3):583-590.
5. Paradis, E. (2010). pegas. Bioinformatics 26:419-420; source https://github.com/cran/pegas
6. scikit-allel, https://github.com/cggh/scikit-allel
