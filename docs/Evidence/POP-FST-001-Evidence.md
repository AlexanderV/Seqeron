# Evidence Document: POP-FST-001 (F-Statistics)

**Test Unit ID:** POP-FST-001
**Algorithm:** Fst (Fixation Index), F-Statistics (Fis, Fit, Fst)
**Date:** 2026-02-01
**Status:** Evidence Gathered

---

## 1. Sources Consulted

### Primary Sources

| # | Source | Type | URL | Accessed |
|---|--------|------|-----|----------|
| 1 | Wikipedia: Fixation index | Encyclopedia | https://en.wikipedia.org/wiki/Fixation_index | 2026-02-01 |
| 2 | Wikipedia: F-statistics | Encyclopedia | https://en.wikipedia.org/wiki/F-statistics | 2026-02-01 |
| 3 | Wright (1950) - Nature | Original Paper | doi:10.1038/166247a0 | 2026-02-01 |
| 4 | Wright (1965) - Evolution | Original Paper | doi:10.2307/2406450 | 2026-02-01 |
| 5 | Weir & Cockerham (1984) - Evolution | Original Paper | doi:10.2307/2408641 | 2026-02-01 |
| 6 | Holsinger & Weir (2009) - Nat Rev Genet | Review | doi:10.1038/nrg2611 | 2026-02-01 |
| 7 | Cavalli-Sforza et al. (1994) - History and Geography of Human Genes | Textbook | ISBN 978-0691029054 | 2026-02-01 |

---

## 2. Algorithm Definitions

### 2.1 Fixation Index (Fst)

**Definition (Wikipedia):**
> "The fixation index (FST) is a measure of population differentiation due to genetic structure. It is frequently estimated from genetic polymorphism data, such as single-nucleotide polymorphisms (SNP) or microsatellites. Developed as a special case of Wright's F-statistics, it is one of the most commonly used statistics in population genetics. Its values range from 0 to 1, with 0 being no differentiation and 1 being complete differentiation."

**Interpretation (Wikipedia):**
> "A zero value implies complete panmixia; that is, that the two populations are interbreeding freely. A value of one implies that all genetic variation is explained by the population structure, and that the two populations do not share any genetic diversity."

### 2.2 Wright's Definition (Variance-Based)

**Formula (Wikipedia - Wright 1965):**
$$F_{ST} = \frac{\sigma_S^2}{\sigma_T^2} = \frac{\sigma_S^2}{\bar{p}(1-\bar{p})}$$

Where:
- $\sigma_S^2$ = variance in allele frequency among subpopulations (weighted by population size)
- $\bar{p}$ = average allele frequency in total population
- $\bar{p}(1-\bar{p})$ = expected heterozygosity under Hardy-Weinberg

**Alternative formulation (Wikipedia):**
$$F_{ST} = \frac{\bar{p}(1-\bar{p}) - \overline{p(1-p)}}{\bar{p}(1-\bar{p})}$$

This measures the fraction of total diversity not due to average diversity within subpopulations.

### 2.3 Implementation Formula

The implementation uses Wright's variance-based definition directly:

$$F_{ST} = \frac{\sigma_S^2}{\bar{p}(1-\bar{p})}$$

For two populations with sizes $n_1, n_2$ and frequencies $p_1, p_2$:
- $\bar{p} = (n_1 p_1 + n_2 p_2) / (n_1 + n_2)$
- $\sigma_S^2 = (n_1(p_1-\bar{p})^2 + n_2(p_2-\bar{p})^2) / (n_1+n_2)$

Multi-locus aggregation uses ratio-of-sums: $F_{ST} = \sum_l \sigma_{S,l}^2 / \sum_l \bar{p}_l(1-\bar{p}_l)$

**Note:** This is distinct from the Weir & Cockerham (1984) θ estimator, which uses
ANOVA variance components with finite-sample bias correction. Our implementation
computes the population parameter directly from known allele frequencies.

### 2.4 F-Statistics Relationship

**Partition Formula (Wikipedia - Wright):**
$$(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})$$

Where:
- **Fis**: Inbreeding coefficient of Individual relative to Subpopulation
- **Fit**: Inbreeding coefficient of Individual relative to Total population
- **Fst**: Effect of Subpopulation structure relative to Total population

**Heterozygosity-based definitions:**
- $F_{IS} = 1 - H_I / H_S$ (observed vs expected heterozygosity within subpop)
- $F_{IT} = 1 - H_I / H_T$ (observed vs expected heterozygosity in total)
- $F_{ST} = 1 - H_S / H_T$ (subpop vs total expected heterozygosity)

---

## 3. Mathematical Properties and Invariants

### 3.1 Value Range

| Property | Constraint | Source |
|----------|-----------|--------|
| Fst range | $0 \leq F_{ST} \leq 1$ | Wikipedia |
| Fst = 0 | Complete panmixia (no differentiation) | Wikipedia |
| Fst = 1 | Complete differentiation (fixed differences) | Wikipedia |
| Fis range | $-1 \leq F_{IS} \leq 1$ (can be negative with excess heterozygosity) | Wikipedia |
| Fit range | $-1 \leq F_{IT} \leq 1$ | Wikipedia |

### 3.2 Pairwise Fst Matrix Properties

| Property | Expected Behavior | Source |
|----------|-------------------|--------|
| Diagonal | $F_{ST}(i,i) = 0$ (identical populations) | Mathematical |
| Symmetry | $F_{ST}(i,j) = F_{ST}(j,i)$ | Mathematical |
| Non-negative | $F_{ST}(i,j) \geq 0$ for distinct populations | Wikipedia |

**Note (Wikipedia):** "FST is not a distance in the mathematical sense, as it does not satisfy the triangle inequality."

---

## 4. Reference Values from Literature

### 4.1 Human Population Fst Values (Cavalli-Sforza 1994)

| Population Pair | Fst | Source |
|-----------------|-----|--------|
| Danish - English | 0.0021 | Cavalli-Sforza (1994) |
| Dutch - Danes | 0.0009 | Cavalli-Sforza (1994) |
| Lapps - Sardinians | 0.0667 | Cavalli-Sforza (1994) |
| Mbuti - Papua New Guineans | 0.4573 | Cavalli-Sforza (1994) |
| Mean (42 populations) | 0.1338 | Cavalli-Sforza (1994) |

### 4.2 Continental Fst Values (Elhaik 2012, HapMap)

| Population Pair | Fst | Source |
|-----------------|-----|--------|
| Europe - Sub-Saharan Africa | 0.153 | Elhaik (2012) |
| Europe - East Asia | 0.111 | Elhaik (2012) |
| Sub-Saharan Africa - East Asia | 0.190 | Elhaik (2012) |
| Within continental populations | < 0.01 | Elhaik (2012) |

### 4.3 Typical Interpretation Scale

| Fst Range | Interpretation | Source |
|-----------|---------------|--------|
| 0.00 - 0.05 | Little genetic differentiation | Hartl & Clark |
| 0.05 - 0.15 | Moderate differentiation | Hartl & Clark |
| 0.15 - 0.25 | Great differentiation | Hartl & Clark |
| > 0.25 | Very great differentiation | Hartl & Clark |

---

## 5. Edge Cases and Corner Cases

### 5.1 Documented Edge Cases

| Case | Expected Behavior | Source |
|------|-------------------|--------|
| Identical populations | Fst = 0 | Wikipedia (panmixia) |
| Fixed differences (p1=1, p2=0) | Fst = 1.0 exactly | Wikipedia; math proof: pBar=0.5, var=0.25, het=0.25 |
| Empty populations | NaN (0/0) | scikit-allel / hierfstat report NaN |
| Single variant | Valid Fst calculation | Mathematical |
| Unequal sample sizes | Weighted by population size | Wright (1965) — $c_i = n_i/N$ |
| All loci fixed for one shared allele | NaN (0/0) | scikit-allel / hierfstat |

### 5.2 Numerical Considerations

| Issue | Handling | Source |
|-------|----------|--------|
| Division by zero (pBar = 0 or 1) | NaN | scikit-allel / hierfstat |
| High polymorphism | Arbitrarily low upper bound possible | Wikipedia |
| Small sample sizes | `Hudson` (Fst) and `WeirCockerham` (F-statistics) options correct for sampling; `Wright` is the plug-in value | Bhatia 2013; Weir & Cockerham 1984 |

---

## 6. Testing Methodology

### 6.1 Test Categories (Derived from Literature)

| Category | Description | Priority |
|----------|-------------|----------|
| Boundary conditions | Fst = 0 (identical), Fst = 1.0 (fixed) | Must |
| Value range invariant | 0 ≤ Fst ≤ 1 | Must |
| Matrix properties | Diagonal = 0, Symmetry | Must |
| Heterozygosity relationship | Fis, Fit, Fst partition | Should |
| Empty/edge inputs | Graceful handling | Must |

### 6.2 Recommended Test Datasets

**Test Case 1: Identical Populations**
- Pop1 = Pop2 = [(0.5, 100), (0.3, 100)]
- Expected: Fst = 0

**Test Case 2: Moderate Differentiation**
- Pop1 = [(0.9, 100), (0.8, 100)]
- Pop2 = [(0.1, 100), (0.2, 100)]
- Expected: Fst > 0 (significant differentiation)

**Test Case 3: Fixed Differences (Maximum Differentiation)**
- Pop1 = [(1.0, 100)]
- Pop2 = [(0.0, 100)]
- Expected: Fst = 1.0 (pBar=0.5, variance=0.25, het=0.25, ratio=1.0)

**Test Case 4: F-Statistics Components**
- Heterozygosity data with observed and expected values
- Verify Fis, Fit, Fst relationship: (1-Fit) = (1-Fis)(1-Fst)

---

## 7. Implementation Notes

### 7.1 CalculateFst

Implements Wright's variance-based Fst (Wright 1965):

```
For each locus:
  pBar = (n1*p1 + n2*p2) / (n1 + n2)   // Weighted mean
  variance = (n1*(p1-pBar)² + n2*(p2-pBar)²) / (n1+n2)
  het = pBar * (1 - pBar)

Fst = sum(variance) / sum(het)
```

This directly computes $F_{ST} = \sigma_S^2 / \bar{p}(1-\bar{p})$ from Wright (1965).

### 7.2 CalculateFStatistics

Uses heterozygosity-based definitions (Wikipedia F-statistics §Definitions):
- Hi = observed heterozygosity (individual level)
- Hs = expected heterozygosity within subpopulations
- Ht = expected heterozygosity in total population

Returns: Fis = 1 - Hi/Hs, Fit = 1 - Hi/Ht, Fst = 1 - Hs/Ht

The partition identity $(1-F_{IT}) = (1-F_{IS})(1-F_{ST})$ holds exactly:
$(H_I/H_S)(H_S/H_T) = H_I/H_T$ — algebraic, not approximate.

---

## 8. Evidence Summary

| Aspect | Status | Notes |
|--------|--------|-------|
| Definition | ✓ Complete | Wright (1965) variance-based Fst, Wikipedia Fixation_index §Definition |
| Formula | ✓ Complete | $F_{ST} = \sigma_S^2 / \bar{p}(1-\bar{p})$ — Wright (1965), Wikipedia |
| F-statistics | ✓ Complete | Heterozygosity-based Fis, Fit, Fst; Wikipedia F-statistics §Definitions |
| Partition | ✓ Complete | $(1-F_{IT}) = (1-F_{IS})(1-F_{ST})$ — exact algebraic identity |
| Invariants | ✓ Complete | 0 ≤ Fst ≤ 1, matrix properties, fixed differences = 1.0 |
| Reference data | ✓ Complete | Cavalli-Sforza (1994), Elhaik (2012), Hartl & Clark |
| Edge cases | ✓ Complete | Wikipedia, mathematical analysis |

---

## 9. Deviations and Assumptions

`Wright` (default) is the plug-in value of Wright's definition; `SampleSize` is the number of diploid individuals.

## 9.1 Reference cross-check (2026-12-23)

Opened: scikit-allel 1.3.13 `allel/stats/fst.py` (installed package, `weir_cockerham_fst`, `hudson_fst`); hierfstat 0.5-11 source (CRAN tarball, `R/nwc.R` `wc`). Bhatia et al. (2013) eq. 10 and Weir & Cockerham (1984) eqs. 2-4 are realised by these two implementations.

200 random diploid data sets (1–7 biallelic loci, 2–59 individuals per population): library vs scikit-allel θ/f/F/Hudson max |Δ| 4.4e-16; vs hierfstat θ/f max |Δ| 9.9e-16.

Test data (hetObs, n, p): locus 1 (20, 50, 0.4) / (24, 50, 0.5); locus 2 (30, 50, 0.5) / (14, 50, 0.3) → θ = 0.039591836734693873, f = 0.08372290692732665, F = 0.12, Hudson = 0.040404040404040. Single locus p = 0.8 vs 0.2, n = 100 → Hudson = 0.5270469997044044; 0.5 vs 0.5 → −0.005025125628140614.

---

## 10. Coverage Classification

### 10.1 Summary

| Category | Count | Action |
|----------|-------|--------|
| ✅ Covered | 16 | No changes |
| ⚠ Weak → Strengthened | 5 | Replaced range/permissive assertions with exact hand-calculated values |
| 🔁 Duplicate → Removed | 1 | `DifferentPopulations_ReturnsPositive` (subsumed by `MultiLocus_ExactValue`) |
| ❌ Missing → Implemented | 4 | Monomorphic, both-fixed-same, pairwise exact values, excess heterozygosity |
| **Total tests** | **25** | (was 22 → −1 duplicate + 4 new = 25) |

### 10.2 Strengthened Tests

| Test | Before | After |
|------|--------|-------|
| `UnequalSampleSizes_WeightedCalculation` | `> 0` and `≤ 1` | Exact: 0.006274… + comparison with equal-size Fst (4/21) |
| `ReturnsAllComponents` | `Fst ≥ 0`, `IsFinite` | Exact: Fis = 7/95, Fit = 19/195, Fst = 1/39 (data (24, 50, 0.5) / (14, 50, 0.3): B16 round 1 A4) |
| `HumanPopulationLikeDifferentiation` | Range 0.01–0.25 | Replaced with `MultiLocusModerate_ExactValue`: Fst = 1/19 (binary-exact inputs) |
| `WrightInterpretationScale` | `< 0.05` / `> 0.15` | Exact: 1/2499 (little) and 61/198 (very great) |
| `IslandModelConsistency` | Monotonicity only | Exact: 1/2499, 9/391, 49/351 + monotonicity |

### 10.3 Removed Duplicates

| Test | Reason |
|------|--------|
| `CalculateFst_DifferentPopulations_ReturnsPositive` | Same data as `MultiLocus_ExactValue` (pop1=0.9/0.8, pop2=0.1/0.2) with weaker assertion (`> 0` vs exact `0.50`) |

### 10.4 New Tests

| Test | Category | Evidence |
|------|----------|----------|
| `CalculateFst_MonomorphicSites_ReturnsZero` | Edge case | §5.1: "All monomorphic sites → Fst = 0" |
| `CalculateFst_BothFixedSameAllele_ReturnsZero` | Edge case | §5.2: "Division by zero (pBar = 0 or 1) → Return 0" |
| `CalculatePairwiseFst_ExactCellValues` | Correctness | Matrix values 1/99, 4/21, 3/25 from formula |
| `CalculateFStatistics_ExcessHeterozygosity_NegativeFis` | Theory | §3.1: "Fis can be negative with excess heterozygosity"; Fis = −2/3, Fit = −2/5, Fst = 4/25 |

### 10.5 Verification Against Theory

All expected values are derived from Wright's formulas independently:

- **CalculateFst**: $F_{ST} = \sigma_S^2 / \bar{p}(1-\bar{p})$ — each test hand-calculates $\bar{p}$, $\sigma_S^2$, and heterozygosity from inputs
- **CalculateFStatistics**: $F_{IS} = 1 - H_I/H_S$, $F_{IT} = 1 - H_I/H_T$, $F_{ST} = 1 - H_S/H_T$ — each test hand-calculates $H_I$, $H_S$, $H_T$ from raw counts
- **Partition identity**: $(1-F_{IT}) = (1-F_{IS})(1-F_{ST})$ — algebraic, holds exactly for heterozygosity ratios
- No test expected value was obtained by running the implementation first

## Heterozygote-count consistency rule (2026-12, B16 A4)

p is by definition the allele frequency of the genotyped individuals, p = c/(2n) with c = 2·n(AA) + H and
n(aa) = (2n − c − H)/2. So counts exist only if H ≤ min(c, 2n − c) and c − H is even. Frequencies are accepted
rounded to three decimals (|c/(2n) − p| ≤ 0.0005); p = 0 or 1 is taken as monomorphic (H = 0). This replaces
the earlier unsourced allowance 0.5 + 0.001n, which accepted e.g. H = 1 at p = 0, n = 1000.

## Multi-population, multi-allelic Weir & Cockerham and Nei & Chesser G_ST (2026-12-23, B16 audit A15, A16)

Sources opened: hierfstat 0.5.11 R source (`wc`, `basic.stats`, printed from the installed package), scikit-allel 1.3.13 `allel/stats/fst.py` (raw.githubusercontent.com), mmod `Gst_Nei`, `Gst_Hedrick`, `D_Jost`, `HsHt` (printed from the installed package; help page cites Nei 1973 and Nei & Chesser 1983). The primary papers (Weir & Cockerham 1984; Nei & Chesser 1983; Hedrick 2005; Jost 2008) were not opened: formulas were taken from the reference code and confirmed numerically.

- Weir & Cockerham: per allele, a, b, c with n̄, n_c for r populations (the r = 2 form in the existing section generalises unchanged); sums over alleles and loci; θ = Σa/Σ(a+b+c), F = 1 − Σc/Σ(a+b+c), f = 1 − Σc/Σ(b+c). Genotype with a missing allele = ungenotyped (hierfstat); a population with no data at a locus is dropped (hierfstat; scikit-allel keeps it in r and returns different values).
- Nei & Chesser (1983): H̃s, H̃t with the observed heterozygosity term, harmonic mean sample size, as hierfstat `basic.stats`; mmod uses 2ñ gametes without the heterozygosity term (a different, also sourced, estimator, offered as `AlleleSampling`).
- Oracle runs (not stored): 150 seeded random data sets (1-5 loci, 2-5 populations, 2-6 alleles, 3-30 individuals, 0/10/25 % missing): hierfstat wc θ/f 5e-16/7e-16; basic.stats overall 9e-16 .. 1.5e-15; mmod 1.2e-15 .. 2e-15; scikit-allel 149/150 sets 3e-16 (the other has an empty population at a locus: convention difference above). The stored test values are three of those data sets.
- Decisions: loci with r < 2 or n̄ ≤ 1 are skipped (b divides by n̄ − 1); an infinite/undefined statistic at a locus is left out of that statistic's mean over loci (hierfstat `is.na<-` + `na.rm`).

## Haploid input (2026-12-23)

R hierfstat 0.5.11, functions `wc` and `basic.stats` printed and run with `diploid=FALSE` on 3 populations (6, 5, 4 haploids), 3 multi-allelic loci with missing values: `CalculateWeirCockerhamHaploid` / `CalculateNeiGstHaploid` reproduce sigma components, FST, per-locus and overall statistics to 1e-11 (`PopulationGeneticsAnalyzer_HaploidDifferentiation_Tests.cs`).
