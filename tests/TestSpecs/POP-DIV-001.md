# Test Specification: POP-DIV-001

**Test Unit ID:** POP-DIV-001
**Title:** Diversity Statistics
**Algorithm Group:** Population Genetics
**Status:** Complete
**Last Updated:** 2026-12-23

> 2026-12-23 review (B16). Contract changes, which supersede the older rows below: undefined statistics are NaN
> (n < 2, L = 0, S = 0 or n < 4 for Tajima's D), not 0; gaps / N / ambiguity codes remove the column (complete
> deletion, ape/pegas), case and U/T are folded; unequal lengths throw; `HeterozygosityObserved` is NaN and
> `HeterozygosityExpectedUnbiased` / `AnalyzedSites` were added; `TestTajimasD` returns pegas' P-values;
> `CalculateObservedHeterozygosity(genotypes)` is the genotype-based quantity.

---

## Scope

### Canonical Methods (Deep Testing Required)

| Method | Class | Complexity |
|--------|-------|------------|
| `CalculateNucleotideDiversity(seqs)` | PopulationGeneticsAnalyzer | O(n² × m) |
| `CalculateWattersonTheta(S, n, L)` | PopulationGeneticsAnalyzer | O(n) |
| `CalculateTajimasD(k̂, S, n)` | PopulationGeneticsAnalyzer | O(n) |
| `CalculateDiversityStatistics(seqs)` | PopulationGeneticsAnalyzer | O(n² × m) |

---

## Test Cases

### MUST Tests (Required - Evidence-Based)

#### CalculateNucleotideDiversity

| ID | Test Case | Evidence Source | Expected |
|----|-----------|-----------------|----------|
| ND-M01 | Identical sequences → π = 0 | Definition (Nei & Li 1979) | 0 |
| ND-M02 | All different (2 seqs, all positions) → π = 1.0 | Definition | 1.0 |
| ND-M03 | Single sequence → π undefined | pegas nuc.div (0/0) | NaN |
| ND-M04 | Wikipedia Tajima's D example (n=5, L=20, total pairwise diffs=20, comparisons=10) | Wikipedia Tajima's D | k̂ = 2.0, π = 0.1 |
| ND-M05 | Empty input → π undefined | 0/0 | NaN |
| ND-M06 | π is always non-negative | Range invariant | π ≥ 0 |

#### CalculateWattersonTheta

| ID | Test Case | Evidence Source | Expected |
|----|-----------|-----------------|----------|
| WT-M01 | S=10, n=10, L=1000 → θ ≈ 0.00353 | Wikipedia Watterson | 0.00353 (±0.0005) |
| WT-M02 | S=0 → θ = 0 | Definition | 0 |
| WT-M03 | n < 2 → θ undefined | a₁ = 0 | NaN |
| WT-M04 | L = 0 → NaN; negative → throws | per-site definition | NaN / ArgumentOutOfRangeException |
| WT-M05 | n=2 (minimum valid) → θ = S / (1 × L) | a₁ = 1 for n=2 | S/L |
| WT-M06 | θ is always non-negative | Range invariant | θ ≥ 0 |

#### CalculateTajimasD

| ID | Test Case | Evidence Source | Expected |
|----|-----------|-----------------|----------|
| TD-M01 | k̂ = S/a₁ (neutral evolution) → D = 0 | Wikipedia: neutral evolution | D = 0 |
| TD-M02 | k̂ << S/a₁ → D < 0 (negative) | Wikipedia: positive selection | D < 0 |
| TD-M03 | k̂ >> S/a₁ → D > 0 (positive) | Wikipedia: balancing selection | D > 0 |
| TD-M04 | S = 0 → D undefined | pegas tajima.test | NaN |
| TD-M05 | n < 4 → D undefined | e₁ = e₂ = 0; pegas tajima.test | NaN |
| TD-M06 | n = 4, S = 1, k̂ = 2/3 | smallest defined n | D = 1.632993 |

#### CalculateDiversityStatistics

| ID | Test Case | Evidence Source | Expected |
|----|-----------|-----------------|----------|
| DS-M01 | Returns all metrics (SampleSize, S, π, θ, D) | Integration | All fields populated |
| DS-M02 | Single sequence → undefined | Edge case | π, θ, D NaN; S=0 |
| DS-M03 | Empty input → undefined | Edge case | NaN; S=0 |
| DS-M04 | SampleSize matches input count | Consistency | n = seqList.Count |
| DS-M05 | SegregratingSites correctly counted | Definition | Matches manual count |

### SHOULD Tests (Recommended)

| ID | Test Case | Rationale |
|----|-----------|-----------|
| ND-S01 | 3+ sequences with partial polymorphism | Real-world scenario |
| WT-S01 | Various sample sizes (n=3,5,10,20) | Harmonic number accuracy |
| DS-S01 | Heterozygosity values are in [0,1] | Range validation |
| DS-S02 | Identical sequences → zero segregating sites | Zero-diversity invariant |

### COULD Tests (Reference Validation)

| ID | Test Case | Rationale |
|----|-----------|-----------|
| TD-C01 | Wikipedia Tajima's D full hand-calculation (n=5, S=4, k̂=2.0 → D ≈ 0.273) | Exact numerical verification against Wikipedia |
| TD-C02 | End-to-end: Wikipedia sequences → CalculateDiversityStatistics → D ≈ 0.273, π = 0.1 | Full pipeline verification |

---

## Added reference tests (2026-12-23)

| Test | Reference | Expected |
|------|-----------|----------|
| `CalculateDiversityStatistics_MissingData_MatchesPegas` | pegas 1.4 / ape 5.7.1 | L=16, S=6, π=0.1375, θ=0.1642335766, D=−0.9316883435, P=0.3514976 / 0.4538913 |
| `TestTajimasD_LargeSamples_MatchScipy` | scipy 1.18.1 norm/beta | n=20000: D=5.306948062, n=50000: D=5.835550941 |
| `CalculateObservedHeterozygosity_Genotypes_MatchesScikitAllel` | scikit-allel 1.3.13 | 0.4 |
| `CalculateDiversityStatistics_UnequalLengths_Throws` | alignment contract | ArgumentException |

## Added available-case tests (WP8)

| Test | Reference | Expected |
|------|-----------|----------|
| `CalculateDiversityStatistics_AvailableCase_MatchesPixy` | pixy 2.2.6, scikit-allel 1.3.13 | π=25/118, θ=0.1313868613, D=1.5412763307 |
| `CalculateDiversityStatistics_AvailableCase_MultiallelicAndEmptyColumns_MatchesPixy` | pixy 2.2.6 | π=0.4, θ=0.3284671533, D=−2.8430506790, missing 45 |
| `CalculateDiversityStatistics_AvailableCase_NoMissingData_EqualsCompleteDeletion` | identity | equal values |
| `CalculateDiversityStatistics_AvailableCase_UndefinedValues` | contract | NaN / throw |

## Invariants

1. π ≥ 0 and θ ≥ 0 whenever defined; identical sequences give π = θ = 0.
2. π = Σ d_ij / (C(n,2)·L) over complete columns; unbiased gene diversity = π; expected = π·(n−1)/n.
3. sign(D) = sign(k̂ − S/a₁) for S ≥ 1, n ≥ 4.

---

## Test File

`Seqeron.Genomics.Tests/PopulationGeneticsAnalyzer_Diversity_Tests.cs`
