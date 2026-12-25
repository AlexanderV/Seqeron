# META-PROF-001: Taxonomic Profile Test Specification

## Test Unit Information

| Field | Value |
|-------|-------|
| **ID** | META-PROF-001 |
| **Area** | Metagenomics |
| **Canonical Methods** | `MetagenomicsAnalyzer.GenerateTaxonomicProfile` |
| **Complexity** | O(n) where n = number of classifications |
| **Invariants** | 0 ≤ abundance ≤ 1; Σ(kingdom abundances) = 1.0 (lower ranks ≤ 1.0); ClassifiedReads ≤ TotalReads |
| **Status** | ☑ Complete |

## Methods Under Test

| Method | Class | Type | Test Depth |
|--------|-------|------|------------|
| `GenerateTaxonomicProfile(classifications)` | MetagenomicsAnalyzer | Canonical | Deep |

## Evidence Sources

1. **Wikipedia — Metagenomics:** Taxonomic profiling, relative abundance normalization
2. **Wikipedia — Relative abundance distribution:** Abundance computation in ecological contexts
3. **Shannon (1948):** Shannon diversity index formula
4. **Simpson (1949):** Simpson concentration index formula
5. **Segata et al. (2012):** MetaPhlAn paper on taxonomic profiling methodology

## Test Categories

### MUST Tests (Evidence-Backed)

| ID | Test | Evidence | Justification |
|----|------|----------|---------------|
| M1 | Empty input returns TotalReads=0, ClassifiedReads=0, empty abundances | Standard robustness | No input → no output |
| M2 | Single classified read produces abundance=1.0 for that taxon | Abundance formula | 1/1 = 1.0 |
| M3 | Unclassified reads excluded from ClassifiedReads count | MetaPhlAn: unclassified excluded | Normalization correctness |
| M4 | Unclassified reads excluded from abundance denominator | MetaPhlAn/Wikipedia | Abundance = count / classified_total |
| M5 | TotalReads = |input classifications| | Counting invariant | Basic consistency |
| M6 | ClassifiedReads = count(non-unclassified) | Definition | Filtering correctness |
| M7 | ClassifiedReads ≤ TotalReads | Bound invariant | Logical constraint |
| M8 | Sum of kingdom abundances ≈ 1.0 | Normalization invariant | Abundances are fractions |
| M9 | Shannon diversity ≥ 0 | Shannon formula (−Σp·ln(p)) | ln(p) ≤ 0 for p ≤ 1 |
| M10 | Simpson diversity ∈ [0, 1] | Simpson formula (Σp²) | p ∈ [0,1] |
| M11 | Single species → Shannon = 0 | Shannon theory | No uncertainty |
| M12 | Single species → Simpson = 1.0 | Simpson theory | Certainty |
| M13 | Empty strings filtered from rank-specific abundances | Implementation note | Clean output |
| M14 | Multiple taxa with equal counts → equal abundances | Uniformity test | Fair distribution |

### SHOULD Tests

| ID | Test | Rationale |
|----|------|-----------|
| S1 | Uniform distribution produces expected Shannon value | Formula verification |
| S2 | Uniform distribution produces expected Simpson value | Formula verification |
| S3 | All ranks have consistent total counts | Cross-rank consistency |
| S4 | High skew produces exact Shannon and Simpson per formulas | Formula verification |

### COULD Tests

| ID | Test | Rationale |
|----|------|-----------|
| C1 | Large input processed efficiently | Scalability |
| C2 | Abundance values are exact (no floating point accumulation errors) | Numerical stability |

## Coverage Classification (2026-03-09)

### MUST Tests

| ID | Test Method | Classification | Notes |
|----|------------|----------------|-------|
| M1 | `EmptyInput_ReturnsEmptyProfile` | ✅ Covered | Exact values: 0 reads, empty maps, Shannon=0, Simpson=0 |
| M2 | `SingleClassification_AbundanceIsOne` | ✅ Covered | Exact: abundance=1.0 at all ranks |
| M3 | `UnclassifiedReads_ExcludedFromClassifiedCount` | ✅ Covered | Exact: TotalReads=3, ClassifiedReads=1 |
| M4 | `UnclassifiedReads_ExcludedFromAbundanceDenominator` | ✅ Covered | Exact: abundance=1.0 (not 0.5) |
| M5 | `TotalReads_EqualsInputCount` | ✅ Covered | Exact: TotalReads=4 |
| M6 | (Combined with M3) | ✅ Covered | ClassifiedReads verified in M3 test |
| M7 | `ClassifiedReads_LessThanOrEqualToTotalReads` | ✅ Covered | Exact: TotalReads=3, ClassifiedReads=2, plus inequality |
| M8 | `MultipleClassifications_AbundancesSumToOne` | ✅ Covered | Sum ≈ 1.0 at kingdom and species levels |
| M9 | `ShannonDiversity_IsNonNegative` | ✅ Covered | Exact: Shannon = ln(3) for 3 uniform species |
| M10 | `SimpsonDiversity_InZeroOneRange` | ✅ Covered | Exact: Simpson = 0.375 for [2,1,1] distribution |
| M11 | `SingleSpecies_ShannonIsZero` | ✅ Covered | Exact: Shannon = 0 |
| M12 | `SingleSpecies_SimpsonIsOne` | ✅ Covered | Exact: Simpson = 1.0 |
| M13 | `EmptyRankValues_FilteredFromAbundance` | ✅ Covered | Empty phylum/genus/species excluded |
| M14 | `EqualCounts_ProduceEqualAbundances` | ✅ Covered | Exact: each = 1/3 |

### SHOULD Tests

| ID | Test Method | Classification | Notes |
|----|------------|----------------|-------|
| S1 | `UniformDistribution_ExpectedShannonValue` | ✅ Covered | Exact: Shannon = ln(4) |
| S2 | `UniformDistribution_ExpectedSimpsonValue` | ✅ Covered | Exact: Simpson = 0.25 |
| S3 | `AllRanksPopulated_ConsistentTotals` | ✅ Covered | Sum = 1.0 at all 4 ranks |
| S4 | `HighSkew_ExactShannonAndSimpson` | ✅ Covered | Exact: p=[0.9,0.1] formula verification |

### Edge Case Tests (bonus)

| Test Method | Coverage | Notes |
|------------|----------|-------|
| `AllUnclassified_ReturnsEmptyAbundances` | ✅ Covered | Extension of M3/M4 |
| `EmptyKingdom_ExcludedFromProfile` | ✅ Covered | Empty kingdom filtered same as unclassified |

### Summary

- **Total**: 18 tests (14 MUST + 4 SHOULD + 0 COULD + 2 edge cases)
- ✅ Covered: 18 | ⚠ Weak: 0 | ❌ Missing: 0 | 🔁 Duplicate: 0

### Changes Applied (2026-03-09)

| Action | Test | Detail |
|--------|------|--------|
| ⚠→✅ Strengthened | M9 | `≥ 0` → exact `ln(3)` for 3 uniform species |
| ⚠→✅ Strengthened | M10 | `InRange(0,1)` → exact `0.375` for non-uniform [2,1,1] distribution |
| ⚠→✅ Strengthened | M7 | Added exact TotalReads=3, ClassifiedReads=2 alongside inequality |
| ❌→✅ Added | S3 | Cross-rank consistency: all 4 ranks sum to 1.0 |

### Reference cross-check tests (2026-09-28, scikit-bio 0.7.4)

| ID | Test Method | Reference |
|----|------------|-----------|
| R1 | `GenerateTaxonomicProfile_SpeciesCounts532_MatchesScikitBio` | `shannon([5,3,2])=1.0296530140645737`, `dominance=0.38` |
| R2 | `GenerateTaxonomicProfile_GenusOnlyReads_DiversityOnSpeciesCountsOnly` | species abundances 5/14, 3/14, 2/14 (sum 10/14); diversity on species counts only |
| R3 | `GenerateTaxonomicProfile_DiversityEqualsAlphaDiversityOfSpeciesAbundance` | same helpers as `CalculateAlphaDiversity` (no duplication) |

## Test File Structure

```
MetagenomicsAnalyzer_TaxonomicProfile_Tests.cs
├── #region Abundance Tests
│   ├── EmptyInput_ReturnsEmptyProfile [M1]
│   ├── SingleClassification_AbundanceIsOne [M2]
│   ├── MultipleClassifications_AbundancesSumToOne [M8]
│   ├── EqualCounts_ProduceEqualAbundances [M14]
│   └── EmptyRankValues_FilteredFromAbundance [M13]
├── #region Unclassified Handling
│   ├── UnclassifiedReads_ExcludedFromClassifiedCount [M3, M6]
│   ├── UnclassifiedReads_ExcludedFromAbundanceDenominator [M4]
│   └── AllUnclassified_ReturnsEmptyAbundances [edge]
├── #region Read Count Invariants
│   ├── TotalReads_EqualsInputCount [M5]
│   └── ClassifiedReads_LessThanOrEqualToTotalReads [M7]
└── #region Diversity Metrics
    ├── SingleSpecies_ShannonIsZero [M11]
    ├── SingleSpecies_SimpsonIsOne [M12]
    ├── ShannonDiversity_IsNonNegative [M9]
    ├── SimpsonDiversity_InZeroOneRange [M10]
    ├── UniformDistribution_ExpectedShannonValue [S1]
    ├── UniformDistribution_ExpectedSimpsonValue [S2]
    ├── HighSkew_ExactShannonAndSimpson [S4]
    ├── AllRanksPopulated_ConsistentTotals [S3]
    └── EmptyKingdom_ExcludedFromProfile [edge]
```

## Open Questions

None. Algorithm behavior is well-defined by sources.

## Decisions

| Decision | Rationale | Source |
|----------|-----------|--------|
| Shannon uses natural log (nats) | Shannon (1948) defines H with log base as unit choice; ln gives nats — standard in ecology | Wikipedia (Diversity index), Shannon (1948) |
| Simpson is concentration λ = Σpᵢ², not Gini-Simpson (1−λ) or inverse (1/λ) | Original Simpson (1949) definition | Wikipedia (Diversity index), Simpson (1949) |
| Empty input → Shannon = 0, Simpson = 0 | Empty sum convention: Σ over zero terms = 0; mathematical fact | Standard mathematics |

## Ranks, homonyms and taxon ids (2026-12-23, B17 F44)

| ID | Test | Expected | Source |
|----|------|----------|--------|
| R4 | class / order / family maps | reads per name / classified reads | same model as the other ranks |
| R5 | genus *Bacillus* in two lineages | one name-keyed row, two `Clades` rows (lineage; taxon ids 1386, 55087) | KrakenTools `make_kreport.py` / `kreport2mpa.py` |
| R6 | homonymous species | Shannon = ln 2 for one read each | per-taxid abundance |
| R7 | taxon id absent from the supplied taxonomy | `KeyNotFoundException` | contract |

## Bracken re-estimation (2026-12-23, B17 F47)

`MetagenomicsAnalyzer_Bracken_Tests`: distribution of two references (kmer2read_distr values), hand example of the
Bayesian redistribution (est_abundance.py values 82 / 57), threshold, `--estimate`, kmer_distrib parsing, errors.

