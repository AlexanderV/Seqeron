# Test Specification: POP-FST-001 (F-Statistics)

**Test Unit ID:** POP-FST-001
**Algorithm:** F-Statistics (Fst, Fis, Fit)
**Class:** PopulationGeneticsAnalyzer
**Date:** 2026-02-01
**Status:** Implemented (reviewed 2026-12-23)

---

## 1. Scope

### 1.1 Methods Under Test

| Method | Type | Test Depth |
|--------|------|------------|
| `CalculateFst(pop1, pop2)` | Canonical | Deep |
| `CalculateFStatistics(pop1Name, pop2Name, data)` | Canonical | Deep |
| `CalculatePairwiseFst(populations)` | Derived | Moderate |

### 1.2 Out of Scope

- Selection scanning (ScanForSelection uses Fst but is separate)
- Individual-level inbreeding coefficients (ROH-based)

---

## 2. Test Categories

### 2.1 Must Tests (Evidence-Based)

| ID | Test Case | Expected Result | Evidence |
|----|-----------|-----------------|----------|
| M1 | Identical populations | Fst = 0 | Wikipedia: "zero implies complete panmixia" |
| M2 | Fixed differences (p1=1.0, p2=0.0) | Fst = 1.0 | Wikipedia: "value of one implies... complete differentiation"; math proof: pBar=0.5, var=0.25, het=0.25 |
| M3 | Value range invariant | 0 ≤ Fst ≤ 1 | Wikipedia: "values range from 0 to 1" |
| M4 | Different populations | Fst > 0 | Mathematical definition |
| M5 | Empty populations | NaN (0/0) | scikit-allel / hierfstat |
| M9 | Hudson and Weir & Cockerham estimators | scikit-allel / hierfstat values | Bhatia 2013 eq. 10; Weir & Cockerham 1984 |
| M10 | Impossible input (negative n, p outside [0,1], hetObs with no integer genotype counts for p, i.e. p = (2·n_hom + H)/2n within ±0.0005; H > 0 at p = 0/1) | ArgumentOutOfRangeException | Genotype-count arithmetic |
| M6 | Pairwise matrix diagonal | All diagonal = 0 | Mathematical property |
| M7 | Pairwise matrix symmetry | Fst[i,j] = Fst[j,i] | Mathematical property |
| M8 | F-statistics components returned | Fis, Fit, Fst present | API contract |

### 2.2 Should Tests

| ID | Test Case | Expected Result | Rationale |
|----|-----------|-----------------|-----------|
| S1 | Moderate differentiation scenario | 0.05 < Fst < 0.25 | Realistic use case |
| S2 | Weighted by sample size | Larger samples have more weight | Wright (1965) - variance weighted by subpopulation sizes |
| S3 | Multiple loci aggregation | Combines across loci | Algorithm design |
| S4 | F-statistics partition relation | (1-Fit) = (1-Fis)(1-Fst) exactly | Wright's algebraic identity: (Hi/Hs)(Hs/Ht) = Hi/Ht |
| S5 | Three populations matrix | 3x3 symmetric matrix | Multi-population use |

### 2.3 Could Tests

| ID | Test Case | Expected Result | Rationale |
|----|-----------|-----------------|-----------|
| C1 | Reference population values | Match literature | Validation against Cavalli-Sforza |
| C2 | Large number of loci | Performance acceptable | Scalability |
| C3 | Single locus calculation | Valid result | Minimum input |

---

## 3. Test Data

### 3.1 Identical Populations (M1)
```csharp
var pop1 = [(0.5, 100), (0.3, 100)];
var pop2 = [(0.5, 100), (0.3, 100)];
// Expected: Fst = 0
```

### 3.2 Fixed Differences (M2)
```csharp
var pop1 = [(1.0, 100)];
var pop2 = [(0.0, 100)];
// Expected: Fst = 1.0 (Wright's variance Fst: pBar=0.5, var=0.25, het=0.25)
```

### 3.3 Moderate Differentiation (M4)
```csharp
var pop1 = [(0.9, 100), (0.8, 100)];
var pop2 = [(0.1, 100), (0.2, 100)];
// Expected: Fst > 0
```

### 3.4 F-Statistics Data (M8)
```csharp
var data = [
    (HetObs1: 20, N1: 50, HetObs2: 25, N2: 50, AlleleFreq1: 0.4, AlleleFreq2: 0.5),
    (HetObs1: 30, N1: 50, HetObs2: 15, N2: 50, AlleleFreq1: 0.5, AlleleFreq2: 0.3)
];
// Expected: FStatistics with Fis, Fit, Fst values
```

### 3.5 Three Populations (S5)
```csharp
var populations = [
    ("Pop1", [(0.5, 100)]),
    ("Pop2", [(0.6, 100)]),
    ("Pop3", [(0.9, 100)])
];
// Expected: 3x3 symmetric matrix with diagonal = 0
```

---

## 4. Invariants to Assert

### 4.1 Value Range
```csharp
Assert.That(fst, Is.InRange(0.0, 1.0));
```

### 4.2 Matrix Properties
```csharp
Assert.Multiple(() => {
    Assert.That(matrix[0, 0], Is.EqualTo(0));  // Diagonal
    Assert.That(matrix[0, 1], Is.EqualTo(matrix[1, 0]));  // Symmetric
});
```

### 4.3 Non-negative for Different Populations
```csharp
Assert.That(fst, Is.GreaterThanOrEqualTo(0));
```

---

## 5. Implementation

### 5.1 Algorithm

`CalculateFst` implements Wright's variance-based Fst (Wright 1965):

$$F_{ST} = \frac{\sigma_S^2}{\bar{p}(1-\bar{p})}$$

Where $\sigma_S^2 = \sum c_i (p_i - \bar{p})^2$ with $c_i = n_i / N$ (population-size weights).

Multi-locus Fst uses the ratio-of-sums estimator: $F_{ST} = \sum_l \sigma_{S,l}^2 / \sum_l \bar{p}_l(1-\bar{p}_l)$.

`CalculateFStatistics` uses heterozygosity-based definitions (Wikipedia F-statistics §Definitions):
- $F_{IS} = 1 - H_I/H_S$
- $F_{IT} = 1 - H_I/H_T$
- $F_{ST} = 1 - H_S/H_T$

The partition $(1-F_{IT}) = (1-F_{IS})(1-F_{ST})$ is an algebraic identity for this computation.

---

## 6. Test Structure

```
PopulationGeneticsAnalyzer_FStatistics_Tests.cs
├── CalculateFst Tests
│   ├── CalculateFst_IdenticalPopulations_ReturnsZero
│   ├── CalculateFst_FixedDifferences_ReturnsOne
│   ├── CalculateFst_ValueRange_BetweenZeroAndOne
│   ├── CalculateFst_EmptyPopulations_ReturnsNaN
│   ├── CalculateFst_SingleLocus_ExactValue
│   ├── CalculateFst_MultiLocus_ExactValue
│   └── CalculateFst_UnequalSampleSizes_WeightedCalculation
├── CalculatePairwiseFst Tests
│   ├── CalculatePairwiseFst_ThreePopulations_CorrectDimensions
│   ├── CalculatePairwiseFst_DiagonalIsZero
│   ├── CalculatePairwiseFst_SymmetricMatrix
│   ├── CalculatePairwiseFst_AllValuesInRange
│   └── CalculatePairwiseFst_ExactCellValues
├── CalculateFStatistics Tests
│   ├── CalculateFStatistics_ReturnsAllComponents
│   ├── CalculateFStatistics_PopulationNamesPreserved
│   ├── CalculateFStatistics_EmptyData_ReturnsNaN
│   ├── CalculateFStatistics_ComponentsInValidRange
│   ├── CalculateFStatistics_PartitionRelationship_ExactIdentity
│   └── CalculateFStatistics_HandCalculated_ExactValues
├── Reference Data Validation Tests
│   ├── CalculateFst_MultiLocusModerate_ExactValue
│   ├── CalculateFst_WrightInterpretationScale_ExactValues
│   ├── CalculateFst_FixedAlleles_MultiLoci_ReturnsOne
│   └── CalculateFst_IslandModelConsistency_ExactValuesAndMonotonic
└── Missing Coverage Tests
    ├── CalculateFst_MonomorphicSites_ReturnsZero
    ├── CalculateFst_BothFixedSameAllele_ReturnsNaN
    ├── CalculatePairwiseFst_ExactCellValues
    └── CalculateFStatistics_ExcessHeterozygosity_NegativeFis
```

---

## 7. Decisions

| Decision | Rationale |
|----------|-----------|
| Wright's variance Fst is the default; Hudson (CalculateFst) and Weir & Cockerham (CalculateFStatistics) selectable | Plug-in definition for known frequencies; finite-sample estimators for samples |
| Undefined statistics are NaN | As scikit-allel / hierfstat |
| Partition formula tested as exact identity | $(H_I/H_S)(H_S/H_T) = H_I/H_T$ — algebraic, not approximate |
| Hand-calculated verification tests | Ensures implementation matches formula, not just "green tests" |
| Assert Fst = 1.0 for fixed differences | Mathematical certainty: pBar=0.5, var=0.25, het=0.25, ratio=1.0 || Exact binary fractions for FP-sensitive tests | Avoids IEEE 754 representation errors in hand-calculated expected values |
| Excess heterozygosity test (Fis < 0) | Verifies negative Fis case documented in Wikipedia |
| Removed duplicate DifferentPopulations test | Subsumed by MultiLocus_ExactValue with same data and exact assertion |
---

## 8. Deviations and Assumptions

None.

---

## 9. Multi-population / multi-allelic additions (2026-12-23, B16 audit A15, A16)

New tests in `PopulationGeneticsAnalyzer_WeirCockerhamGst_Tests.cs` (24) and MCP `WeirCockerhamFstTests`, `NeiGstTests`:

| Test | Evidence |
|------|----------|
| `WeirCockerham_MatchesHierfstatAndScikitAllel` (3 data sets, 2 loci, 3-4 populations, 2-6 alleles, 8-25 % missing) | hierfstat 0.5-11 `wc` (θ, f; overall and per locus), scikit-allel 1.3.13 (F) |
| `WeirCockerham_PartitionIdentityHolds` | 1 - F = (1 - f)(1 - θ), algebraic |
| `WeirCockerham_TwoPopulationsBiallelic_EqualsCalculateFStatistics` | same estimator, genotype vs summary-count input |
| `WeirCockerham_PopulationOrderAndAlleleLabelsDoNotMatter`, `..._HalfMissingGenotypeCountsAsUngenotyped`, `..._FixedDifferentialAlleles_ThetaIsOne`, `..._Monomorphic_IsNaN`, `..._LocusWithOnePopulationOrUnitSampleSize_IsSkipped`, `..._NullInput_Throws` | invariants / edge cases (hierfstat treats an individual with one missing allele as ungenotyped; r < 2 or n̄ ≤ 1 undefined) |
| `NeiChesser_MatchesHierfstatBasicStats` (same 3 data sets) | hierfstat `basic.stats`: Ho, Hs, Ht, Dst, Dstp, Htp, Fst (= Gst), Fstp, Fis, Dest; per locus and overall |
| `AlleleSampling_MatchesMmod` | R mmod `Gst_Nei`, `Gst_Hedrick`, `D_Jost` per locus and global |
| `NeiChesser_HedrickEqualsStandardisedForm`, `NeiGst_UndefinedLoci_AreNaNAndLeftOutOfMeans`, `NeiGst_InvalidArguments_Throw` | definitions, NaN/means rule, arguments |

Reference comparison outside the unit tests (not stored): 150 random data sets, every statistic agrees to < 2e-15.

---

## Haploid input (2026-12-23)

| ID | Test (`PopulationGeneticsAnalyzer_HaploidDifferentiation_Tests.cs`) | Status |
|----|------|--------|
| H1 | `CalculateWeirCockerhamHaploid_MatchesHierfstatWc` | ✅ |
| H2 | `CalculateNeiGstHaploid_MatchesHierfstatBasicStats` | ✅ |
| H3 | `HaploidStatistics_NullInput_Throws` | ✅ |
