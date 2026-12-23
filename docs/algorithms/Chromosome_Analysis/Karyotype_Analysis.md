# Karyotype Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-KARYO-001 |
| Related Projects | N/A |
| Implementation Status | N/A |
| Last Reviewed | 2026-12-22 |

## 1. Overview

Karyotype analysis summarizes chromosome composition by counting chromosomes, separating autosomes from sex chromosomes, and reporting whole-chromosome count abnormalities. In this repository, `AnalyzeKaryotype` operates on an explicit list of chromosome tuples, while `DetectPloidy` estimates ploidy from read depths calibrated to a known diploid depth and `EstimatePloidyFromSegmentedDepth` from an uncalibrated segmented profile (Ginkgo sum-of-squares).[5] The terminology for monosomy, trisomy, tetrasomy, and pentasomy follows standard cytogenetic usage.[1][3] The implementation is intentionally compact: it is useful for chromosome-set summaries and depth-based ploidy heuristics, but it does not model cytogenetic morphology or banding.[1][4]

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A karyotype is the complete chromosome complement of a cell, including chromosome number and the organization of the chromosome set.[1] The existing repository documentation also highlights standard ploidy terminology.[2]

| State | Meaning |
|-------|---------|
| Haploid (`n`) | One chromosome set |
| Diploid (`2n`) | Two chromosome sets |
| Polyploid (`>2n`) | More than two chromosome sets |

Aneuploidy refers to gain or loss of individual chromosomes rather than whole chromosome sets.[3] Examples already documented in the repository include Down syndrome (trisomy 21) and Turner syndrome (monosomy X).[3]

### 2.2 Core Model

`AnalyzeKaryotype` uses absolute chromosome-copy counts per chromosome group and labels any non-expected autosome count with standard cytogenetic terminology. Sex chromosomes are judged by their total number, as sex-chromosome aneuploidies are named: 45,X is a monosomy, 47,XXX / 47,XXY / 47,XYY are trisomies, 48,XXYY a tetrasomy, 49,XXXXY a pentasomy.[6] A Y without an X (46,YY) has a normal total, but such embryos "are presumed to be non-viable"[7]: the X is missing, and this is reported as `Nullisomy chrX` (for W without Z, `Nullisomy chrZ`). `DetectPloidy` uses the ratio between the median normalized depth and an expected diploid depth to estimate the most likely ploidy level, with a confidence score that decreases as the observed ratio moves away from an integer copy-state boundary.[2][3]

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Autosome copies use a shared base name with optional numeric suffixes such as `chr1_1`, `chr1_2`. | Homologous chromosomes can be split into separate groups and abnormalities can be under- or over-counted. |
| ASM-02 | `normalizedDepths` are on a scale where diploid material is represented by `expectedDiploidDepth`. | Depths divided by their own mean or median carry no absolute scale and always give 2; use `EstimatePloidyFromSegmentedDepth`. |
| ASM-03 | The caller states the reference ploidy. | A complete triploid set analysed with ploidy 2 is reported as trisomic for every chromosome. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `TotalChromosomes == AutosomeCount + SexChromosomes.Count`. | `AnalyzeKaryotype` partitions the input into autosomes and sex chromosomes before computing the summary. |
| INV-02 | `TotalGenomeSize` equals the sum of input chromosome lengths, and `MeanChromosomeLength` is derived from that total when chromosomes are present. | The implementation computes both directly from the materialized input list. |
| INV-03 | `HasAneuploidy` is true exactly when the abnormality list is non-empty. | The flag is computed as `Abnormalities.Count > 0`. |
| INV-04 | `DetectPloidy` returns `PloidyLevel` in `[1, maxPloidy]` (default 8) and `Confidence` in `[0, 1]` for non-empty input, and `(2, 0)` for empty input. | The implementation clamps both values, rejects non-finite or negative depths, and special-cases empty input. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `[AnalyzeKaryotype] chromosomes` | `IEnumerable<(string Name, long Length, bool IsSexChromosome)>` | required | Chromosome descriptors used to build a karyotype summary. | Empty input returns a zeroed `Karyotype`. Autosomes are grouped by base name after removing an underscore followed by decimal digits; versionless RefSeq accessions (`NC_000001`) are kept whole. |
| `[AnalyzeKaryotype] expectedPloidyLevel` | `int` | `2` | Expected autosome copy count used to decide whether a group is abnormal. | ≥ 1. Copied into the returned `Karyotype.PloidyLevel` for non-empty input. |
| `[AnalyzeKaryotype] expectedSexChromosomeCount` | `int?` | `null` | Expected total number of sex chromosomes. | ≥ 0. `null` = `expectedPloidyLevel`, assessed only when sex chromosomes are present. |
| `[AnalyzeKaryotype] expectedAutosomes` | `IEnumerable<string>?` | `null` | Autosomes that must be present; a missing one is a `Nullisomy`. | `null` = not checked. |
| `[DetectPloidy] normalizedDepths` | `IEnumerable<double>` | required | Depth values used to estimate ploidy. | Finite, ≥ 0. Empty input returns `(2, 0)`. |
| `[DetectPloidy] expectedDiploidDepth` | `double` | `1.0` | Baseline depth corresponding to diploid material. | Finite, > 0. Used as the denominator for the median-depth ratio. |
| `[DetectPloidy] maxPloidy` | `int` | `8` | Upper clamp. | ≥ 1. |
| `[EstimatePloidyFromSegmentedDepth] segmentedDepths` | `IEnumerable<double>` | required | Depth per equal-sized bin, each set to its segment median. | Finite, ≥ 0, not all 0. |
| `[EstimatePloidyFromSegmentedDepth] minPloidy, maxPloidy, step` | `double` | `1.5, 6, 0.05` | Candidate grid (Ginkgo defaults). | Positive, ascending. |
| `[EstimatePloidyFromSegmentedDepth] priorPloidy` | `double?` | `null` | Independent estimate; only candidates closer than 0.4 are used. | At least one candidate must qualify. |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Karyotype.TotalChromosomes` | `int` | Number of chromosome tuples provided to `AnalyzeKaryotype`. |
| `Karyotype.AutosomeCount` | `int` | Number of chromosomes marked as non-sex chromosomes. |
| `Karyotype.SexChromosomes` | `IReadOnlyList<string>` | Names of chromosomes flagged as sex chromosomes. |
| `Karyotype.TotalGenomeSize` | `long` | Sum of all chromosome lengths. |
| `Karyotype.MeanChromosomeLength` | `double` | Average chromosome length across the input set. |
| `Karyotype.PloidyLevel` | `int` | Expected ploidy used for the analysis, or `0` for empty input. |
| `Karyotype.HasAneuploidy` | `bool` | Whether `Abnormalities` is non-empty. |
| `Karyotype.Abnormalities` | `IReadOnlyList<string>` | Abnormality labels such as `Trisomy chr21`, `Monosomy chrX` or `Trisomy sex chromosomes (chrX, chrX, chrY)`. |
| `DetectPloidy.PloidyLevel` | `int` | Median-depth-based ploidy estimate. |
| `DetectPloidy.Confidence` | `double` | Distance-to-integer score for that estimate (not a probability). |
| `DepthPloidyEstimate` | record | `Ploidy` (mean copy number), `SumOfSquares`, integer `CopyNumbers` per bin. |

### 3.3 Preconditions and Validation

`AnalyzeKaryotype` materializes its input and returns an empty `Karyotype` when no chromosomes are provided. Null input, a ploidy below 1 or a negative sex-chromosome count throws. The helper that derives a chromosome base name strips only an underscore followed by decimal digits, so names outside that convention are treated literally. `DetectPloidy` materializes and sorts the input values, computes the median of the list, rounds `ratio * 2` to the nearest ploidy (half-to-even), clamps the result to `[1, maxPloidy]`, and returns `(2, 0)` when no depths are supplied. A NaN, infinite or negative depth throws.

## 4. Algorithm

### 4.1 High-Level Steps

1. Materialize the chromosome list or normalized-depth sequence.
2. For `AnalyzeKaryotype`, partition chromosomes into sex chromosomes and autosomes.
3. Group autosomes by base chromosome name and mark any group whose count differs from `expectedPloidyLevel` with an absolute cytogenetic term.
   Compare the total number of sex chromosomes with its expectation in the same way. For ploidy 2 or more, add a nullisomy of X when Y is present without X, and of Z when W is present without Z.
4. Compute total chromosome count, total genome size, and mean chromosome length, then return a `Karyotype` summary.
5. For `DetectPloidy`, sort the depth values and compute the true median.
6. Convert the median-depth ratio into a rounded ploidy estimate, clamp it to `[1, maxPloidy]`, compute confidence from the distance to the nearest integer copy state, and return the result.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The repository implementation uses the following operational rules for ploidy estimation:

```text
medianDepth = median(sortedDepths)
ratio = medianDepth / expectedDiploidDepth
ploidy = round(ratio * 2)
ploidy = clamp(ploidy, 1, maxPloidy)
fractionalPart = |ratio * 2 - ploidy|
confidence = max(0, 1 - fractionalPart * 2)
```

`EstimatePloidyFromSegmentedDepth` follows the "SoS Method" block of Ginkgo `scripts/process.R`:[5]

```text
profile = depths / mean(depths)
for m in 1.5, 1.55, ..., 6.0 (only |m - prior| < 0.4 when a prior is given):
    error(m) = sum((profile * m - round(profile * m))^2)
ploidy = m with the smallest error (lowest m on a tie)
copyNumbers = round(profile * ploidy)
```

Autosome group counts are labeled with the following absolute terms: `0 -> Nullisomy`, `1 -> Monosomy`, `2 -> Disomy`, `3 -> Trisomy`, `4 -> Tetrasomy`, `5 -> Pentasomy`, and `Polysomy (N copies)` for higher counts.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `AnalyzeKaryotype` | `O(n)` | `O(n)` | `n` is the number of chromosome tuples. |
| `DetectPloidy` | `O(n log n)` | `O(n)` | Sorting the depth values dominates the median calculation. |
| `EstimatePloidyFromSegmentedDepth` | `O(n · g)` | `O(n)` | `g` = grid size (91 by default). |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ChromosomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs)

- `ChromosomeAnalyzer.AnalyzeKaryotype(...)`: builds a `Karyotype` summary from chromosome tuples.
- `ChromosomeAnalyzer.DetectPloidy(...)`: estimates ploidy from calibrated depth values; the median is `StatisticsHelper.Median`.
- `ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(...)`: Ginkgo sum-of-squares ploidy (MCP `estimate_ploidy_from_segmented_depth`).

### 5.2 Current Behavior

`AnalyzeKaryotype` evaluates autosome groups, optionally the presence of `expectedAutosomes`, and the total number of sex chromosomes. The method strips only underscore-plus-digits suffixes when collapsing names to a base chromosome identifier. `DetectPloidy` returns `(2, 0)` for empty input, uses the exact median of the sorted depth list, and clamps extreme estimates into the range `[1, maxPloidy]`.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Absolute cytogenetic terminology such as `Monosomy`, `Trisomy`, `Tetrasomy`, and `Pentasomy` is used for chromosome counts.[3]
- Sex-chromosome aneuploidy is named by the total number of sex chromosomes.[6]
- `EstimatePloidyFromSegmentedDepth` reproduces the Ginkgo sum-of-squares ploidy.[5]
- Diploid-like, haploid-like, and tetraploid-like depth ratios map to `2`, `1`, and `4` respectively in the ploidy estimator.[2][3]

**Intentionally simplified:**

- `AnalyzeKaryotype` treats chromosome abnormality detection as a count-comparison problem; **consequence:** morphology, centromere position, and banding-pattern information are outside the result contract.
- `DetectPloidy` uses only the median depth; **consequence:** copy-number heterogeneity is collapsed into a single global estimate. **users should rely on:** `EstimatePloidyFromSegmentedDepth` for a segmented profile, and the oncology ASCAT-style methods for tumour/normal mixtures.
- The composition check knows only the names X, Y, Z and W, with or without `chr`; **consequence:** other names (X1, Y2, scaffolds) are assessed by their total only.

**Not implemented:**

- Analysis of an observed (stained) banding pattern or of a structural karyotype. [G_Band_Prediction.md](G_Band_Prediction.md) predicts bands from
  a sequence; `DetectRearrangements` finds rearrangements between assemblies.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | A flat depth profile fits every integer ploidy equally. | Property of the data | `EstimatePloidyFromSegmentedDepth` returns 2 (lowest integer on the grid) unless `priorPloidy` is given. | accepted | Same behaviour as Ginkgo.[5] |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty chromosome list | Returns a zeroed `Karyotype` with no abnormalities. | Source code special-cases empty input. |
| Empty depth list | Returns `(2, 0)`. | The implementation treats diploid as the default with zero confidence when no data are available. |
| `ratio = 0.5` | Returns ploidy `1` with high confidence. | This is the documented haploid boundary case. |
| `ratio = 1.0` | Returns ploidy `2` with high confidence. | This is the documented diploid boundary case. |
| `ratio = 2.0` | Returns ploidy `4` with high confidence. | This is the documented tetraploid boundary case. |
| Extreme depth ratios | Ploidy is clamped into `[1, maxPloidy]`, confidence 0. | The implementation bounds the estimate to a fixed range. |

### 6.2 Limitations

The repository implementation provides count-based karyotype summaries and a depth-based ploidy heuristic, not a full cytogenetic analysis. `AnalyzeKaryotype` depends on a chromosome-naming convention to group homologs. `DetectPloidy` reduces the entire depth profile to a single median-derived estimate, so it does not distinguish mixed ploidy states or regional copy-number structure.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ChromosomeAnalyzer_Karyotype_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Karyotype_Tests.cs) — covers `INV-01`, `INV-02`, `INV-03`, `INV-04`
- Test specification: [CHROM-KARYO-001.md](../../../tests/TestSpecs/CHROM-KARYO-001.md)
- Related algorithms: [Aneuploidy_Detection.md](Aneuploidy_Detection.md)
- Related algorithms: [Centromere_Analysis.md](Centromere_Analysis.md)
- Related algorithms: [Telomere_Analysis.md](Telomere_Analysis.md)

## 8. References

1. Wikipedia contributors. 2026. Karyotype. Wikipedia. https://en.wikipedia.org/wiki/Karyotype
2. Wikipedia contributors. 2026. Ploidy. Wikipedia. https://en.wikipedia.org/wiki/Ploidy
3. Wikipedia contributors. 2026. Aneuploidy. Wikipedia. https://en.wikipedia.org/wiki/Aneuploidy
4. Tjio JH, Levan A. 1956. The chromosome number of man. Hereditas. N/A
5. Garvin T, Aboukhalil R, Kendall J, et al. 2015. Interactive analysis and assessment of single-cell copy-number variations. Nat Methods 12:1058-1060. Code: https://github.com/robertaboukhalil/ginkgo (`scripts/process.R`)
6. Sex chromosome aneuploidies, review. PMC10491423. https://pmc.ncbi.nlm.nih.gov/articles/PMC10491423
7. Advances in diagnostics and management of gestational trophoblastic disease. 2022. Radiol Oncol. https://doi.org/10.2478/raon-2022-0038 (PMC9784364)
