# Test Specification: EPIGEN-DMR-001

**Test Unit ID:** EPIGEN-DMR-001
**Area:** Epigenetics
**Algorithm:** Differentially Methylated Region (DMR) detection — methylKit pipeline: fixed-grid tiling, `unite`, pooled meth.diff, Fisher's exact test, SLIM/BH q-values, q + difference cutoffs
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23 (B15 review)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Akalin et al. (2012) methylKit, Genome Biology 13:R87 | 1/3 | https://doi.org/10.1186/gb-2012-13-10-r87 (PMC3491415) | 2026-06-13 |
| 2 | methylKit `tileMethylCounts` man page | 3 | https://github.com/al2na/methylKit/blob/master/man/tileMethylCounts-methods.Rd | 2026-06-13 |
| 3 | methylKit `getMethylDiff` source (diffMeth.R) | 3 | https://rdrr.io/github/vd4mmind/methylkit/src/R/diffMeth.R | 2026-06-13 |
| 4 | methylKit `calculateDiffMeth` man page | 3 | https://github.com/al2na/methylKit/blob/master/man/calculateDiffMeth-methods.Rd | 2026-06-13 |
| 5 | Fisher's exact test (hypergeometric formula, worked example) | 4 | https://en.wikipedia.org/wiki/Fisher's_exact_test | 2026-06-13 |

### 1.2 Key Evidence Points

1. A DMR is a genomic region of adjacent CpG sites that are differentially methylated; per-site methylation level = C/(C+T) — Source 1.
2. Default cutoffs: q-value < 0.01 and %methylation difference > 25% (strict `>`); `difference=25`, `qvalue=0.01` — Sources 1, 3.
3. Hyper-methylated = higher methylation than control (`meth.diff > difference`); hypo-methylated = lower (`meth.diff < -difference`) — Sources 1, 3.
4. Tiling defaults: `win.size=1000`, `step.size=1000`; tiles summarize methylated/unmethylated counts over the window — Source 2.
5. With one sample per group (no replicates) the Fisher's exact test is applied for differential methylation — Source 4.
6. (B15) methylKit pipeline: fixed grid windows `1 + k·win.size`; per-sample pooled counts, `cov.bases` per sample; `unite` keeps windows in both samples; `meth.diff` of pooled counts; q-values (default SLIM) over all tested windows; select `qvalue < 0.01 & |meth.diff| > 25` — methylKit 1.40.0 source `R/regionalize.R`, `R/diffMeth.R`.
7. Fisher's exact single-table probability `p = (a+b)!(c+d)!(a+c)!(b+d)! / (a!b!c!d!n!)`; two-sided p = sum of probabilities of all same-margin tables with probability ≤ observed. Worked example a=1,b=9,c=11,d=3 → p ≈ 0.001346076 — Source 5.

### 1.3 Documented Corner Cases

- Empty input → no tiles, no DMRs (Source 2).
- Window with too few covered cytosines → not a region (Sources 1, 2, `cov.bases`).
- Degenerate group (zero coverage in a group within a window) → Fisher exact p = 1.0 (Source 5, fixed-margin degenerate table).

### 1.4 Known Failure Modes / Pitfalls

1. Using a non-strict `>=` cutoff instead of strict `>` over-calls boundary windows — Source 3 (`meth.diff > difference`).
2. Approximating the p-value with a t-test / normal CDF instead of the exact Fisher test mis-states significance for small counts — Sources 4, 5 (exact test mandated for one sample per group).
3. Treating the difference threshold as a fraction vs percentage points inconsistently — Sources 1, 3 (25% = 0.25 fraction).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `FindDMRs(sample1, sample2, windowSize, minDifference, minCpGCount)` | EpigeneticsAnalyzer | **Canonical** | Tiling + Fisher's exact; deep evidence-based testing; `minCpGCount` default 0 = methylKit `cov.bases` (R3-A7.4) |
| `FisherExactTwoSided(a, b, c, d)` (private, exercised via FindDMRs and one direct-equivalent check) | EpigeneticsAnalyzer | **Internal** | Hypergeometric p-value; verified through worked example via a public helper test path |
| `AnnotateDMRs(dmrs, annotations)` | EpigeneticsAnalyzer | **Delegate** | Maps gene/feature annotations onto called DMRs; smoke verification |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every reported DMR has `|MeanDifference| > minDifference` (strict) | Yes | Source 3 (`meth.diff > difference`) |
| INV-2 | Annotation is "Hypermethylated" iff MeanDifference > 0, "Hypomethylated" iff < 0 | Yes | Sources 1, 3 (sign of meth.diff) |
| INV-3 | `0 ≤ PValue ≤ 1` for every reported DMR | Yes | Source 5 (probability) |
| INV-4 | Sites separated by ≥ windowSize are placed in different windows (fixed grid ⌊p/windowSize⌋) | Yes | Source 2 (win.size tiling, windows 1 + k·win.size) |
| INV-5 | A reported DMR contains ≥ minCpGCount covered sites | Yes | Sources 1, 2 (region of adjacent CpGs) |
| INV-6 | MeanDifference = C₂/(C₂+T₂) − C₁/(C₁+T₁) of the window's pooled counts (methylKit meth.diff, coverage-weighted), in [−1,1] fraction units (B15: was the unweighted mean of per-site differences) | Yes | Source 1, methylKit `calculateDiffMeth` |
| INV-8 | A reported DMR has QValue < maxQValue (strict) over the q-values of all tested windows | Yes | Source 3 (`qvalue < qvalue`) |
| INV-7 | Output is deterministic and ordered by Start ascending | Yes | Source 2 (deterministic tiling) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Hyper DMR | Window: g1 all level 0 cov 20, g2 all level 1 cov 20, 3 sites | 1 DMR, MeanDifference = +1.0, Annotation "Hypermethylated", PValue = 2.07e-35 (scipy/R) | Sources 1,3,5 |
| M2 | Hypo DMR | Window: g1 all level 1, g2 all level 0, 3 sites | 1 DMR, MeanDifference = −1.0, Annotation "Hypomethylated" | Sources 1,3 |
| M3 | Below cutoff | Window mean diff exactly 0.25 with minDifference 0.25 | NOT reported (strict `>`) | Source 3 |
| M4 | Above cutoff | Window mean diff 0.30, minDifference 0.25 | reported | Source 3 |
| M5 | Tiling boundary | Two site-clusters > windowSize apart | reported as ≥2 separate windows | Source 2 |
| M6 | Fisher worked example | 2×2 table a=1,b=9,c=11,d=3 single-table probability | ≈ 0.001346076 (Within 1e-7) | Source 5 |
| M7 | Empty input | both samples empty | no DMRs | Source 2 |
| M8 | PValue bounds | any reported DMR | 0 ≤ PValue ≤ 1 | Source 5 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Too few sites | Window with < minCpGCount covered sites | not reported | INV-5; region needs adjacent CpGs |
| S2 | Degenerate group | A window where one group has zero coverage | window not tested (not covered in that sample); Fisher on a degenerate margin = 1.0 | methylKit `unite`; Source 5 |
| S3 | One side missing window | Window covered in g1 only | not tested (no zero-fill) | methylKit `unite` (B15) |
| S4 | Null input | null sample → ArgumentNullException | throws | repo input-validation contract |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Determinism / ordering | repeated calls; DMRs ordered by Start | identical, ascending Start | INV-7 |
| C2 | AnnotateDMRs delegation | DMR overlapping a gene annotation | DMR annotated with the gene label | Delegate smoke |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No `EpigeneticsAnalyzer_*DMR*` test file exists. Sibling tests: `EpigeneticsAnalyzer_CpGDetection_Tests.cs`, `EpigeneticsAnalyzer_Methylation_Tests.cs`.
- Existing production `FindDMRs` used an ad-hoc t-test approximated through `StatisticsHelper.NormalCDF` (no authoritative basis) and a non-strict `>=` cutoff — both are defects per Evidence; corrected in Phase 5. No `AnnotateDMRs` existed; added in Phase 5.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 Hyper DMR | ❌ Missing | new unit |
| M2 Hypo DMR | ❌ Missing | new unit |
| M3 Below cutoff (strict) | ❌ Missing | new unit |
| M4 Above cutoff | ❌ Missing | new unit |
| M5 Tiling boundary | ❌ Missing | new unit |
| M6 Fisher worked example | ❌ Missing | new unit |
| M7 Empty input | ❌ Missing | new unit |
| M8 PValue bounds | ❌ Missing | new unit |
| S1 Too few sites | ❌ Missing | new unit |
| S2 Degenerate group | ❌ Missing | new unit |
| S3 One side missing | ❌ Missing | new unit |
| S4 Null input | ❌ Missing | new unit |
| C1 Determinism/order | ❌ Missing | new unit |
| C2 AnnotateDMRs delegation | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/EpigeneticsAnalyzer_DMR_Tests.cs` — all DMR cases here.
- **Remove:** nothing (no prior DMR tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| EpigeneticsAnalyzer_DMR_Tests.cs | Canonical DMR fixture | 14 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented (public `FisherExactProbability`) | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented | ✅ Done |
| 9 | S1 | ❌ Missing | Implemented | ✅ Done |
| 10 | S2 | ❌ Missing | Implemented | ✅ Done |
| 11 | S3 | ❌ Missing | Implemented | ✅ Done |
| 12 | S4 | ❌ Missing | Implemented | ✅ Done |
| 13 | C1 | ❌ Missing | Implemented | ✅ Done |
| 14 | C2 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 14
**✅ Done:** 14 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.5a Context stratification (audit R2-A9)

`DmrOptions.Context` (methylKit `methRead(context=)`), tests in `EpigeneticsAnalyzer_DmrReplicates_Tests`: `FindDMRs_Context_EqualsMethylKitSingleContext` (CpG/CHG/CHH vs R oracle `methylkit_dmr_context_*.tsv`, 3 cases), `FindDMRs_Context_EqualsPreFilteredInput` (3), `FindDMRs_ContextNull_UsesEverySite_AndDiffersFromEachContext`, `FindDMRsWithReplicates_Context_DropsOtherContextsBeforeTiling` (3v3 replicate regime vs committed oracle with CHG/CHH decoys), `..._WithoutSitesOfThatContext_YieldsNoRegions`, `..._UndefinedValue_Throws`; MCP `FindDmrsTests` `context` (3 + 1).

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `FindDMRs_HyperMethylatedWindow_ReportedAsHypermethylated` |
| M2 | ✅ Covered | `FindDMRs_HypoMethylatedWindow_ReportedAsHypomethylated` |
| M3 | ✅ Covered | `FindDMRs_DifferenceEqualToCutoff_NotReported` |
| M4 | ✅ Covered | `FindDMRs_DifferenceAboveCutoff_Reported` |
| M5 | ✅ Covered | `FindDMRs_SitesBeyondWindowSize_SplitIntoSeparateWindows` |
| M6 | ✅ Covered | `FisherExactProbability_WikipediaWorkedExample_MatchesPublishedValue` |
| M7 | ✅ Covered | `FindDMRs_EmptyInput_ReturnsNoRegions` |
| M8 | ✅ Covered | `FindDMRs_ReportedRegion_PValueWithinUnitInterval` |
| S1 | ✅ Covered | `FindDMRs_FewerSitesThanMinCpGCount_NotReported` |
| S2 | ✅ Covered | `FindDMRs_ZeroCoverageGroupInWindow_NotTested` (changed: window not tested, methylKit `unite`); degenerate Fisher margin → p = 1 in `StatisticsHelper_FisherSlim_Tests.FisherExactTwoSidedPValue_DegenerateMarginsAndEmptyTable_ReturnOne` |
| S3 | ✅ Covered | `FindDMRs_WindowMissingInSecondSample_NotTested` (changed: no zero-fill) |
| S4 | ✅ Covered | `FindDMRs_NullSample_Throws` |
| C1 | ✅ Covered | `FindDMRs_RepeatedCalls_DeterministicAndOrderedByStart` |
| C2 | ✅ Covered | `AnnotateDMRs_OverlappingAnnotation_LabelsRegion` |
| R1 (B15) | ✅ Covered | `FindDMRs_MethylKitDefaults_CallsTheSameWindowsAsMethylKit` — 15 windows, start/end/CpG count/meth.diff/p/SLIM q vs R |
| R2 (B15) | ✅ Covered | `FindDMRs_AllTestedWindows_PValuesAndSlimQValuesMatchMethylKit` — all 74 tested windows |
| R3 (B15) | ✅ Covered | `FindDMRs_BenjaminiHochbergOption_MatchesMethylKitAdjustBH` |
| R4 (B15) | ✅ Covered | `FindDMRs_UnequalCoverage_UsesPooledCountsNotMeanOfSiteDifferences` (meth.diff 0.5577 vs old mean −0.133) |
| R5 (B15) | ✅ Covered | `FindDMRs_FixedGrid_SeparatesSitesAcrossGridBoundary` |
| R6 (B15) | ✅ Covered | `FindDMRs_MinCoveredBasesAppliesToEachSample`, `FindDMRs_QValueGate_UsesStrictLessThan`, `FindDMRs_InvalidArguments_ThrowEagerly` |
| R7 (B15) | ✅ Covered | `StatisticsHelper_FisherSlim_Tests` — canonical Fisher two-sided (14 R tables, symmetry, degenerate, huge counts), Fisher single table, `LogFactorial`, SLIM q/π0 vs R (150- and 100-p vectors, small inputs) |
| R8 (A7) | ✅ Covered | `EpigeneticsAnalyzer_DmrReplicates_Tests.FindDMRsWithReplicates_EqualsMethylKit` (3v3, 2v2, 2v1: overdispersion none/MN/shrinkMN, F/χ², covariates, min.per.group, effect, step.size) |
| R9 (A8) | ✅ Covered | same test: step.size, adjust holm/hochberg/hommel/bonferroni/BY/none/qvalue, midPval, hyper/hypo, destrand; `FindDMRs_Destrand_CountsDyadsAsOneCoveredBase`; `AdjustPValuesAndStoreyQValues_EqualR`; `Trigamma_EqualsR` |
| R10 (A7) | ✅ Covered | `FindDMRsWithReplicates_InvalidArguments_ThrowEagerly`, `FitBinomialLogitIrls_AliasedColumn_EqualsRGlm`, `…_AllZeroGroupWithDeepCoverage_EqualsRGlm` |

---

## 6. Assumption Register

**Total assumptions:** 2 (B15: windows are now tiled on the methylKit fixed grid and united across samples; the pooling/rounding assumptions below are unchanged)

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Per-window pooling of single-sample sites into one 2×2 table (mirrors tileMethylCounts + Fisher) | FindDMRs p-value |
| 2 | numC/numT reconstructed from `MethylationLevel × Coverage` (rounded) since `MethylationSite` stores a fraction, not raw counts | FindDMRs p-value |

---

## 7. Open Questions / Decisions

1. The repo API expresses `minDifference` and `MeanDifference` as fractions in [−1,1] (consistent with `MethylationLevel`), whereas methylKit uses percentage points (25). Decision: keep fraction units; documented equivalence 0.25 fraction = 25 percentage points = methylKit `difference=25`. No correctness impact (same boundary).
2. `AnnotateDMRs` has no single canonical specification; it is a thin mapping of region→feature labels and is tested only for delegation behavior.

## Audit R3-A7 (B15): `MinCpGCount` default

`DmrOptions.MinCpGCount` / `FindDMRs(..., minCpGCount)` / MCP `find_dmrs.minCpGCount` default is methylKit's `cov.bases = 0` (`regionalize.R`: `sum.dt[sum.dt$covered >= cov.bases, ]`), valid range >= 0; the former repository default 3 ("a region needs adjacent CpGs") had no source and is now the explicit value `minCpGCount: 3` (the INV-5 / S1 tests and the fuzz fixture pass it). Test `FindDMRs_DefaultMinCpGCount_IsMethylKitCovBases0_AndEqualsOracle`: 35 united windows incl. lone-site ones equal an R computation of the methylKit rules (tile -> unite -> `fisher.test` -> BH) in start/end/CpG count, p (1e-9 rel), q (1e-11), meth.diff (1e-12); 0 and 1 select the same windows, 3 fewer (`methylkit_dmr_covbases0_*`, generator `methylkit_dmr_covbases0_simulate.R`). MCP: `FindDmrs_DefaultMinCpGCount_IsMethylKitCovBases0`.

## Audit R3-A6 (B15): coverage pre-processing

`FilterByCoverage(sites, loCount, loPerc, hiCount, hiPerc)` (methylKit `filterByCoverage`: percentile overrides count, keep `coverage >= lo` and `< hi`, R type-7 quantile over covered bases), `NormalizeCoverage(samples, Median|Mean)` (methylKit `normalizeCoverage`: `sc.fac = max(x)/x`, `round` half-to-even of coverage, numCs, numTs) and `DmrOptions.MinCoverage/LowCoveragePercentile/HighCoverage/HighCoveragePercentile/CoverageNormalization` (default off), MCP `find_dmrs` (`minCoverage`, `lowCoveragePercentile`, `maxCoverage`, `highCoveragePercentile`, `normalizeCoverage`) plus tools `filter_methylation_by_coverage`, `normalize_methylation_coverage`. Tests (`EpigeneticsAnalyzer_CoverageFilter_Tests`, R oracle `methylkit_coverage_*.tsv`, generator `methylkit_coverage_simulate.R`): `FilterByCoverage_EqualsMethylKit` (8 configs x 3 samples), `FilterByCoverage_UpperBoundIsExclusive_LowerInclusive`, `..._NoCutoff_ReturnsInputUnchanged_AndZeroCoverageIsNotAMethylKitBase`, `..._InvalidArguments_Throw`, `NormalizeCoverage_EqualsMethylKit` (median/mean x 3), `NormalizeCoverage_RoundHalfToEven_AndCountsOfTheTiling` (2), `NormalizeCoverage_NoneAndEmptySamples`, `FindDMRs_FilterThenNormalize_EqualsMethylKitPipeline` (median/mean, 40 windows each), `DmrOptions_CoverageDefaultsAreOff_AndInvalidValuesThrow`; MCP `CoverageFilterNormalizeTests` (3).

## Audit R6-A6 (B15): methylKit functions around `calculateDiffMeth` (F230-F232, F238-F239)

Test classes: `EpigeneticsAnalyzer_MethylationQc_Tests` (percMethylation, getCorrelation, diffMethPerChr, clusterSamples, PCASamples), `EpigeneticsAnalyzer_MethSeg_Tests` (methSeg, methSeg2bed),
`FastSegmentation` / `UnivariateMclust` / `RHierarchicalClustering` argument checks, MCP `MethylationQcToolsTests`. Oracles are the **real methylKit 1.28.0** run in R 4.3.3
(`tools/review/oracles/B15/methylkit_qc/methylkit_qc_oracle.R`, `methseg_oracle.R`; with fastseg 1.48.0, mclust 6.1.4, rtracklayer for the BED files); the 1.40.0 sources of these functions were
read and are the same code (`R/backbone.R`, `R/clusterSamples.R`, `R/pcaSamples.R`, `R/diffMeth.R`, `R/methSeg.R`). Data: `TestData/Epigenetics/methylkit_qc_oracle.tsv`, `methseg_oracle.tsv`, `methseg_A*.bed`.

| Function | Cases | Expected (source) |
|----------|-------|-------------------|
| `PercentMethylation` | 6 samples, sites with coverage 0 (NaN), row ids `chr.start.end` | `percMethylation` values (1e-12) |
| `GetCorrelation` | pearson / kendall / spearman, NaN pairs | `getCorrelation` matrices (1e-12); Kendall tau-b = `StatisticsHelper.KendallTauB` |
| `DiffMethPerChromosome` | five (q-value, methylation difference, keep-empty) sets, NA, boundaries | `diffMethPerChr` counts and percentages; chromosome order as R |
| `ClusterSamples` | 74 configurations: distances x linkages, `sd.filter` quantile / absolute / off | `hclust` merge / height / order and `dist` (1e-12); Canberra denominator `|x| + |y|` (R 4.3.3) |
| `PcaSamples` | scale / centre / transpose variants, sd filter | `prcomp` sdev, importance (unrounded), rotation, scores up to sign |
| `MethSeg` | 8 configurations: default, `join.neighbours`, difference track, `type = 2`, `alpha` / `minSeg` / `delta` / `cyberWeight`, `G = 1:3` + `E`, `segMedianT = c(0, 0)` + join, `eps` + `segMedianT = 40` | segments (chromosome, start, end, num.mark, seg.mean, startRow, endRow, seg.group) equal methylKit `methSeg` |
| `MethSegToBed` | track line, no track line, no colours | the BED files of `methSeg2bed` byte for byte |
| Preconditions | unsorted input, one-site chromosome, one segment, `mclustSubset` above 2000 segments | documented R behaviour (sorting, dropped chromosome, `seg.group = "1"`) |

Finding of the audit: `fastseg()` passes its explicit default `eps = 0` to `segmentGeneral`, so `methSeg` never uses the "0.75 quantile of |diff|" default of `segmentGeneral` (F238).
Limits: R draws a random subset of 2000 segments for `Mclust` when there are more; the caller passes `MclustSubset` (documented, `ArgumentException` otherwise). R's second clustering after `join.neighbours` only feeds
plots and is not computed. Chromosomes are processed in ordinal name order.

