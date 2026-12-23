# Test Specification: ONCO-CTDNA-001

**Test Unit ID:** ONCO-CTDNA-001
**Area:** Oncology
**Algorithm:** ctDNA Analysis (Poisson limit-of-detection, tumor-fraction estimation, mean-VAF summarization)
**Status:** ☑ Validated (ONCO-CTDNA-001, 2026-06-16)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-06-16

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Newman et al. 2014, CAPP-Seq, Nat Med 20(5):548–554 | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC4016134/ | 2026-06-15 |
| 2 | US Patent 11,085,084 B2 (Poisson detection model) | 2 | https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/11085084 | 2026-06-15 |
| 3 | Devonshire et al. 2014, cfDNA standardisation | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC4182654/ | 2026-06-15 |
| 4 | Alcaide et al. 2020, ddPCR cfDNA, Sci Rep 10:12564 | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC7387491/ | 2026-06-15 |
| 5 | Pessoa et al. 2023, ctDNA/MRD review | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC10314661/ | 2026-06-15 |
| 6 | Antonello et al. 2024, CNAqc, Genome Biol 25:38 | 1 | https://doi.org/10.1186/s13059-024-03170-5 | 2026-06-15 |

### 1.2 Key Evidence Points

1. ctDNA detection follows a Poisson model with mean λ = n·d (n = sequenced genome equivalents, d = mutant allele fraction); single-reporter detection probability x = 1 − e^(−nd), k-reporter probability p = 1 − e^(−ndk) — Patent US11085084 (verbatim).
2. Worked example: n = 15,000 GE, d = 0.001 (0.1% VAF) ⇒ λ = 15 expected mutant molecules — Pessoa et al. 2023.
3. One haploid genome equivalent = 3.3 pg DNA; ≈ 303 haploid GE per ng cfDNA — Devonshire 2014; Alcaide 2020.
4. CAPP-Seq validated detection range 0.025%–10% mutant allele fraction; median pre-treatment ctDNA fraction ~0.1%; ctDNA level summarized as a fraction across SNV/indel reporters — Newman 2014.
5. For a clonal heterozygous SNV at a copy-neutral diploid locus, observed VAF v = π/2, so tumor fraction = 2·v — Antonello 2024 (CNAqc; m=1, n_tot=2 special case).

### 1.3 Documented Corner Cases

- **Poisson-limited low-input regime (λ < 3):** detection is stochastic; a true positive can be missed by sampling alone (Patent US11085084).
- **λ = 0** (n = 0 or d = 0): P(detect) = 1 − e⁰ = 0 (Poisson model).
- **Below assay LoD / background floor:** allele fractions below ~0.02–0.025% are not reliably distinguishable from error (Newman 2014).

### 1.4 Known Failure Modes / Pitfalls

1. Treating detection as deterministic in the low-burden regime hides Poisson false negatives — Patent US11085084.
2. Conflating allele fraction (VAF) with tumor fraction; for diploid heterozygous SNVs TF = 2·VAF, not VAF — Antonello 2024.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CtDnaDetectionProbability(int genomeEquivalents, double mutantAlleleFraction, int reporterCount)` | OncologyAnalyzer | Canonical | p = 1 − e^(−n·d·k) |
| `IsCtDnaDetected(int genomeEquivalents, double mutantAlleleFraction, int reporterCount, double minDetectionProbability)` | OncologyAnalyzer | Canonical | detect ⇔ p≥threshold (λ≥1 opt-in) |
| `CalculateTumorFraction(IEnumerable<VariantObservation>)` | OncologyAnalyzer | Canonical | 2 × mean clonal het VAF |
| `CalculateTumorFractionFromCopyNumber(IEnumerable<PurityVariant>)` | OncologyAnalyzer | Canonical | mean of 2v/(m + 2v − n·v) |
| `CalculateMeanVaf(IEnumerable<VariantObservation>)` | OncologyAnalyzer | Canonical | mean of altReads/totalReads |
| `HaploidGenomeEquivalents(double cfDnaNanograms)` | OncologyAnalyzer | Canonical | ng → GE via 3.3 pg/GE |
| `CalculateCtDnaMutationPValue`, `CalculateCtDnaPanelDetection`, `CalculateCtDnaSpecificity`, `CalculateCtDnaSensitivity`, `CalculateCtDnaSensitivityForGenomeEquivalents`, `CalculateCtDnaPValueThreshold`, `ExpectedCirculatingTumorGenomes`, `CalculatePositivePredictiveValue`, `CalculateNegativePredictiveValue` | OncologyAnalyzer | Canonical | panel test with sequencing errors (audit A1) |
| `CtDnaFragmentSizeDistribution`, `CalculateCtDnaFragmentSizeFeatures`, `CharacterizeInvarFragmentSizes` | OncologyAnalyzer | Canonical | fragment sizes (audit A3) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Detection probability p = 1 − e^(−n·d·k) ∈ [0, 1] | Yes | Patent US11085084 |
| INV-2 | p = 0 ⇔ λ = n·d·k = 0 (n=0 or d=0) | Yes | Poisson model, 1−e⁰=0 |
| INV-3 | p is non-decreasing in n, d, and k (strictly increasing while d>0,n>0) | Yes | Patent US11085084 (λ monotone) |
| INV-4 | CalculateTumorFraction = 2 × mean VAF; result clamped to [0,1] | Yes | Antonello 2024 (TF=2·v) |
| INV-5 | HaploidGenomeEquivalents(x ng) = x·1000/3.3; linear, GE(0)=0 | Yes | Devonshire 2014 (3.3 pg/GE) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | DetectionProbability worked example | n=15000, d=0.001, k=1 ⇒ λ=15 | p = 1 − e^(−15) = 0.99999969409… | Patent US11085084; Pessoa 2023 (n·d=15) |
| M2 | DetectionProbability k-reporter | n=1000, d=0.001, k=1 ⇒ λ=1 | p = 1 − e^(−1) = 0.6321205588… | Patent US11085084 (p=1−e^(−ndk)) |
| M3 | DetectionProbability multi-reporter raises p | n=1000, d=0.001, k=10 ⇒ λ=10 | p = 1 − e^(−10) = 0.9999546000… (> M2) | Patent US11085084 |
| M4 | DetectionProbability λ=0 | n=0 or d=0 | p = 0 | Poisson: 1−e⁰=0 |
| M5 | IsCtDnaDetected above LoD | n=15000, d=0.001, k=1, thr=0.95 | true (p≈1≥0.95) | Patent US11085084; Newman 2014 |
| M6 | IsCtDnaDetected below LoD (sub-molecule) | n=100, d=0.0001(0.01%), k=1 ⇒ λ=0.01 | false (p=0.00995<0.95) | Poisson model |
| M7 | CalculateTumorFraction = 2×mean VAF | two clonal het SNVs VAF 0.10 & 0.20 (mean 0.15) | TF = 0.30 | Antonello 2024 (TF=2·v) |
| M8 | CalculateTumorFraction clamps at 1.0 | mean VAF 0.6 ⇒ 2·0.6=1.2 | TF = 1.0 (clamped) | TF is a fraction ∈[0,1] |
| M9 | CalculateMeanVaf | reporters (alt 5/100, 30/100, 1/100) | mean = (0.05+0.30+0.01)/3 = 0.12 | Newman 2014 (per-reporter fraction) |
| M10 | HaploidGenomeEquivalents from ng | 1 ng | 1000/3.3 = 303.0303… GE | Devonshire 2014; Alcaide 2020 |
| M11 | HaploidGenomeEquivalents zero | 0 ng | 0 GE | linear, GE(0)=0 |
| M12 | DetectionProbability null variants → invalid d/n | d=−0.1 or d=1.1 | ArgumentOutOfRangeException | d is a fraction ∈[0,1] |
| M13 | CalculateTumorFraction null | null input | ArgumentNullException | domain guard |
| M14 | CalculateTumorFraction empty | empty input | ArgumentException | TF undefined with no variants |
| M15 | CalculateTumorFractionFromCopyNumber per variant (audit A4) | 8 (v, m, n) rows, karyotypes 1:0, 1:1, 2:0, 2:1, 2:2 | e.g. (0.05, 2, 3) → 0.051282051282051287; (0.66, 2, 3) → 0.98507462686567182 | CNAqc `purity_estimation_fun` run in R |
| M16 | mean over mixed copy numbers (audit A4) | (0.05,1,2), (0.05,2,3), (0.08,1,4) | 0.11391941391941393 | R mean of the CNAqc values |
| M17 | reduces to `CalculateTumorFraction` (audit A4) | m=1, n=2; VAF 0.01, 0.02, 0.09 | 0.08 | TF = 2·mean VAF |
| M18 | Mutation p-value | 5 (k, coverage, error) rows | e.g. (5, 21262, 1e-5) → 3.0331932046416943e-06 | reiterlab/ctdna `calculate_bm_pvalues` |
| M19 | Panel detection, p-value rule | 18 rows | probability and required fragments, e.g. 0.13879408967811394 with 3 | `calculate_detection_probability` |
| M20 | Panel detection, fragment rule | 12 rows | e.g. 0.99675940975855526 | same |
| M21 | Tiny thresholds | 1e-11 … 1e-20 | true critical value 7, 8, 8, 11 | scipy `binom.sf`; reference falls back to 1 at 1e-20 |
| M22, M23 | Specificity, both rules | 6 rows | e.g. 0.99007665711759185 | `calculate_specificity` / its loop |
| M24 | Sensitivity by tumour size | 1, 1.5, 2 cm | 0.17622353, 0.55962951, 0.90654751 | published test values of the package |
| M25 | Sensitivity by genome equivalents | 100, 1000, 5000 | 0.014723305154444307, 0.6568225252818588, 0.99999999994417987 | `calculate_sensitivity(hge_tumors)` |
| M26, M27 | Mean circulating genomes; PPV / NPV | | 299.60334524354084; 0.23166023166023167 / 0.997973760194519 | `get_bms_at_size`; `calculate_ppv`, `calculate_npv` |
| M28, M29 | p-value threshold | 8 parameter sets | e.g. 2.0964202180924727e-05 (published 2.1e-5), 0.037448321636971565 (published 0.03744832) | `compute_pval_th` |
| M30 | with benign lesions | 2 sets | 0.00010698246297129054; 0.00054879258142541062 | same |
| M31 | strongly shedding benign lesion | 5e9 cells, q_d 1.4e-4 | 4.5608959473825334e-16 (9 fragments, FPR 0.00615) | scipy; reference returns 0.0792 with FPR 1 |
| M32 | Fragment-size statistics | 27 452 fragments, 60–340 bp | mean 200.62618388459856, median 201, SD 80.94525115294478 | finaletoolkit 1.1.0 |
| M33 | Size features | same | P(20–150) = 0.32252659186944482, amplitude 0.0033877313128369523, short/long 0.74501108647450121, … | PMC6483061, PMC6284385; independent numpy script |
| M34, M35 | Local extrema; amplitude | same; 4 fragments | listed positions; 0.25 | PMC6284385 ±2 bp rule |
| M36 | INVAR2 size tables | 12 reads, 3 filtered | 8 per-sample rows, 7 group rows | `sizeCharacterisation.R` run in R |
| M37 | Mean circulating genomes printed in the paper | 7 combinations of M, b, d | 572, 286, 584.9, 502, 584.2, 1035, 404 | Avanzini 2020 (PMC7732186) |
| M38 | Shedding by necrosis and division | λ = 1.904e-5 each | 572.2002403485267; three together 3× | same, C = M·λ/(ε + r) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | DetectionProbability negative n | n=−1 | ArgumentOutOfRangeException | GE count ≥ 0 |
| S2 | DetectionProbability k<1 | k=0 | ArgumentOutOfRangeException | reporters ≥ 1 |
| S3 | CalculateMeanVaf null/empty | null; empty | ArgumentNullException; ArgumentException | domain guards |
| S4 | CalculateTumorFraction VAF>0.5 | a variant VAF 0.6 | ArgumentOutOfRangeException (per-variant het cap) | het diploid SNV ≤0.5 |
| S5 | HaploidGenomeEquivalents negative | −1 ng | ArgumentOutOfRangeException | mass ≥ 0 |
| S6 | IsCtDnaDetected p<threshold | n=1000, d=0.001, k=1 ⇒ λ=1, p=0.6321 < 0.95 | false (and true at thr=0.5) | Patent US11085084 formula |
| S7 | IsCtDnaDetected threshold ∉ (0,1] | thr=0.0, 1.1, NaN | ArgumentOutOfRangeException | documented contract bound |
| S8 | ExpectedMutantMolecules k scaling | n=15000, d=0.001, k=10 | λ = 150 | λ = n·d·k (Patent US11085084) |
| S9 | ExpectedMutantMolecules invalid args | n=−1; d=1.1; d=NaN; k=0 | ArgumentOutOfRangeException | domain guards mirror CtDnaDetectionProbability |
| S10 | DetectionProbability small-λ precision (review 2026-09) | λ = 1e-12, 1e-9, 1e-6, 1e-4, 0.01 | = −expm1(−λ) within ~1 ulp relative (e.g. 9.999999999995e-13 at λ=1e-12) | numpy.expm1 / 60-digit Decimal reference |
| S11 | DetectionProbability sub-resolution λ (review 2026-09) | n=1, d=1e-300 | p = 1e-300 (not 0) | 1 − e^(−λ) = λ + O(λ²) |
| S12 | IsCtDnaDetected uses the same p (review 2026-09) | n=1000, d=0.003 ⇒ λ=3, thr = returned p | p = 0.950212931632136; detected | Poisson P(X≥1) |
| S13 | DetectionProbability λ with subnormal e^(−λ) (review 2026-09) | n=720, 744; d=1 | p = 1.0 | −numpy.expm1(−λ) = 1.0 |
| S14 | IsCtDnaDetected λ < 1 (audit A2) | λ=0.5, p=0.39347; thr 0.39 / 0.40; opt-in floor | true / false; false with `requireExpectedMolecule` | −numpy.expm1(−0.5) |
| S15 | CalculateTumorFractionFromCopyNumber guards (audit A4) | null; empty; implied TF 1.2; m > n | ArgumentNull / Argument / OutOfRange | domain guards |
| S16 | Fixed normal cfDNA amount | 2.5e6 GE | 1 − specificity = 0.002480272955472252 | `calculate_detection_probability` |
| S17 | No genomes, no errors, r > positions | | probability 0 | degenerate cases |
| S18 | Argument checks of the panel model | | exceptions | domain guards |
| S19 | Threshold used in `CalculateCtDnaSpecificity` | FPR 0.01 | specificity ≥ 0.99 | definition |
| S20 | No errors, unreachable limit, argument checks | | 1; `InvalidOperationException`; range exceptions | domain guards |
| S21 | Empty ranges, invalid sizes | | ∞ / NaN; exceptions | domain guards |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Detection probability monotone in d | p(d=0.002) > p(d=0.001) at fixed n,k | strictly greater | INV-3 |
| C2 | Detection probability bounded | p ∈ [0,1] for large λ | →1, never >1 | INV-1 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- Searched `tests/Seqeron/Seqeron.Genomics.Tests/` for ctDNA / tumor-fraction / liquid-biopsy tests: none exist. `OncologyAnalyzer` has no ctDNA methods prior to this unit. New canonical file: `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_CtDnaAnalysis_Tests.cs`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M14, S1–S5, C1–C2 | ❌ Missing | brand-new unit; no prior tests |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_CtDnaAnalysis_Tests.cs` — all cases for this unit.
- **Remove:** none (no pre-existing ctDNA tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `OncologyAnalyzer_CtDnaAnalysis_Tests.cs` | Canonical | 21 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented | ✅ Done |
| 9 | M9 | ❌ Missing | Implemented | ✅ Done |
| 10 | M10 | ❌ Missing | Implemented | ✅ Done |
| 11 | M11 | ❌ Missing | Implemented | ✅ Done |
| 12 | M12 | ❌ Missing | Implemented | ✅ Done |
| 13 | M13 | ❌ Missing | Implemented | ✅ Done |
| 14 | M14 | ❌ Missing | Implemented | ✅ Done |
| 15 | S1 | ❌ Missing | Implemented | ✅ Done |
| 16 | S2 | ❌ Missing | Implemented | ✅ Done |
| 17 | S3 | ❌ Missing | Implemented | ✅ Done |
| 18 | S4 | ❌ Missing | Implemented | ✅ Done |
| 19 | S5 | ❌ Missing | Implemented | ✅ Done |
| 20 | C1 | ❌ Missing | Implemented | ✅ Done |
| 21 | C2 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 21
**✅ Done:** 21 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | DetectionProbability_WorkedExample_15Molecules |
| M2 | ✅ | DetectionProbability_OneExpectedMolecule_Returns1MinusEInverse |
| M3 | ✅ | DetectionProbability_TenReporters_HigherThanSingle |
| M4 | ✅ | DetectionProbability_ZeroLambda_ReturnsZero |
| M5 | ✅ | IsCtDnaDetected_AboveLod_ReturnsTrue |
| M6 | ✅ | IsCtDnaDetected_BelowOneMolecule_ReturnsFalse |
| M7 | ✅ | CalculateTumorFraction_TwoClonalHetSnvs_ReturnsTwiceMeanVaf |
| M8 | ✅ | CalculateTumorFraction_MaxVafs_ClampedToOne (VAF 0.5+0.5 ⇒ 1.0; per-variant cap enforced) |
| M9 | ✅ | CalculateMeanVaf_ThreeReporters_ReturnsArithmeticMean |
| M10 | ✅ | HaploidGenomeEquivalents_OneNanogram_Returns303 |
| M11 | ✅ | HaploidGenomeEquivalents_Zero_ReturnsZero |
| M12 | ✅ | DetectionProbability_AlleleFractionOutOfRange_Throws |
| M13 | ✅ | CalculateTumorFraction_Null_Throws |
| M14 | ✅ | CalculateTumorFraction_Empty_Throws |
| S1 | ✅ | DetectionProbability_NegativeGenomeEquivalents_Throws |
| S2 | ✅ | DetectionProbability_ReporterCountBelowOne_Throws |
| S3 | ✅ | CalculateMeanVaf_NullAndEmpty_Throws |
| S4 | ✅ | CalculateTumorFraction_VafAboveHalf_Throws |
| S5 | ✅ | HaploidGenomeEquivalents_Negative_Throws |
| S10 | ✅ | DetectionProbability_SmallLambda_FullRelativePrecision |
| S11 | ✅ | DetectionProbability_SubnormalLambda_ReturnsLambdaNotZero |
| S12 | ✅ | IsCtDnaDetected_ThresholdEqualToReturnedProbability_IsDetected |
| S13 | ✅ | DetectionProbability_LambdaWithSubnormalExp_ReturnsOne |
| M15–M17 | ✅ | CalculateTumorFractionFromCopyNumber_* |
| S14 | ✅ | IsCtDnaDetected_LambdaBelowOne_FollowsPoissonProbability |
| S15 | ✅ | CalculateTumorFractionFromCopyNumber_InvalidInput_Throws |
| M18–M31, M37–M38, S16–S20 | ✅ | `OncologyAnalyzer_CtDnaErrorModel_Tests`; quantiles in `StatisticsHelper_Quantiles_Tests` |
| M32–M36, S21 | ✅ | `OncologyAnalyzer_CtDnaFragmentSize_Tests` |
| C1 | ✅ | DetectionProbability_IncreasingAlleleFraction_IsMonotone |
| C2 | ✅ | DetectionProbability_LargeLambda_BoundedByOne |

---

## 6. Assumption Register

**Total assumptions:** 1

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Detection-decision rule compares the source-exact probability p = 1 − e^(−ndk) with a caller-supplied probability threshold (default 0.95). Only the boolean `IsCtDnaDetected` depends on the 0.95 default; `CtDnaDetectionProbability` is fully source-exact. | M5, M6 |

---

## 7. Open Questions / Decisions

1. Avanzini et al. 2020 was read on 2026-12-23 (PMC7732186). It gives the Poisson distribution and the mean of the circulating mutant genomes (M37, M38); the closed form p = 1 − e^(−ndk) is from US Patent 11,085,084, corroborated by the Pessoa 2023 worked molecule count (n·d = 15).
2. `AnalyzeFragmentSizeDistribution(bamFile)` from the Registry: the analysis is implemented on supplied fragment lengths (audit A3, M32–M36); reading a BAM file is left to the caller.
