# Test Specification: EPIGEN-AGE-001

**Test Unit ID:** EPIGEN-AGE-001
**Area:** Epigenetics
**Algorithm:** Epigenetic Age Estimation (Horvath DNA methylation clock)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-10-24 (B15 review)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Horvath S. (2013). DNA methylation age of human tissues and cell types. Genome Biology 14:R115. | 1 | https://doi.org/10.1186/gb-2013-14-10-r115 / https://pmc.ncbi.nlm.nih.gov/articles/PMC4015143/ | 2026-06-13 |
| 2 | Horvath 2013 reference R, `horvath2013.R` (trafo / anti.trafo, adult.age=20) | 3 | https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/horvath2013.R | 2026-06-13 |
| 3 | Horvath 2013 reference R, `StepwiseAnalysis.R` (predictedAge = anti.trafo(intercept + meth·coef)) | 3 | https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/StepwiseAnalysis.R | 2026-06-13 |
| 4 | perishky/meffonym (independent anti.trafo confirmation) | 3 | https://github.com/perishky/meffonym | 2026-06-13 |
| 5 | Horvath 2013 Additional file 3 — 353-CpG `CoefficientTraining` table (intercept 0.695507258) | 1 | https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2013-14-10-r115/MediaObjects/13059_2013_3156_MOESM3_ESM.csv | 2026-06-22 |
| 6 | aldringsvitenskap/epigeneticclock AdditionalFile3.csv (cross-verification mirror) | 3 | https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/AdditionalFile3.csv | 2026-06-22 |
| 7 | Horvath 2018 skin & blood clock, Supplementary Dataset 2 (391 CpGs, intercept −0.447119319) | 1 | https://cdn.aging-us.com/article/101508/supplementary/SD5/0/aging-v10i7-101508-supplementary-material-SD5.csv | 2026-10-24 |
| 8 | Levine 2018 DNAm PhenoAge, Supplementary Dataset 2 (513 CpGs, intercept 60.664); Table 1 + Supplement 1 (Gompertz Phenotypic Age) | 1 | https://cdn.aging-us.com/article/101414/supplementary/SD2/0/aging-v10i4-101414-supplementary-material-SD2.csv ; …/SD1/0/aging-v10i4-101414-supplementary-material-SD1.pdf ; https://pmc.ncbi.nlm.nih.gov/articles/PMC5940111/ | 2026-10-24 |
| 9 | Horvath `probeAnnotation21kdatMethUsed.csv` (`goldstandard2`) + `StepwiseAnalysis.R` NA imputation | 3 | https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/probeAnnotation21kdatMethUsed.csv | 2026-10-24 |
| 10 | BioAge `phenoage_calc.R` (`orig = TRUE`, Levine's unrounded Phenotypic Age parameters) | 3 | https://raw.githubusercontent.com/dayoonkwon/BioAge/master/R/phenoage_calc.R | 2026-10-24 |
| 11 | pyaging 0.6 model files `horvath2013`, `skinandblood`, `dnamphenoage`, `phenoage`; biolearn 0.9.1 `data/Horvath1/Horvath2/PhenoAge.csv` (independent table cross-check) | 3 | https://huggingface.co/pyaging/<clock> ; PyPI biolearn / pyaging | 2026-10-24 |
| 12 | biolearn 0.9.1 PyPI sdist: `biolearn/imputation.py` (`hybrid_impute`), `model_gallery.py` (`global_default = "sesame_450k"`), `data/sesame_450k_median.csv` (486,427 probes; BSD-3 licence; SeSAMe, Zhou 2018 NAR 46:e123) | 3 | https://pypi.org/project/biolearn/0.9.1/ ; https://raw.githubusercontent.com/bio-learn/biolearn/master/LICENSE | 2026-12-23 |
| 13 | sesameData v1.17.1 `HM450.imputationDefault` (ExperimentHub EH8067; `mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/sesameData/v1.17.1/`) | 3 | Bioconductor ExperimentHub (origin of #12: Blood median rounded to 3 decimals, 486,425 / 486,425 rows) | 2026-12-26 |

### 1.2 Key Evidence Points

1. DNAm age = `anti.trafo(intercept + Σ coef_i · β_i)` over clock CpGs — source #3.
2. `anti.trafo(x) = (1+20)·exp(x) − 1` if `x < 0`, else `(1+20)·x + 20`; adult.age = 20 — source #2.
3. The clock uses 353 elastic-net-selected CpGs; the table (intercept 0.695507258 + 353 weights) is embedded verbatim from Additional file 3, cross-verified byte-identical across two independent sources — sources #1, #5, #6.
4. Only CpGs present in the coefficient table contribute to the sum — source #3.

### 1.3 Documented Corner Cases

- Boundary at linear predictor x = 0: `x < 0` is false → linear branch → `21·0 + 20 = 20` (source #2).
- Negative predictor → exponential branch, ages below 20 (source #2).
- Non-clock CpGs ignored (source #3).

### 1.4 Known Failure Modes / Pitfalls

1. Using an `exp(x) − 1` single-branch transform (the prior repo code) instead of the two-branch `anti.trafo` is incorrect — source #2.
2. Omitting the intercept term mis-scales every result — source #3.
3. Fabricated coefficient tables produce meaningless ages — source #1 (coefficients are the model).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CalculateEpigeneticAge(methylationAtClockCpGs, coefficients, intercept)` | EpigeneticsAnalyzer | Canonical | Linear predictor + Horvath inverse transform |
| `CalculateEpigeneticAge(methylationAtClockCpGs)` | EpigeneticsAnalyzer | Canonical | Built-in Horvath 353-CpG multi-tissue clock (embedded table + intercept) |
| `HorvathMultiTissueCoefficients` / `HorvathMultiTissueIntercept` | EpigeneticsAnalyzer | Canonical | Embedded published table (353 weights) + intercept 0.695507258 |
| `HorvathAntiTransform(transformedAge)` | EpigeneticsAnalyzer | Canonical | Published two-branch `anti.trafo` (also exercised directly) |
| `CalculateEpigeneticAge(methylation, ClockMissingCpGHandling)` / explicit 5-arg overload | EpigeneticsAnalyzer | Canonical | Missing/NaN clock CpGs: gold-standard imputation (Horvath 2013), throw, or skip (sources #3, #9) |
| `CalculateSkinBloodAge(methylation, handling, referenceMeans)` | EpigeneticsAnalyzer | Canonical | Horvath 2018 391-CpG clock (anti.trafo), default `ImputeReferenceMeans` with `Sesame450kClockMedians` (biolearn default reference, source #12) |
| `CalculatePhenoAge(methylation, handling, referenceMeans)` and caller-table overloads | EpigeneticsAnalyzer | Canonical | Levine 2018 513-CpG DNAm PhenoAge (no transform), built-in default `ImputeReferenceMeans` with `Sesame450kClockMedians` |
| `SesameEpicClockMedians` / `GetClockReferenceMedians(ClockReferencePlatform)` / `referencePlatform` option of `CalculateSkinBloodAge`, `CalculatePhenoAge` | EpigeneticsAnalyzer | Canonical | Embedded Sesame EPIC blood medians of the 1,100 EPIC-array clock CpGs (source #13), completed with the 450K median for the 19 450K-only CpGs; default platform 450K |
| `Sesame450kClockMedians` / `HybridImputeClockMatrix(samples, referenceMeans, requiredCpGs, threshold)` | EpigeneticsAnalyzer | Canonical | Embedded Sesame 450K medians of the 1,119 clock CpGs (source #12); cohort `hybrid_impute` (≥ 80 % observed → column mean, else reference) |
| `ImputeKnn(matrix, k, rowMax, colMax, maxP, rngSeed)` / `CalculateEpigeneticAgeCohort(probes, beta, normalizeBmiq)` and the dictionary overload | EpigeneticsAnalyzer | Canonical | `impute::impute.knn` (impute 1.76.0) and the multi-sample path of `StepwiseAnalysis.R` (R2-A10, §4.5) |
| `CalculatePhenotypicAge(PhenotypicAgeBiomarkers)` / `CalculatePhenotypicMortalityScore` | EpigeneticsAnalyzer | Canonical | Levine 2018 clinical Phenotypic Age (Gompertz), sources #8, #10 |
| `PredictImprintedGenes(...)` | EpigeneticsAnalyzer | Out of scope | Listed under unit in Registry but unrelated to the age clock; sourced since F36 (Court/Akbari criteria), and its former ad-hoc imprinting score was replaced by the Akbari 2022 criterion (R2-A7.2; tested in EPIGEN-CHROM-001) — see §7. Not modified, not tested here. |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | For linear predictor Y ≥ 0, age = `(1+20)·Y + 20` (linear branch) | Yes | Source #2 |
| INV-2 | For linear predictor Y < 0, age = `(1+20)·exp(Y) − 1` (exponential branch) | Yes | Source #2 |
| INV-3 | At Y = 0 exactly, age = 20.0 (adult age) | Yes | Source #2 |
| INV-4 | Age is monotonically non-decreasing in the linear predictor Y | Yes | Source #2 (both branches strictly increasing; continuous at 0) |
| INV-5 | CpGs absent from the coefficient table do not affect the result | Yes | Source #3 |
| INV-6 | The embedded multi-tissue clock has exactly 353 CpG weights + intercept 0.695507258 | Yes | Sources #5, #6 |
| INV-7 | Under imputation a missing/NaN clock CpG gives the same age as supplying its gold-standard mean | Yes | Sources #3, #9 |
| INV-8 | Mortality score ∈ [0, 1]; Phenotypic Age finite for finite inputs and increasing in chronological age | Yes | Sources #8, #10 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Linear branch, intercept + 3 CpGs | intercept 0.695507258; (0.0127,0.5),(−0.0312,0.8),(0.0245,0.3) → Y=0.684247258 | age = 34.369192418 | Sources #2, #3 |
| M2 | Boundary Y = 0 | intercept 0, single coef 0.0 → Y=0 | age = 20.0 | Source #2 |
| M3 | Negative branch | intercept 0, coef −2.0, β 0.5 → Y=−1.0 | age = 21·e⁻¹ − 1 = 6.7254682646002895 | Source #2 |
| M4 | Non-clock CpG ignored | extra CpG not in coefficient table present in methylation map | result equals same call without that CpG | Source #3 |
| M5 | `HorvathAntiTransform` direct, x=−2.5 | published transform in isolation | 0.7237849711018749 | Source #2 |
| M6 | Null methylation map | null first arg | `ArgumentNullException` | Contract |
| M7 | Null coefficients | null coefficient table | `ArgumentNullException` | Contract |
| M8 | Empty coefficients | empty coefficient table | `ArgumentException` | Contract (empty clock undefined) |
| E1 | Embedded table integrity | built-in clock count + intercept | 353 CpGs; intercept = 0.695507258 | Sources #5, #6 |
| E2 | Named probe coefficients | cg00075967/cg00374717/cg00864867/cg09809672/cg27544190 | 0.12933661 / 0.005017857 / 1.59976405 / −0.391318905 / −0.869124446 | Sources #5, #6 |
| E3 | Built-in clock, empty methylation | parameterless overload, empty map → Y=intercept | age = 21·0.695507258 + 20 = 34.605652418 | Sources #2, #4, #5 |
| E4 | Built-in clock, single probe | cg00864867 β=1.0 → Y=2.295271308 | age = 21·Y + 20 = 68.200697468 | Sources #2, #3, #5 |
| E5 | Built-in clock, negative predictor | cg09809672 + cg27544190 β=1.0 → Y=−0.564936093 | age = 21·exp(Y) − 1 = 10.936325872311789 | Sources #2, #3, #5 |
| E6 | Built-in == explicit overload | parameterless equals explicit with built-in table/intercept | equal within 1e-12 | Source #3 (delegation) |
| E7 | Built-in clock, null methylation | null first arg to parameterless overload | `ArgumentNullException` | Contract |

Reference-locked tests (file `EpigeneticsAnalyzer_ClockReference_Tests.cs`, oracle = R run of Horvath's `anti.trafo` /
`StepwiseAnalysis.R` formula on the supplement CSVs; clinical: BioAge `orig` formula run in R):

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| R1 | Horvath 2013 deterministic profiles g1/g2/zeros | 3.1727621534818597 / 92.40752651977084 / 34.605652418 | #2, #3, #5 (R-run) |
| R2 | Horvath 2013 gold-standard profile, `Throw` | 37.206298507985167 | #9 (R-run) |
| R3 | Gold-standard table integrity (353, named probes) | equals `goldstandard2` / pyaging reference_values | #9, #11 |
| R4 | NaN or absent β at 5 probes → imputed | 5.2674597586843346 | #3, #9 (R-run) |
| R5 | Single measured probe, rest imputed | 68.815661823977422 | #3, #9 (R-run) |
| R6 | Empty map default; non-clock CpGs ignored in every mode; `Throw` message; `Skip` = partial sum; undefined enum | see tests | #3 |
| R7 | Skin & blood g1/g2/zeros | 50.179470931882989 / 28.829808190687494 / 12.428819664840216 | #7 (R-run) |
| R8 | PhenoAge g1/g2/zeros | −13.764360562069996 / 97.120510042041658 / 60.664 | #8 (R-run) |
| R9 | Skin & blood / PhenoAge partial profile: `Throw` mode names the missing CpGs; caller-table overload imputation needs `referenceMeans`; caller means reproduce the measured age | see tests | #3, biolearn contract |
| R12 | Sesame medians: 1,119 CpGs covering all three clocks, verbatim biolearn values | see tests | #12 |
| R12b | Sesame medians = `round(Blood$median, 3)` of sesameData v1.17.1 `HM450.imputationDefault` (6 probes, unrounded values from R; full-table 486,425 / 486,425, embedded 1,119 / 1,119) | `Sesame450kClockMedians_AreSesameDataBloodMediansRoundedToThreeDecimals` | #13 |
| R12c | Sesame EPIC medians (`SesameEpicClockMedians`): 1,100 of 1,119 clock CpGs (the 19 450K-only probes absent), = `round(Blood$median, 3)` of `EPIC.imputationDefault` v1.17.1 (6 unrounded probes from R; 1,100 / 1,100); mean/max \|450K−EPIC\| 0.0196 / 0.357; `GetClockReferenceMedians(Epic)` = EPIC + 450K for the 19 → 1,119 | `SesameEpicClockMedians_*` | #13 (R) |
| R13b | EPIC reference (`ClockReferencePlatform.Epic` / `GetClockReferenceMedians`), observed = i mod 3 ≠ 0: skin & blood / PhenoAge / Horvath 2013; default platform stays 450K; explicit `referenceMeans` overrides the platform; 5-sample `HybridImputeClockMatrix` samples 0/4 per clock; MCP `referenceSet = 'sesame_epic'` | 2.3208155112065416 / 48.30350639523503 / 13.808016052165403; matrix skin & blood 34.358020144832 / 34.48991741741604, PhenoAge −13.819333459641044 / −33.305447507820915, Horvath 39.698329045073024 / 40.35208770730105 | #12 + #13 (biolearn `hybrid_impute` with the EPIC vector, `sesame_epic_clock_ages_oracle.py`) |
| R13 | Single-sample default imputation (Sesame medians), observed = i mod 3 ≠ 0: skin & blood / PhenoAge / Horvath 2013 (Sesame option) | 2.58145266306523 / 48.206142467632 / 13.9112004726249 | #12 (biolearn `hybrid_impute` run) |
| R14 | 5-sample matrix `HybridImputeClockMatrix` (rows < 80 % observed → reference; rows absent → reference; others → column mean): per-sample ages, 3 clocks | skin & blood 36.4731…–36.6050, PhenoAge −6.4628 / −2.2175 / −3.5559 / −8.2585 / −25.9489, Horvath 40.8979…/41.5517 | #12 (biolearn `hybrid_impute` run) |
| R10 | Clinical Phenotypic Age + mortality score, 4 profiles | 39.969278367237123 / 20.151246288788471 / 88.938949860236875 / 7.4904463451329093 (M 0.0189…, 0.0032…, 0.7942…, 0.00102…) | #10 (R-run) |
| R11 | Two-step Supplement 1 formula agrees within the printed-rounding 0.001003 y; monotone in age; extreme inputs finite; invalid inputs throw | see tests | #8 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Empty methylation map, intercept only | no CpG contributions, intercept 1.0 | age = 21·1.0 + 20 = 41.0 | Intercept-only behaviour |
| S2 | `HorvathAntiTransform` boundary x=0 | isolates transform boundary | 20.0 | INV-3 |
| S3 | Monotonicity | age(Y2) > age(Y1) for Y2 > Y1 across the boundary | strictly increasing | INV-4 property test |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Positive `HorvathAntiTransform`, x=1.0 | linear branch isolated | 41.0 | Cross-check with M-series |

---

### 4.4 BMIQ calibration (B15 audit A12, `EpigeneticsAnalyzer_Bmiq_Tests`, `StatisticsHelper_RPorts_Tests`)

| ID | Test | Expected (oracle: R 4.3.3, unmodified `NORMALIZATION.R` + `StepwiseAnalysis.R`, RPMM 1.25) |
|----|------|------|
| B1 | Embedded gold standard | 21,368 probes, file values; superset of the 353 clock values |
| B2 | Real 450K sample GSM4137709 | 20 locked β, profile sum; age 29.179048671 (normalised) / 33.624764407 (raw) |
| B3 | Synthetic profile | 20 locked β, sum; ages 39.811206175 / 43.823176982; mixture parameters of both fits |
| B4 | Values outside [0, 1] | `CalibrateUnitInterval` path; age 40.976069028 |
| B5 | Missing probes (NaN / absent; extra probe ignored) | sum and age 39.903122120 |
| B6 | 2,137-probe calibration (< nfit) | 10 locked β, sum |
| B7 | Validation | ≥ 3000 missing, unequal/invalid input, degenerate profile |
| B8 | `dbeta` / `pbeta` / `qbeta` / `optim` / `sample` ports | values printed by R |

### 4.5 Cohort `impute.knn` (B15 audit R2-A10, `EpigeneticsAnalyzer_ImputeKnn_Tests`, `ImputeKnnToolsTests`)

| ID | Test | Expected (oracle: R 4.3.3, `impute` 1.76.0 built from the Bioconductor source tarball; unmodified `StepwiseAnalysis.R` + `NORMALIZATION.R`) |
|----|------|------|
| K1 | 9 matrices (`impute_knn_oracle.tsv`): plain kNN k = 5 / 10, 3 omitted rows, 1 omitted row (`meanimp` needs > 1 row), value without neighbour, > `maxP` split, small block ≤ k, nested split, ties | every entry within 1e-12 |
| K2 | 4 samples × 21,368 probes (~220 NA each, 3 clock CpGs NA in sample 2): kNN (split branch, 21,368 > 1500 rows) + BMIQ | ages 37.9166575953948 / 37.9690414283759 / 36.4982299846817 / 34.9105991626758 (1e-6) |
| K3 | same, `normalizeBmiq = false` | 42.0862367510629 / 41.6675659335807 / 39.1729115527387 / 37.7009340667413 (1e-9) |
| K4 | probes absent from every sample (2 % of the gold standard + a clock CpG) | gold-standard fill, ages 38.962724398089 / 38.8584837155679 / 38.3553654487937 / 36.5073622057342 |
| K5 | single sample; ≥ 3000 missing in a sample; dictionary overload = matrix overload; guards | gold fill (no kNN); no kNN, no BMIQ, NaN age for a missing clock CpG |
| K6 | MCP `impute_knn` (12 × 4, k = 3) and `epigenetic_age_cohort` (2 samples, no BMIQ: 41.5433168259798 / 41.6744651958216) | R values |

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing test file for `CalculateEpigeneticAge`. Searched `tests/Seqeron/Seqeron.Genomics.Tests/` — only sibling epigenetics fixtures exist (Bisulfite, ChromatinState, CpGDetection). No prior coverage of the age clock.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | New unit |
| M2 | ❌ Missing | New unit |
| M3 | ❌ Missing | New unit |
| M4 | ❌ Missing | New unit |
| M5 | ❌ Missing | New unit |
| M6 | ❌ Missing | New unit |
| M7 | ❌ Missing | New unit |
| M8 | ❌ Missing | New unit |
| S1 | ❌ Missing | New unit |
| S2 | ❌ Missing | New unit |
| S3 | ❌ Missing | New unit |
| C1 | ❌ Missing | New unit |
| E1 | ❌ Missing | Added 2026-06-22 (embedded table) |
| E2 | ❌ Missing | Added 2026-06-22 (embedded table) |
| E3 | ❌ Missing | Added 2026-06-22 (embedded table) |
| E4 | ❌ Missing | Added 2026-06-22 (embedded table) |
| E5 | ❌ Missing | Added 2026-06-22 (embedded table) |
| E6 | ❌ Missing | Added 2026-06-22 (embedded table) |
| E7 | ❌ Missing | Added 2026-06-22 (embedded table) |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/EpigeneticsAnalyzer_CalculateEpigeneticAge_Tests.cs` — all cases for this unit.
- **Remove:** none (no prior tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| EpigeneticsAnalyzer_CalculateEpigeneticAge_Tests.cs | Canonical fixture (built-in partial-map cases use `ClockMissingCpGHandling.Skip`) | 34 |
| EpigeneticsAnalyzer_ClockReference_Tests.cs | Reference-locked clocks, missing-CpG handling, clinical Phenotypic Age (R1–R11) | 24 |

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
| 9 | S1 | ❌ Missing | Implemented | ✅ Done |
| 10 | S2 | ❌ Missing | Implemented | ✅ Done |
| 11 | S3 | ❌ Missing | Implemented | ✅ Done |
| 12 | C1 | ❌ Missing | Implemented | ✅ Done |
| 13 | E1 | ❌ Missing | Implemented | ✅ Done |
| 14 | E2 | ❌ Missing | Implemented | ✅ Done |
| 15 | E3 | ❌ Missing | Implemented | ✅ Done |
| 16 | E4 | ❌ Missing | Implemented | ✅ Done |
| 17 | E5 | ❌ Missing | Implemented | ✅ Done |
| 18 | E6 | ❌ Missing | Implemented | ✅ Done |
| 19 | E7 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 19
**✅ Done:** 19 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | Exact value 34.369192418 |
| M2 | ✅ Covered | Boundary 20.0 |
| M3 | ✅ Covered | 6.7254682646002895 |
| M4 | ✅ Covered | Non-clock CpG ignored |
| M5 | ✅ Covered | 0.7237849711018749 |
| M6 | ✅ Covered | ArgumentNullException |
| M7 | ✅ Covered | ArgumentNullException |
| M8 | ✅ Covered | ArgumentException |
| S1 | ✅ Covered | 41.0 intercept-only |
| S2 | ✅ Covered | 20.0 transform boundary |
| S3 | ✅ Covered | Monotonicity property |
| C1 | ✅ Covered | 41.0 transform positive |
| E1 | ✅ Covered | 353 CpGs + intercept 0.695507258 |
| E2 | ✅ Covered | Five named probe coefficients exact |
| E3 | ✅ Covered | 34.605652418 (built-in, empty map) |
| E4 | ✅ Covered | 68.200697468 (built-in, cg00864867) |
| E5 | ✅ Covered | 10.936325872311789 (built-in, exp branch) |
| E6 | ✅ Covered | Default == explicit overload |
| E7 | ✅ Covered | ArgumentNullException |

**Total in-scope cases:** 19 | **✅:** 19

---

## 6. Assumption Register

**Total assumptions:** 0

| # | Assumption | Used In |
|---|-----------|---------|
| — | (none) — the 353-CpG table is now embedded verbatim (sources #5, #6); the prior "caller-supplied" assumption is resolved. | — |

---

## 7. Open Questions / Decisions

0. **Decision (B15 review 2026-10-24):** all three Horvath-lab clocks and, since R5-A7 (2026-12-30), the Hannum, Weidner, Vidal-Bralo, Lin, PedBE, DNAmTL, Zhang elastic-net, GrimAge / GrimAge2 and DunedinPACE tables are embedded (Evidence sources #20-#30; oracle `TestData/Epigenetics/published_clocks_oracle.tsv`, tests `EpigeneticsAnalyzer_PublishedClocks_Tests`); Bocklandt 2011 is BLOCKED (no coefficients published) and stays a caller-coefficients case; missing clock CpGs are handled per the reference (`StepwiseAnalysis.R`: NA → `goldstandard2`, stop on absent probes) through `ClockMissingCpGHandling` — Horvath 2013 imputes by default, skin & blood / PhenoAge also impute by default, from the Sesame 450K medians that biolearn uses (A13, 2026-12-23; the earlier "no published reference means, throw by default" was too narrow — the reference tool ships them; `Throw` stays available), caller-table overloads keep sparse `Skip`. The clinical Phenotypic Age is implemented with Levine's unrounded parameters (BioAge `orig`). BMIQ array normalisation is a separate preprocessing algorithm (not implemented).
1. **Decision (updated 2026-06-22):** the published Horvath 353-CpG multi-tissue table (intercept 0.695507258 + 353 weights) is now embedded verbatim from Additional file 3 (source #5), cross-verified byte-identical against an independent mirror (source #6). A parameterless `CalculateEpigeneticAge(methylation)` overload computes age from the built-in clock; the caller-supplied-coefficients overload is retained unchanged for other clocks. The earlier framework-only decision (no bundled table) is superseded. The prior repo code's hard-coded 5-CpG "example coefficients" and single-branch `exp(x)−1` transform were defects and remain removed.
2. **Decision (superseded by F36 / R2-A7.2):** `PredictImprintedGenes` is listed under this unit in the Registry but is unrelated to the epigenetic-age clock; it stays out of scope for EPIGEN-AGE-001 and is neither modified nor tested here. Its former ad-hoc `ImprintingScore = diff/(maternal+paternal+0.01)` / `HasDMR = diff > 0.5` formulas are gone: the default is now the sourced criteria (Court 2014 intermediate-methylation screen, Akbari 2022 |Δ| > 0.20), validated under EPIGEN-CHROM-001.

---

## 8. Further Published Clocks, Mitotic Clocks, AltumAge and GP-age (R6-A5, F233-F237)

Test classes: `EpigeneticsAnalyzer_PublishedClocksR6_Tests` (clocks, mitotic clocks, BLUP, DunedinPoAm38), `EpigeneticsAnalyzer_AltumAgeGpAge_Tests`,
MCP `PublishedClocksR6ToolsTests`. Oracles (never the code under test): `TestData/Epigenetics/published_clocks_r6_oracle.tsv` (the **unmodified** biolearn 0.10.1
`ModelGallery` on three complete and two incomplete deterministic FNV-1a profiles per clock; for the Knight and DunedinPoAm38 intercepts the biolearn value is
replaced by the primary one: biolearn rounds Knight to 41.7 and DunedinPoAm38 to 8 digits; the authors' R code for EpiTOC1 / EpiTOC2 / MiAge (`aet21/EpiMitClocks`,
`perishky/meffonym`), Zhang's `pred.R` with `blup.coef` (cohort of 3) and `danbelsky/DunedinPoAm38` `PoAmProjector` (cohort of 6)), and
`TestData/Epigenetics/altumage_gpage_oracle.tsv` (biolearn `AltumAge` with torch 2.16 in float32; the GPy formula for GP-age).
Generators: `tools/review/oracles/B15/otherclocks_r6/` (`gen_published_clocks_r6_oracle.py`, `gen_altumage_gpage_oracle.py`).

| Case | Clocks | Expected (source) |
|------|--------|-------------------|
| Table sizes | Bohlin 251, Knight 148 (+ intercept 41.72579759), Lee control 546 / robust 558 / refined robust 395, Mayne 62, Zhang 2017 10, DunedinPoAm38 46, HRSInCHPhenoAge 959, Ying 999 / 585 / 1089, EpiTOC1 385, StocH 353 / P 513 / Z 514, Cortical 347, EpiTOC2 163, MiAge 268, BLUP 319,607 | counts of the primary files / biolearn CSV |
| Complete profiles | 17 catalogue clocks, 3 profiles each | biolearn 0.10.1 equals to 1e-9 relative |
| Missing CpGs | every clock, 450K and EPIC reference (`ClockMissingCpGHandling.ImputeReferenceMeans`), `Throw` | biolearn `sesame_450k` hybrid imputation on the same profile; `Throw` raises `ArgumentException` |
| EpiTOC1 | `Skip` | mean over the present CpGs as `epiTOC1.R` |
| EpiTOC2 / MiAge | complete, skip, missing | authors' R functions (`epiTOC2` with its `delta` / `beta0` table, `miage` with the optimiser of `meffonym`) and biolearn |
| Zhang BLUP | cohorts of 3 with NaN | `pred.R` (per-probe cohort mean, per-sample standardisation over all CpGs) |
| DunedinPoAm38 | cohort of 6 | `PoAmProjector` (quantile normalisation to the model means); fewer probes than the model requires gives null |
| DNAmClockCortical | default reference | `Ref_DNAm_brain_values` of the authors' repository |
| AltumAge | 3 complete, 450K / EPIC medians, `altumage_center`, `none` (NaN and absent CpGs) | biolearn `AltumAgeModel`, tolerance 2e-3 years (float32) |
| GP-age | models 10, 30, 71, a, b, c: 3 complete, 450K / EPIC medians, training mean (`Skip`) | GPy posterior mean (1e-8) |
| MCP | `published_clock`, `epitoc2`, `miage`, `zhang_blup_age`, `dunedin_poam38`, `altumage`, `gp_age` | the same oracle rows through the tool layer |

Reader extension tested through AltumAge: `TorchCheckpoint` (Analysis, used by MoRFchibi) now skips integer (`LongStorage`) tensors and gathers non-contiguous
(transposed) tensors through their strides; `AltumAge.pt` stores its weights with strides (1, 32).

## 9. Change History (R6-A5)

- 2026-12-30 R6-A5: embedded the clocks of the biolearn / pyaging catalogues that were missing (A5.1 to A5.3), AltumAge and GP-age (A5.4); OrganAge is BLOCKED
  (Olink plasma-protein input, preprint licence not verifiable: B15.md F237). The R5-A7 statement "Zhang 2019 BLUP and Zhang 2017 are not embedded" is removed.
  Bocklandt and Garagnani stay BLOCKED (1-CpG placeholders in biolearn; primary data not available).

## 10. Open Questions (R6-A5)

1. The primary coefficient files of Bohlin, Lee x3, Mayne, HRSInCHPhenoAge, Ying x3 and StocH / P / Z were not reachable (HTTP 403 for aging-us.com and tandfonline.com;
   no machine-readable supplement); the tables are the biolearn CSVs, cross-checked equal to the pyaging weights (max difference 3.6e-6, float32 storage).
2. GP-age is verified against the published GPy formula reproduced in numpy (GPy 1.13 does not import under numpy 2.5), not against GPy itself.
3. No real methylation profile is available offline: the oracle uses synthetic deterministic profiles only.
