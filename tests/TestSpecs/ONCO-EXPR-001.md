# Test Specification: ONCO-EXPR-001

**Test Unit ID:** ONCO-EXPR-001
**Area:** Oncology
**Algorithm:** Tumor Gene Expression Outlier (z-score) and Signature Score
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | cBioPortal — mRNA z-score normalization spec | 5 | https://docs.cbioportal.org/z-score-normalization-script/ | 2026-06-15 |
| 2 | cBioPortal-core NormalizeExpressionLevels.java (reference impl) | 3 | https://github.com/cBioPortal/cbioportal-core/blob/master/src/main/java/org/mskcc/cbio/portal/scripts/NormalizeExpressionLevels.java | 2026-06-15 |
| 3 | cBioPortal FAQ — default ±2 threshold | 5 | https://docs.cbioportal.org/user-guide/faq/ | 2026-06-15 |
| 4 | Lee et al. (2008) Inferring Pathway Activity — combined z-score | 1 | https://doi.org/10.1371/journal.pcbi.1000217 | 2026-06-15 |
| 5 | GSVA vignette — corroborates combined z-score | 3 | https://bioconductor.org/packages/devel/bioc/vignettes/GSVA/inst/doc/GSVA.html | 2026-06-15 |

### 1.2 Key Evidence Points

1. Per-gene expression z-score: z = (r − μ)/σ, μ and σ over the reference cohort — cBioPortal spec (source 1) and `getZ` in NormalizeExpressionLevels.java (source 2).
2. σ is the **sample** standard deviation with divisor (n−1) — NormalizeExpressionLevels.java `std()`: `std/(double)(v.length-1)` (source 2). This resolves the n vs n−1 ambiguity the prose leaves open.
3. Outlier classification is strict: z > 2 ⇒ overexpressed, z < −2 ⇒ underexpressed; ±2 inclusive is NOT altered — cBioPortal FAQ (source 3).
4. Zero-SD reference: the reference impl writes NA for that gene and continues with the next one; missing values are left out of μ and σ (source 2).
5. Signature / pathway activity combined z-score: a = (Σᵢ zᵢ)/√k over the k member genes — Lee et al. (2008) (source 4), corroborated by GSVA (source 5).

### 1.3 Documented Corner Cases

- Zero-SD (constant) reference cohort → no defined z-score (NA in the reference impl; other genes unaffected). [source 2]
- Reference cohort of size ≤ 1 → sample SD (n−1) undefined. [source 2]
- z = ±2 boundary → not an outlier (rule is strict). [source 3]
- Single-gene signature (k=1) → a = z₁; empty signature (k=0) → a undefined. [source 4]

### 1.4 Known Failure Modes / Pitfalls

1. Using population SD (n) instead of sample SD (n−1) gives wrong z-scores — reference impl uses (n−1). [source 2]
2. Treating ±2 as altered (≥ instead of >) over-calls outliers. [source 3]
3. Omitting the √k denominator in the signature score (plain mean would divide by k) inflates/deflates the activity. [source 4]

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CalculateExpressionZScore(double, IReadOnlyList<double>)` | OncologyAnalyzer | Canonical | z=(x−μ)/σ, σ sample SD (n−1) |
| `IdentifyOutlierGenes(IReadOnlyDictionary<string,double>, IReadOnlyDictionary<string,IReadOnlyList<double>>, double)` | OncologyAnalyzer | Canonical | per-gene z + strict >thr / <−thr classification |
| `CalculateSignatureScore(IReadOnlyList<double>)` | OncologyAnalyzer | Canonical | combined z-score a = Σz/√k |
| `CalculateDiploidExpressionZScores`, `CalculateAllSampleExpressionZScores` | OncologyAnalyzer | Canonical | cBioPortal cohort programs |
| `CalculateCopaScore`, `CalculateOutlierSum`, `CalculateTwoSidedOutlierSum`, `CalculateOutlierRobustT`, `CalculateMaximumOrderedSubsetT` | OncologyAnalyzer | Canonical | cancer outlier statistics |
| `CalculateOutlierSignificance` | OncologyAnalyzer | Canonical | SAM FDR, pooled and gene-specific p-values; tests P7–P9 |
| `SelectExpressedGenes`, `AdjustWithinGenesOfInterest`, `FindAberrantEvents` | OncologyAnalyzer | Canonical | OUTRIDER; tests O15–O18 |
| `EstimateEncodingDimension`, `SearchEncodingDimension` | OncologyAnalyzer | Canonical | OUTRIDER; tests O10–O14 |
| `DetectAberrantExpression` | OncologyAnalyzer | Canonical | OUTRIDER; tests O1–O5 |
| `FindMutuallyExclusiveOutlierPairs`, `AssessMutuallyExclusiveOutlierPairs`, `CreateClassPermutations` | OncologyAnalyzer | Canonical | Bioconductor `copa`, `copaPerm`; tests P1–P6 |
| `CalculateCombinedZScores`, `IdentifyConditionResponsiveGenes`, `CalculateSsGseaScores`, `CalculateSingscore` | OncologyAnalyzer | Canonical | signature scores |
| `TestSingscore`, `CreateRandomSignatures` | OncologyAnalyzer | Canonical | Bioconductor `singscore`; tests G1–G6 |
| `ExpressionDirection` (enum), `ExpressionOutlier` (record) | OncologyAnalyzer | Internal | result types, tested via IdentifyOutlierGenes |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | z(μ) = 0 when value equals the cohort mean | Yes | z=(μ−μ)/σ=0 [source 1] |
| INV-2 | z is monotone increasing in the value for a fixed cohort | Yes | z linear in x, σ>0 [source 1] |
| INV-3 | z(2μ−x) = −z(x): reflecting the value about the mean negates z | Yes | linearity of z [source 1] |
| INV-4 | Outlier iff z > +threshold (Over) or z < −threshold (Under); strict inequality | Yes | cBioPortal FAQ ">2 or <-2" [source 3] |
| INV-5 | Signature score of k equal z-scores all = c equals c·√k | Yes | a = (k·c)/√k = c√k [source 4] |
| INV-6 | Signature score with k=1 equals the single z-score | Yes | a = z/√1 = z [source 4] |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | z over-expressed | cohort {2,2,4,6,6} (μ=4,σ=2), x=10 | z = 3.0 | source 1,2 |
| M2 | z at mean | same cohort, x=4 | z = 0.0 | source 1 (INV-1) |
| M3 | z under-expressed | same cohort, x=−1 | z = −2.5 | source 1,2 |
| M4 | sample SD (n−1) used | cohort {2,2,4,6,6}: σ=√(16/4)=2, not √(16/5)=1.788 | x=6 ⇒ z=1.0 (n−1), would be 1.118 if n used | source 2 |
| M5 | outlier classify — over | IdentifyOutlierGenes, gene z=3.0, thr=2 | outlier, Over | source 3 |
| M6 | outlier classify — under | gene z=−2.5, thr=2 | outlier, Under | source 3 |
| M7 | boundary not outlier | x=8 ⇒ z=2.0 exactly, thr=2 | NOT an outlier | source 3 (strict >) |
| M8 | non-outlier excluded | x=4 ⇒ z=0 | not in outlier list | source 3 |
| M9 | signature combined z-score | z={3,1,−1,1}, k=4 | a = 4/√4 = 2.0 | source 4 |
| M10 | single-gene signature | z={2.5}, k=1 | a = 2.5 | source 4 (INV-6) |
| M11 | zero-SD reference throws | cohort {5,5,5} | ArgumentException | source 2 (NA) |

Added by review B25 (2026-12-23); expected values from the original programs or the papers' equations, see the Evidence file. M12-M14 are in `OncologyAnalyzer_IdentifyOutlierGenes_Tests`, the others in `OncologyAnalyzer_ExpressionOutlierStatistics_Tests`.

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| M12 | outlier detection with constant, single-value, empty cohort or missing value | these genes not reported, the other gene is | NormalizeExpressionLevels.java writes NA |
| M13 | missing cohort value | left out of μ, σ: z = 3.0 | NormalizeExpressionLevels.java |
| M14 | NaN threshold | ArgumentOutOfRangeException | contract: threshold > 0 |
| M15 | diploid z-scores, RPS11 | 18 published values | cBioPortal documentation |
| M16 | diploid z-scores: missing value, 9 diploids with minimum 10 and 9 | NA rules, 1.0337, -2.1233 | program run |
| M17 | all-sample z-scores, 4 option combinations | 1.1624, 1.2879, 1.3292, 1.2803 for sample 1 | program run |
| M18 | COPA q90, q05 of 12 genes | copa package values | copa 1.82.0 |
| M19 | OS over, under, two-sided; ORT over, under | R values | Eq. 2.2-2.4; Eq. 2.8-2.9 |
| M20 | MOST over, under; moments of top-k normal sums | scipy values, closed forms | Lian 2008 Eq. 7-8 |
| M21 | combined z-score, constant gene left out | GSVA values | GSVA zscore |
| M22 | ssGSEA raw and normalised | GSVA values | GSVA ssgsea |
| M23 | singscore up, up + down, undirected, uncentred, stable genes | singscore values | singscore |
| M24 | CORG with negative and positive mean t | G5, -2.0633577580025304; G11 + G4, 5.0048228188464545 | Lee 2008 |
| M25 | degenerate and invalid input of the new methods | NaN, null or exception as documented | contract |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | null reference cohort | CalculateExpressionZScore(x, null) | ArgumentNullException | guard |
| S2 | reference size 1 | cohort {5} | ArgumentException | (n−1) undefined |
| S3 | empty signature | CalculateSignatureScore({}) | ArgumentException | √k=0, k=0 invalid [source 4] |
| S4 | null signature | CalculateSignatureScore(null) | ArgumentNullException | guard |
| S5 | IdentifyOutlierGenes null args | null sample / null cohorts | ArgumentNullException | guard |
| S6 | gene missing reference | sample gene absent from cohorts dict | ArgumentException | cannot z-score without reference |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | INV-3 reflection | z(2μ−x) = −z(x) for cohort {2,2,4,6,6}, x=10 → 2μ−x=−2 → z=−3 | property | symmetry |
| C2 | INV-5 equal-z signature | z={c,c,c,c}=√k·c, c=1.5,k=4 → a=3.0 | property | variance stabilization |

### 4.4 Outlier pairs (`OncologyAnalyzer_ExpressionOutlierSignificance_Tests`; expected values from Bioconductor `copa`)

| ID | Test Case | Expected Outcome |
|----|-----------|------------------|
| P1 | pairs, no overlap, no normal outlier | 8 pairs, counts and quartile differences of `copa()` in its order |
| P2 | pairs, overlap 1, one normal outlier | 15 pairs of `copa()` |
| P3 | `copaPerm`, 20 permutations, seed 1 | same counts per permutation; p 0.2 / 0.35; FDR 35 % / 75 % |
| P4 | gene percentile 0.9 and 0.95 | G5–G2 only; empty (one gene left) |
| P5 | invalid matrix, classes, options, permutations; all quantiles 0 | exceptions |
| P6 | MAD of 0 | NaN by default; 40, 200, −100 with 0.001 (`do.copaFilter` scaling) |
| P7 | COPA, OS, ORT, MOST, over and under; 50 permutations, seed 3 | statistics, both p-values and FDR of `outlier_permutation_oracle.R` (8 cases) |
| P8 | gene with a MAD of 0 | NaN, pooled results of the other genes unchanged; a value with 0.001 |
| P9 | invalid arguments | exceptions |

### 4.5 Aberrant expression from read counts (`OncologyAnalyzer_DetectAberrantExpression_Tests`; expected values from Bioconductor `OUTRIDER`)

| ID | Test Case | Expected Outcome |
|----|-----------|------------------|
| O1 | 16 genes x 12 samples, no control for confounders | size factors, θ, means, p, FDR, z, log2 fold changes of the package |
| O2 | two samples excluded from the fit | θ, means and p of the package |
| O3 | two-sided p in both tails, down to 1e-84 | `pnbinom` of R, relative 1e-9 |
| O4 | counts without overdispersion; caller's interval | θ at the limit |
| O5 | invalid arguments | exceptions |
| O6 | principal components, q = 2; same with two excluded samples | a, θ, c, p, z of the package |
| O7 | autoencoder, q = 2 | loss of every step, θ, c, p, FDR, z of the package |
| O8 | autoencoder with two excluded samples | loss of the first steps, θ within 1 % |
| O9 | iteration limit and threshold; invalid control options | number of steps; exceptions |
| O10 | ω(β) of the hard threshold (`OncologyAnalyzer_EncodingDimension_Tests`) | published table within 5e-4, 25-digit evaluation within 1e-10 |
| O11 | encoding dimension by hard threshold, 30 x 15 and 16 x 12 | dimension and singular values of the package |
| O12 | area under the precision-recall curve, with ties | `PRROC` |
| O13 | search with added outliers, two directions; defaults | outliers and best dimension of the package; dimensions 2, 4, ... |
| O14 | invalid arguments of both methods | exceptions |
| O15 | expressed genes, two shares of samples; gene without reads (`OncologyAnalyzer_AberrantExpressionResults_Tests`) | genes of the package; not expressed |
| O16 | FDR within genes of interest; sample without such genes | values of the package; NaN |
| O17 | events with a z-score cutoff | events and values of the package |
| O18 | cutoff inclusive, given adjusted p-values, order; invalid arguments | stated events; exceptions |

### 4.6 Permutation test of a singscore (`OncologyAnalyzer_SingscoreSignificance_Tests`; expected values from Bioconductor `singscore`)

| ID | Test Case | Expected Outcome |
|----|-----------|------------------|
| G1 | up set; up + down set; stable genes | score, every null score, p of the package |
| G2 | undirected set | null scores of `simpleScore(knownDirection = FALSE)` |
| G3 | uncentred scores; equal scores in another gene order | same p; not counted as higher |
| G4 | signature genes that were not measured | ignored; no result when none is left |
| G5 | random signatures for seed 5; default count | R `set.seed` + `sample`; 1000 |
| G6 | invalid arguments | exceptions |

`StatisticsHelper.MinimizeLbfgsb` is tested in `StatisticsHelper_Lbfgsb_Tests` against R `optim` (no active bound, optimum at a bound, 24 of 25 variables at a bound, start outside the bounds, iteration limit, other settings).

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing expression / outlier / signature-score code in `OncologyAnalyzer.cs` (grep for expression/outlier/signature/z-score found only unrelated VAF/CI and SBS-signature code). No prior tests for ONCO-EXPR-001. New unit.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M11 | ❌ Missing | new unit, no tests exist |
| S1–S6 | ❌ Missing | new unit |
| C1–C2 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_IdentifyOutlierGenes_Tests.cs` — all cases for the three canonical methods.
- **Remove:** none (no prior tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| OncologyAnalyzer_IdentifyOutlierGenes_Tests.cs | canonical | 19 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | implemented | ✅ Done |
| 2 | M2 | ❌ Missing | implemented | ✅ Done |
| 3 | M3 | ❌ Missing | implemented | ✅ Done |
| 4 | M4 | ❌ Missing | implemented | ✅ Done |
| 5 | M5 | ❌ Missing | implemented | ✅ Done |
| 6 | M6 | ❌ Missing | implemented | ✅ Done |
| 7 | M7 | ❌ Missing | implemented | ✅ Done |
| 8 | M8 | ❌ Missing | implemented | ✅ Done |
| 9 | M9 | ❌ Missing | implemented | ✅ Done |
| 10 | M10 | ❌ Missing | implemented | ✅ Done |
| 11 | M11 | ❌ Missing | implemented | ✅ Done |
| 12 | S1 | ❌ Missing | implemented | ✅ Done |
| 13 | S2 | ❌ Missing | implemented | ✅ Done |
| 14 | S3 | ❌ Missing | implemented | ✅ Done |
| 15 | S4 | ❌ Missing | implemented | ✅ Done |
| 16 | S5 | ❌ Missing | implemented | ✅ Done |
| 17 | S6 | ❌ Missing | implemented | ✅ Done |
| 18 | C1 | ❌ Missing | implemented | ✅ Done |
| 19 | C2 | ❌ Missing | implemented | ✅ Done |

**Total items:** 19
**✅ Done:** 19 | **⛔ Blocked:** 0 | **Remaining:** must be 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1–M11 | ✅ | implemented with exact evidence-derived values |
| S1–S6 | ✅ | argument validation covered |
| C1–C2 | ✅ | property invariants covered |

In-scope cases: 19; ✅ = 19.

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Caller supplies reference cohorts and signature gene sets (scope decision, not numeric) | API shape |
| 2 | Inputs are on a normalization scale where a z-score is meaningful (scale-agnostic; no output change) | Contract §3 |

---

## 7. Open Questions / Decisions

1. SD divisor (n vs n−1) — RESOLVED: the diploid program uses n−1, the all-sample program n; both are implemented.
2. Threshold strictness — RESOLVED: strict `>`/`<` per cBioPortal FAQ wording.
