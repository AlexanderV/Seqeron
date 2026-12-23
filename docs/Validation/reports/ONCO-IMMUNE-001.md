# Validation Report: ONCO-IMMUNE-001 — Tumour Immune-Infiltration Estimation

- **Validated:** 2026-12-23 (B26 full review; supersedes 2026-06-25)   **Area:** Oncology / Tumour Immunology
- **Canonical surface (this unit):**
  - `ImmuneAnalyzer.EstimateInfiltration(...)` (+ `commonGenes` and `isAffymetrix` overloads) — ESTIMATE ssGSEA immune/stromal scores + the Affymetrix purity cosine (`TumorPurity` = `EstimateTumorPurity(EstimateScore)`, NaN where negative).
  - `ImmuneAnalyzer.EstimateTumorPurity(double estimateScore)` — Yoshihara (2013) purity `cos(a + b·score)`, NaN out of domain.
  - `ImmuneAnalyzer.DeconvoluteImmuneCells(...)` — NNLS deconvolution (Lawson–Hanson / Abbas 2009) on the signature matrix; `DefaultSignatureMatrix`.
- **Stage A verdict:** PASS-WITH-NOTES (formulas and constants correct; notes: `DefaultSignatureMatrix` is an illustrative toy, ESTIMATE common-gene list not embedded, purity coefficients are Affymetrix-calibrated)
- **Stage B verdict:** FIXED (was PASS) — ssGSEA tie handling and stale HGNC symbols fixed; NaN expression semantics defined; NNLS: dependent entering candidates are rejected (Lawson–Hanson step 6, was an iteration-limit cycle); audit round 1 WP2 (2026-12-23, A1-5) replaced the whole Cholesky solver (not scale-free: x = 0 for data of about 1e-9; squared condition number) by the canonical Householder-QR solver `OncologyAnalyzer.SolveNonNegativeLeastSquares` — contract change: reaching `maxIterations` throws `InvalidOperationException`; purity verified (no defect)
- **End state:** ✅ FIXED

> **Superseded in part (B26 review, 2026-12-23):** the 2026-06-25 claim "no defect; ssGSEA realises the validated formulas" is withdrawn for tied expression values (position ranks instead of average ranks; deviations of 7–20 % in the ESTIMATE score on tied data versus the ESTIMATE package algorithm). The text from "Scope note" on is the 2026-06-25 report, kept as history. Evidence: `docs/Evidence/ONCO-IMMUNE-001-Evidence.md` (section "B26 review").

> **Also withdrawn (audit round 1, WP3, 2026-12-23):** the history text below that calls `InfiltrationResult.TumorPurity` a clamped, "relative" value computed by a separate `ComputeTumorPurity` ("intentional difference", "the un-normalised single-sample ssGSEA integral never reaches the NaN domain", `M9`/`INV-3` as `clamp(cos)`) is wrong: the field is `EstimateTumorPurity(EstimateScore)` (one cosine, NaN where negative, reachable with N ≳ 6580 ranked genes), `ComputeTumorPurity` no longer exists, and no reference normalises scores against a cohort. See the WP3 section.

---

## 2026-12-23 — Audit round 1, WP3 (A1-6 `EstimateInfiltration` guard / purity, A1-11 stale rows)

- **Sources opened:** tidyestimate 1.1.1 CRAN tarball (`estimate_score.R`, `filter_common_genes.R`, vignette, `purity_data_affy.rda` summary statistics), ESTIMATE `estimateScore.R` (rdrr.io mirror of R-Forge), Yoshihara 2013 (nature.com HTML), R 4.3.3 base-R oracle. Details, verbatim facts and oracle numbers: `docs/Evidence/ONCO-IMMUNE-001-Evidence.md` (last section).
- **A1-6a (guard).** `EstimateInfiltration` was the only member of the unit without `LimitationPolicy.Enforce("ONCO-IMMUNE-001")` although its result carries the Affymetrix purity. Added (core overload, after argument validation); Strict throws, Moderate / Permissive allow. Closes the B34 → B26 request (QUEUE.md; MCP-ONCO-001 F-1 / OQ-6): B34 must not add its own guard.
- **A1-6b (two cosines).** `ComputeTumorPurity` (`Math.Clamp(cos, 0, 1)`) deleted; `InfiltrationResult.TumorPurity` = `EstimateTumorPurity(EstimateScore)` (bit-identical, NaN where cos < 0 as ESTIMATE / tidyestimate `NA`). At ESTIMATE score 7856.58 (N = 8000) the field said 0.0, R says NA; the upper end needs no clamp (cos ≤ 1; training scores −4071.5 … 4701.3 give 0.27 … 1.0). R numbers for N = 4200 … 16000 in the Evidence; tests `EstimateInfiltration_PurityAtTheEndsOfTheCosine_MatchesR` (7), `…_TumorPurity_IsExactlyEstimateTumorPurityOfTheEstimateScore`, `EstimateTumorPurity_ReferenceScores_AreTheCosineWithoutAnyClamp`.
- **A1-6c (claims).** "cohort-/rank-normalised" and "relative value" were wrong: both packages rank every sample on its own (`rank(ties.method = "average")`, `10000 · rank / N`), the score depends only on that sample and on N; the purity is an absolute Affymetrix-only value (`estimate_score(df, is_affymetrix = TRUE)`, `estimateScore(platform = "affymetrix")`), and for other platforms the packages return the three scores only. Corrected in the XML docs, the algorithm doc, the Evidence, the TestSpec, `LimitationPolicy` text and `LIMITATIONS.md`. New additive overload `EstimateInfiltration(profile, bool isAffymetrix, …)` (`false` → `TumorPurity` NaN); the existing overloads keep their behaviour (always the cosine) — rationale in the Evidence.
- **Kept divergence (not reference-confirmed):** an empty profile scores 0 and evaluates the purity at 0 (0.8225); R reports NA. Pinned by MCP-ONCO-001 `D082` and property / fuzz / mutation tests.
- **A1-11.** The three stale scikit-learn rows of the TestSpec and the Evidence Assumption 2 (and its "out of scope" pipeline remark) now name the R `e1071` reference / are marked superseded; `IMMUNE-NUSVR-001` documents and the checklists were checked (see the batch summary).
- **Behaviour changes of public methods:** `TumorPurity` NaN instead of 0.0 where cos < 0; Strict-mode exception from every `EstimateInfiltration` overload; new overload.

---

## 2026-12-23 — B26 full review

### Sources opened
ESTIMATE R package `estimateScore()` (GPL, read only) and `tidyestimate` (`estimate_score.R`, gene sets, `common_genes`), Yoshihara 2013, Barbie 2009 / GSVA `ssgsea`, Lawson & Hanson 1995, `scipy.optimize.nnls` 1.18.1 (executed), CIBERSORT script and Newman 2015 (the Abbas/NNLS context).

### Stage A
- Purity coefficients 0.6049872018 / 0.0001467884, `ESTIMATE = immune + stromal`, NA below zero, ssGSEA τ = 0.25 with the integral of the running sum: **correct** (re-read from `estimateScore()` and tidyestimate).
- Notes: the ESTIMATE package ranks only its 10,412 common genes (GPL data, not embedded; new `commonGenes` overload); the purity cosine was calibrated on Affymetrix data; `DefaultSignatureMatrix` is 22 LM22 cell-type names × 5 hand-assigned markers (illustrative, not LM22 — XML doc corrected); the 141+141 default lists were compared with the paper's Supplementary Data 1 (xlsx, `estimate_signature_check.py`): identical in content and order; six of the original symbols have been renamed in HGNC (handled by aliases).

### Stage B — findings
| # | Defect | Reference value | Fix |
|---|--------|-----------------|-----|
| F-G | Equal expression values got distinct position ranks in dictionary order; R uses `rank(ties.method = "average")` | S1/S2/S3 tied profiles (982 genes): ESTIMATE 254.443 / 299.033 / 120.346 (old code 273.43 / 319.42 / 144.41: +7.5 % / +6.8 % / +20 %) | average ranks; ties ordered by ordinal gene symbol (deterministic) |
| F-H | Six signature symbols renamed since the original list (FYB→FYB1, WISP1→CCN4, GPR124→ADGRA2, LPPR4→PLPPR4, TXNDC3→NME8, ODZ4→TENM4) never matched current data | tidyestimate gene sets | `SignatureGeneSymbolAliases`; either symbol matches |
| F-I | No way to rank only the ESTIMATE common genes | `filterCommonGenes` | new overload `EstimateInfiltration(profile, immune, stromal, commonGenes)` |
| F-L | NaN expression produced an undefined ordering | — | NaN = not measured (not ranked, not counted in N); ±Infinity ordinary; documented |
| F-K | Local Pearson implementation duplicated `StatisticsHelper` | — | `ComputePearsonCorrelation` delegates to `StatisticsHelper.PearsonCorrelation` (0 for undefined) |
| F-M | `DefaultSignatureMatrix` documented as LM22-like | — | XML doc / algorithm doc state it is an illustrative toy |
| F-N | `SolveNnls` had no Lawson–Hanson step 6: an entering variable with coefficient 0 in the passive-set fit was dropped and chosen again until `maxIterations` (blocking lower-dual candidates; `0/0` alpha ratio possible) | `scipy/optimize/src/nnls.c` (candidate rejected, `w = 0`); `scipy.optimize.nnls` on 60 harsh systems (columns equal to within 1e-6…1e-8): 8 worse than scipy, worst excess 1.2e-7 → 6 worse, 7.6e-8; harsh system 23 (25 × 4) 5.8e-8 → −3e-16 | rejection of the candidate (`w = 0`, next candidate); superseded by the canonical solver (WP2, F-P) which has the rule |
| F-O | Passive-set normal equations lose accuracy (cond²·eps) | `scipy.optimize.nnls`: 280 random systems worst residual excess 2.2e-13 → 3.6e-15, solution within 1.3e-14 → 1.1e-14; 12 ABIS-sized systems 1.4e-13 → 5.7e-14; consistent 15 × 8 system 5.8e-14 → 4e-15 | guarded iterative refinement on the residual of the original system (accepted only if the residual norm decreases); superseded by the canonical Householder-QR solver (WP2, F-P) |
| — | NNLS remaining limit | columns equal to ~1e-7 (cond > 1e7): the normal equations cannot resolve a column that scipy's QR accepts; 6 of 60 harsh systems worse, worst excess 7.6e-8 (1.6e-5 relative); long-double check: the solve on the chosen support is exact | RESOLVED by WP2 (F-P): the canonical Householder-QR solver reaches scipy's residual on all 60 harsh systems (worst relative deviation 1.0e-16) |
| F-P | `SolveNnls` (Cholesky / normal equations) was a second NNLS implementation next to the canonical `OncologyAnalyzer.SolveNonNegativeLeastSquares` and was not scale-free: absolute tolerances (`maxW <= 1e-15`, pivot `1e-15`, `|x| < 1e-15`) with the dual scaling as the square of the unit — data of about 1e-9 returned x = 0, every fraction 0; the normal equations additionally squared the condition number | `nnls.f` / `nnls.c` (stop at `w <= 0`, no absolute tolerance); `scipy.optimize.nnls` 1.18.1 on 8 + 60 + 280 + 12 systems at scales 1, 1e-12, 1e12: old solver 237 / 280, 60 / 60 and 12 / 12 systems deviating at scale 1e-12, 9 / 60 harsh and 6 / 280 random at scale 1; canonical solver worst relative residual 9.4e-16, KKT 2.3e-15, solution 4.3e-15 (1.7e-10 for the random ill-conditioned kind) | `SolveNnls` validates the shapes and calls `OncologyAnalyzer.SolveNonNegativeLeastSquares`; Cholesky loop, refinement and `SolveLinearSystem` (+3 tests) deleted; `maxIterations` ≤ 0 selects 3n; CONTRACT CHANGE: the limit throws `InvalidOperationException` (was a silent partial result) |
| — | `EstimateTumorPurity` | hacksig / tidyestimate formulas | no defect |

Numbers: ESTIMATE ssGSEA vs the base-R re-expression ≤ 5e-12 (default lists and explicit current-symbol lists), with `commonGenes` ≤ 1e-9; hand-computed tie case exact.

### Tests
New `ImmuneAnalyzer_EstimateReference_Tests` (13), `ImmuneAnalyzer_NnlsReference_Tests` (13 attributes, 27 cases at run time; eight scipy systems incl. one random consistent and one harsh near-collinear) — after WP2: 50 attributes, 57 cases at run time (+ 280 random, 60 harsh, 12 ABIS systems at three scales, scale equivariance, iteration-limit contract, validation, deconvolution-level scale tests), `ImmuneAnalyzer_NumericKernels_Tests` 14 → 11 (the 3 `SolveLinearSystem` tests deleted); `StandardizeColumns` / population z-score tests replaced by R-sourced `Standardize` / `StandardizeMatrix` tests. See `tests/TestSpecs/ONCO-IMMUNE-001.md` §4.4 / §5.7.

### Verdict
Stage A PASS-WITH-NOTES; Stage B FIXED; `DeconvoluteImmuneCellsNuSvr` / `RunCibersort` / loaders belong to **IMMUNE-NUSVR-001** (see its report).

---

## 2026-06-25 — original report (superseded in part, kept as history)

**Scope note.** The CIBERSORT ν-SVR deconvolution (`DeconvoluteImmuneCellsNuSvr`), the LM22-format loader (`LoadSignatureMatrix`), and the bundled ABIS matrix (`LoadBundledAbisSignatureMatrix`) live in the **same source file and test fixture** but constitute the separate, already-CLEAN unit **IMMUNE-NUSVR-001**. They are referenced here but **not re-litigated**; LM22 being caller-supplied (Stanford no-redistribution licence) is the documented, acceptable boundary of that unit. This report validates only ONCO-IMMUNE-001's own surface above.

---

## Stage A — Description

### Sources opened THIS session & what they confirm
- **Yoshihara et al. (2013), Nat Commun 4:2612 (ESTIMATE)** — via two independent reference reimplementations retrieved this session:
  - `hacksig::hack_estimate` CRAN refman — *"Purity = cos(0.6049872018 + 0.0001467884 * ESTIMATE)"* and *"The ESTIMATE score is defined as the combination (i.e. sum) of immune and stroma scores."*
  - `tidyestimate` reference R (`estimate_score.R`) — verbatim `cos(0.6049872018 + 0.0001467884 * estimate)` followed by `ifelse(purity < 0, NA, purity)`.
  Both coefficients match the code constants `EstimatePurityCoefficientA = 0.6049872018` / `EstimatePurityCoefficientB = 0.0001467884` to the last digit. ESTIMATE score = immune + stromal. Calibration is Affymetrix/ABSOLUTE-derived (scope note below).
- **Barbie et al. (2009), Nature 462:108–112 + Hänzelmann et al. (2013) GSVA + GenePattern ssGSEAProjection docs** — ssGSEA definition confirmed: genes are replaced by their **ranks** L={r₁…r_N} ordered N→1; the enrichment score is the **sum (integration)** of the difference between the weighted ECDF of in-set genes `P_wG` and the ECDF of the remaining genes `P_NG`; the hit weight is `|rank|^τ` with **τ = 0.25** for `method="ssgsea"`.
  - **Decisive detail** confirmed against the GSVA source (`R/ssgsea.R`): `R <- apply(X, 2, function(x) as.integer(rank(x)))` then `Ra <- abs(R)^alpha` (alpha=0.25). The weight is therefore on the **integer rank-order statistic** (1…N), **not** the expression value and **not** the max-deviation of classic GSEA. The code's `rank = n − i` (highest expression → rank N) with `Math.Pow(rank, 0.25)` and the integral-of-running-sum is exactly this.

### Formula check
| Claim | Source (this session) | Code | Match |
|---|---|---|---|
| Purity = cos(a + b·ESTIMATE), a=0.6049872018, b=0.0001467884 | Yoshihara 2013 / hacksig / tidyestimate | `EstimateTumorPurity` (`ComputeTumorPurity` was deleted 2026-12-23, A1-6b) | ✅ exact |
| ESTIMATE score = Immune + Stromal | hacksig refman | `estimateScore = immune + stromal` | ✅ |
| Out-of-domain (cos < 0) → NA | tidyestimate `ifelse(purity<0,NA,purity)` | `EstimateTumorPurity`: `purity < 0 ? NaN : purity` | ✅ exact |
| ssGSEA τ=0.25; hit weight = `rank^τ` (integer rank N…1); score = Σ(P_hit − P_miss) | Barbie 2009 / GSVA `ssgsea.R` | `ComputeSsGseaScore` | ✅ |
| NNLS min‖m−Sf‖² s.t. f≥0, then Σf=1 | Lawson–Hanson / Abbas 2009 | `SolveNnls` + normalization | ✅ |

### Edge-case semantics (sourced/defined)
- **`EstimateInfiltration`** empty profile → Immune=Stromal=ESTIMATE=0, TumorPurity = cos(a) (clamped path). ✅
- No overlapping genes → scores 0 (guards `nHits==0 || nMiss==0`, `totalHitWeight==0`). ✅
- **`EstimateTumorPurity`** mirrors the R reference: returns `NaN` when cos<0 (arg past π/2, score ≳ 6579.6), **not** a clamped 0 — a clamped 0 would falsely read as a valid all-stroma estimate. The default-path `InfiltrationResult.TumorPurity` instead clamps to [0,1]; this is an intentional difference (the un-normalised single-sample ssGSEA integral never reaches the NaN domain, so the relative field stays in range). ✅
- `DeconvoluteImmuneCells`: no overlapping genes → all fractions 0, OverlappingGenes=0; pure type → exact identity. ✅
- Null → `ArgumentNullException` (both methods). ✅

### Independent cross-check (hand computation THIS session — exact numbers)
Yoshihara purity `cos(0.6049872018 + 0.0001467884·s)`, NaN if negative:

| ESTIMATE score s | cos argument | purity | test |
|---|---|---|---|
| 0 | 0.604987201800 | **0.8225093766958238** | E1 ✅ |
| 1000 | 0.751775601800 | **0.7304773970805112** | E2 ✅ |
| 2500 | 0.971958201800 | 0.5636831556684971 | E7 (identity) ✅ |
| 3000 | 1.045352401800 | **0.5015970942006772** | E3 ✅ |
| 6000 | 1.485717601800 | **0.0849761233112934** | E5 (below cutoff) ✅ |
| 6600 | 1.573790641800 | cos = −0.00299 → **NaN** | E5 (above cutoff) ✅ |
| 7000 | 1.632506001800 | cos = −0.06167 → **NaN** | E4 ✅ |
| −2000 | 0.311410401800 | 0.9519023675717762 | E6 (monotone) ✅ |

Negative-cosine cutoff (arg = π/2): **s = (π/2 − a)/b ≈ 6579.601** — consistent with E5's "~6579.6" boundary.

ssGSEA controlled small input — profile {A=100, B=1, C=0.5}, set {A,C}, τ=0.25, ranked desc A(rank3)/B(rank2)/C(rank1), nHits=2, nMiss=1, missStep=1, TW=3^¼+1:
- hit A → RS=3^¼/TW, integral+=RS; miss B → RS−=1; hit C → RS+=1/TW=0; integral = **(3^¼−1)/(3^¼+1) = 0.13646973766…** (M14a — matches the test's runtime closed-form expression; *note: the prior report's prose figure "≈0.136548" was a rounding slip — the true value is 0.136470*).
- Single hit at top rank (3 genes): RS 1 → 0.5 → 0, integral **+1.5** (M14b — distinct from the 1.0 a max-deviation GSEA would give).
- Single hit at bottom rank: RS −0.5 → −1.0 → 0, integral **−1.5** (M14c).

### Findings / divergences (Stage A)
1. **Honest-scope note (not a defect):** the `DeconvoluteImmuneCells` default signature is a representative 5-marker × 22-cell-type matrix, *not* the full ~547-gene LM22; this default deconvolution is NNLS, *not* ν-SVR (ν-SVR + LM22-loader = the separate IMMUNE-NUSVR-001). The relative `InfiltrationResult.TumorPurity` applies the Affymetrix-calibrated cosine to an un-normalised single-sample ssGSEA integral, so that field's absolute number is not clinically meaningful — explicitly declared in the XML docs; tests assert only formula identities + invariants, never clinical accuracy. `EstimateTumorPurity` is the opt-in path that applies the cosine to a caller-supplied, ESTIMATE-scale Affymetrix score (the clinically-calibrated route). → PASS-WITH-NOTES, correctly scoped.
2. **ssGSEA weighting re-confirmed correct (decisive Stage-A point):** `rank^0.25` (integer rank order N…1), integral form. Re-verified against the GSVA `ssgsea.R` source this session — a genuine source-grounded match, not a code echo.
3. **`DefaultImmuneSignatureGenes` / `DefaultStromalSignatureGenes` are now the full 141-gene ESTIMATE signatures** (extracted from ESTIMATE R `SI_geneset.gmt`), correcting the earlier "5-marker default for infiltration" wording — the 5-marker matrix is only the *deconvolution* default. Not a defect; the gene-list content is a documented data table, and tests exercise the algorithm via controlled custom sets (same code path) plus the default-signature ordering/identity tests.

---

## Stage B — Implementation

- **Code path:** `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs`
  - `EstimateInfiltration` (402–432), `EstimateTumorPurity` (473–481), `ComputeTumorPurity` (1256–1260; deleted 2026-12-23, A1-6b), `ComputeSsGseaScore` (911–972) — 2026-06-25 line numbers
  - `DeconvoluteImmuneCells` (512–599), `SolveNnls` (a validating wrapper over `OncologyAnalyzer.SolveNonNegativeLeastSquares` since WP2; the former passive-set LSQ and Gaussian elimination are deleted — line numbers of the 2026-12-23 B26 review), Pearson/RMSE helpers (1518–1560).

### Formula realised correctly?
- **ssGSEA:** ranks descending; `totalHitWeight = Σ (n−i)^0.25` over hits; walks accumulating `(n−i)^0.25/totalHitWeight` on hits and `−1/nMiss` on misses, summing the running difference into `integral`. Exactly Σ(P_hit − P_miss) with integer-rank-order weighting. ✅
- **`EstimateTumorPurity`:** `cos(a + b·estimateScore)`, then `purity < 0 ? NaN : purity` — verbatim Yoshihara + tidyestimate NA handling. ✅
- **`InfiltrationResult.TumorPurity`** (2026-06-25 text, **withdrawn 2026-12-23, A1-6b**): it was `ComputeTumorPurity` = same cosine with `Math.Clamp(_,0,1)` ("relative-path design"); now the field is `EstimateTumorPurity(EstimateScore)`, NaN where the cosine is negative.
- **NNLS:** Lawson–Hanson active-set; gradient `w = Aᵀ(b − Ax)`; canonical Householder-QR Lawson–Hanson solver (WP2; was passive-set normal equations via Gaussian elimination); scale-free stop `w <= 0`; Σf=1 normalization guarded by `sum > 0`. ✅

### Cross-verification table recomputed vs code (fixture executed this session)
| ID | Expected (sourced/hand-computed) | Code | Match |
|----|----|----|----|
| E1 | purity(0) = 0.8225093766958238 | ✅ | ✅ |
| E2 | purity(1000) = 0.7304773970805112 | ✅ | ✅ |
| E3 | purity(3000) = 0.5015970942006772 | ✅ | ✅ |
| E4 | purity(7000) = NaN | ✅ | ✅ |
| E5 | purity(6000)=0.0849761233112934; purity(6600)=NaN | ✅ | ✅ |
| E6 | strictly decreasing over −2000…6000 | ✅ | ✅ |
| E7 | purity(2500) = cos(a+b·2500) identity | ✅ | ✅ |
| M14a | (3^¼−1)/(3^¼+1) ≈ 0.13646974 | ✅ | ✅ |
| M14b/c | +1.5 / −1.5 integral | ✅ | ✅ |
| M1 | empty → scores 0, purity=cos(a) | ✅ | ✅ |
| M10/INV-4 | ESTIMATE = immune + stromal | ✅ | ✅ |
| M9/INV-3 | purity = clamp(cos(a+b·score)) ∈ [0,1] | ✅ | ✅ |
| M5/M6/S1 | pure/50:50/75:25 NNLS exact fractions | ✅ | ✅ |
| INV-1/2 | f≥0, Σf=1 | ✅ | ✅ |

### Variant/delegate consistency
`EstimateInfiltration`, `EstimateTumorPurity`, `DeconvoluteImmuneCells` are independent static methods (no `*Fast`/instance variants). `EstimateTumorPurity` and the `InfiltrationResult.TumorPurity` field share the same cosine; E7 confirms the closed-form identity. Test-file constants mirror the source constants exactly.

### Numerical robustness
ssGSEA → 0 on `nHits==0 || nMiss==0` and `totalHitWeight==0`; purity NaN guard (no clamp masking); NNLS normalization guarded by `sum > 0`; Pearson denominator `< 1e-15 → 0`; RMSE `n==0 → 0`. Negative (log-transformed) expression handled (C2/C2b). ✅

### Test quality audit
The ONCO-IMMUNE-001 tests (M1, M3, M5, M6, M9–M14, S1–S4, C1–C3, INV-1…5, E1–E7) assert exact sourced/hand-computed values (1e-10 for identities, 1e-6 for computed), are deterministic, and cover every Stage-A path: purity at several scores, out-of-domain → NaN, the NaN-vs-clamp distinction, immune-vs-stromal scoring, ssGSEA rank-vs-expression and integral-vs-max-deviation discriminators (M14a/b/c), empty/no-overlap/null/negative/extreme. No tautological "does not throw"-only MUST tests on the canonical surface; E1–E7 trace to the Yoshihara formula and the tidyestimate NA rule, not to code echoes. Coverage of the canonical surface is complete. (The fixture's NSVR-*/ABIS-* tests belong to IMMUNE-NUSVR-001.)

Fixture run this session: **65/65 pass** (ONCO-IMMUNE-001 + the co-located IMMUNE-NUSVR-001 tests), 0 failed. No code/test changed → full unfiltered suite not re-run (per protocol, doc-only sessions keep the prior green baseline).

### Findings / defects
None on the ONCO-IMMUNE-001 canonical surface.

---

## Verdict & follow-ups
- **Stage A: PASS-WITH-NOTES** — purity coefficients, NA out-of-domain rule, ESTIMATE=immune+stromal, and the ssGSEA integer-rank `rank^0.25` integral all match authoritative reference implementations retrieved this session, verbatim. Notes are honest, declared scope simplifications (representative deconvolution matrix vs LM22; relative single-sample purity vs absolute `EstimateTumorPurity`).
- **Stage B: PASS** — code faithfully realises the validated formulas; every cross-check recomputed by hand and via the fixture matches.
- **End state: ✅ CLEAN** — no defect; nothing changed. ONCO-IMMUNE-001 tests green within the 65/65 fixture. LM22/exact-CIBERSORT remain the separate IMMUNE-NUSVR-001 (caller-supplied LM22 = accepted boundary).

---

### Historical appendix (prior reports, retained as evidence)
The pre-2026-06-25 report (2026-06-24 and earlier) covered the same unit before the campaign split out IMMUNE-NUSVR-001 and added `EstimateTumorPurity`. Key historical facts retained: the original ESTIMATE-purity/ssGSEA/NNLS implementation was validated CLEAN under `cb113ce`/`a3b9e83b`; the opt-in `EstimateTumorPurity` and the ν-SVR + ABIS additions were limitation fixes (now IMMUNE-NUSVR-001). The 2026-06-24 prose figure for M14a ("≈0.136548") was a rounding slip; the source-exact value is **(3^¼−1)/(3^¼+1) = 0.13646973766…**, which is what the test asserts at runtime — no code defect.

## Runtime enforcement (LimitationPolicy)

This unit's guarded branch — ABIS/caller-matrix immune deconvolution and the ESTIMATE→ABSOLUTE purity transform (no CIBERSORT-LM22 parity) — has **minimum access mode `Moderate`** (`Seqeron.Genomics.Core.LimitationCatalog`). Under the default `LimitationPolicy.DefaultMode = Moderate` it is **allowed** (this guarded branch throws only under `Strict`); see [LIMITATIONS.md](../LIMITATIONS.md) › Runtime enforcement. Additive policy layer; the validated contract and `✅ CLEAN` verdict are unchanged.
