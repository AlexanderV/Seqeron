# Validation Report: IMMUNE-NUSVR-001 — CIBERSORT ν-SVR Immune Deconvolution (+ bundled ABIS)

- **Validated:** 2026-12-23 (B26 full review; supersedes 2026-06-25)   **Area:** Oncology
- **Canonical method(s):** `ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr`, `RunCibersort` (new), `LoadBundledAbisSignatureMatrix`, `LoadSignatureMatrix`; internal `LibSvmNuSvr`; R stream via the canonical `Infrastructure/RDefaultRandom`
- **Stage A verdict:** PASS-WITH-NOTES (the 2026-06-25 PASS compared with scikit-learn on a pipeline that is not CIBERSORT's: per-column population z-score, custom SMO, RMSE on raw scale; description rewritten from the CIBERSORT script, LIBSVM and R sources)
- **Stage B verdict:** FIXED (was PASS) — solver, standardisation, ν selection, missing CIBERSORT pipeline stages and a corrupted resource found and fixed; now equal to R `e1071` / `preprocessCore` / `set.seed`+`sample`
- **State:** ✅ FIXED (limitation: LM22 caller-supplied by licence; `DefaultSignatureMatrix` illustrative — documented)

> **Superseded (B26 review, 2026-12-23):** everything below the next section is the report of 2026-06-25 and is kept as history. Its claims "agreement with scikit-learn < 1e-6 / pipeline step for step identical to CIBERSORT" are **withdrawn**: the previous code standardised each signature column separately with the population standard deviation and used a hand-written SMO; CIBERSORT standardises the whole matrix with one mean and the sample standard deviation and runs LIBSVM. Evidence: `docs/Evidence/IMMUNE-NUSVR-001-Evidence.md`.

---

## 2026-12-23 — B26 full review (real CIBERSORT / LIBSVM comparison)

### Sources opened
CIBERSORT R script v1.04 (read only; copies in the IOBR and CIBERSORT GitHub packages), LIBSVM `svm.cpp` (github.com/cjlin1/libsvm) and the `e1071` copy, `preprocessCore` `qnorm.c`, R `RNG.c`/`random.c`, Monaco 2019 and the authors' `giannimonaco/ABIS` files, Newman 2015, Schölkopf 2000. Reference runs: R 4.3.3, `e1071` 1.7-14, `preprocessCore` 1.64.0.

### Stage A — description
The documented ν-SVR dual, ν sweep and zero-clip / sum-to-1 were correct. Divergences from the CIBERSORT script found in the description / pipeline: (1) the signature matrix is standardised **globally** (one mean, sample sd), not per column; (2) the mixture uses the sample sd (n − 1); (3) the selected ν is the one with the lowest RMSE of the **clipped, normalised** weights on the standardised scale, with `which.min` skipping NaN; (4) the script's log detection, quantile normalisation, permutation P-value and absolute mode were not provided at all; (5) genes are sorted by name. Verdict PASS-WITH-NOTES (notes: LM22 caller-supplied by licence; default matrix illustrative; real R returns absent types ≈ 1e-6, planted fractions only to the SMO tolerance).

### Stage B — findings
| # | Defect | Reference value | Fix |
|---|--------|-----------------|-----|
| F-A | Per-column population z-score of `X`, population sd of `y` | R `(X−mean(X))/sd(as.vector(X))`; toy 3×3: ν=0.25, 0.5909 / 0.1096 / 0.2995 (old code: 0.5085 / 0.1796 / 0.3120, ν=0.75) | `Standardize` (sample sd) / `StandardizeMatrix` (global), ExtendedPrecision sums as R |
| F-B | ν chosen / RMSE reported on raw scale and on unclipped weights | R `which.min(rmse)` on clipped, normalised weights, standardised scale | `CibersortCore`; `Rmse` / `Correlation` now CIBERSORT's columns (documented behaviour change) |
| F-C | Custom SMO with a 200·ℓ iteration cap, not LIBSVM | `e1071` coefficients on 1296×17: old solver differs by up to ~1e-3 (path dependent) | `LibSvmNuSvr` (LIBSVM `Solver_NU` port); max coefficient difference to R 0.0 |
| F-D | No CIBERSORT pipeline (anti-log, quantile normalisation, permutation P-value, absolute modes) | R script outputs for 8 configurations | `RunCibersort`, `QuantileNormalize` (R stream: canonical `RDefaultRandom`); P-values equal R |
| F-E | Bundled ABIS resource: two gene names stored as Excel date serials (`43162`, `43161`) | authors' `sigmatrixRNAseq.txt`: `MARCH3`, `MARC2` (1294 names equal, 22,032 values within 5.6e-17) | resource corrected; test ABIS-B6 |
| F-F | ν with all weights ≤ 0 (0/0) could be selected | R `which.min` ignores NaN | NaN-skipping selection |
| F-J | Loader accepted duplicate genes / cell types, empty names, NaN/Infinity, quoted LM22 fields as is | CIBERSORT requires unique names and numeric data; LM22.txt is quoted | strict `LoadSignatureMatrix` |

Numbers (C# vs R): LIBSVM coefficients identical (1296×17, three ν); 12 ABIS mixtures QN off/on worst 2.2e-16; small case 8 configurations ≤ 1.1e-16 with identical P-values; real PBMC TPM (12 samples, 17,487 genes) worst 5.6e-17; planted toy/default/ABIS ≤ 3.6e-15.

### Tests
`ImmuneAnalyzer_CibersortReference_Tests` (new; R-sourced expected values), re-sourced NSVR-M2, `NuParameterChangesSolution`, ABIS-B3/B4, `OncologyMetamorphicTests`; new ABIS-B6 and loader-strictness tests. See `tests/TestSpecs/IMMUNE-NUSVR-001.md` and the Evidence file for commands.

### Verdict
Stage A PASS-WITH-NOTES, Stage B FIXED. Boundary kept: LM22 not bundled (licence); not verified with LM22 itself. LIBSVM (BSD-3) port with notice `Resources/LIBSVM_NOTICE.txt`.

---

## 2026-06-25 — original report (superseded, kept as history)

## Canonical method(s)
`DeconvoluteImmuneCellsNuSvr`, `LoadBundledAbisSignatureMatrix`, `LoadSignatureMatrix`
(supporting private: `SolveNuSvrLinear`, `Standardize`/`StandardizeColumns`, `ClipDeltaForNuBudget`, `ComputeRmse`, `ComputePearsonCorrelation`)

- **Source:** `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs`
- **Bundled resource:** `…/Resources/ABIS_sigmatrixRNAseq.tsv` (embedded; 1296 genes × 17 cell types; CC-BY)
- **Tests:** `tests/Seqeron/Seqeron.Genomics.Tests/ImmuneAnalyzer_ImmuneInfiltration_Tests.cs`

## Authoritative sources (opened this session)
1. **Newman et al. (2015), Nat Methods 12(5):453–457** — CIBERSORT (ν-SVR deconvolution). Nature/PMC full text paywalled/CAPTCHA-blocked this session; methodology confirmed via the CIBERSORT **reference R implementation** and an independent peer-reviewed review (below).
2. **CIBERSORT reference implementation** (`CIBERSORT.R`, CoreAlg) — verbatim algorithm steps (decisive primary-equivalent source). Confirms: z-score standardisation of signature `X` and mixture `y`; `svm(type="nu-regression", kernel="linear", nu=c(0.25,0.5,0.75), scale=F)`; `weights = t(coefs) %*% SV`; `weights[weights<0]<-0; w<-weights/sum(weights)`; best model `which.min(rmses)` with `rmse=sqrt(mean((k-y)^2))`.
3. **Sturm/Finotello-style review** (Springer, *Cancer Immunol Immunother* 2018, 10.1007/s00262-018-2150-z) — "ν-SVR is run with three different ν values (0.25, 0.5, and 0.75) and the solution providing the lowest RMSE … is selected … the coefficients are forced to non-negative values and normalized to sum up to one."
4. **Schölkopf, Smola, Williamson & Bartlett (2000), Neural Computation 12(5):1207–1245** — ν-SVR formulation; ν is an upper bound on the fraction of margin errors and a lower bound on the fraction of support vectors (Theorem 9). Confirms the dual maximised by `SolveNuSvrLinear` and the role of the `Σ(α+α*) ≤ C·ν·ℓ` budget.
5. **Monaco et al. (2019), Cell Reports 26(6):1627–1640.e7 (CC BY 4.0)** — ABIS-Seq signature matrix (Table S5). Confirms 17 cell types, mRNA-abundance-normalised RNA-seq values, and the redistribution-permitting licence (vs LM22, which is non-redistributable and therefore caller-supplied).

## Stage A — Description

**Formula / pipeline check.** The documented algorithm matches CIBERSORT exactly, step for step, against the reference R `CoreAlg`:
- z-score standardise mixture and each signature column → `Standardize` / `StandardizeColumns` (population SD, zero-SD → zero vector). ✔
- linear ν-SVR per ν ∈ {0.25, 0.5, 0.75}, C = 1 → `SolveNuSvrLinear` over `CibersortNuValues`, `NuSvrCost=1`. ✔
- recover primal weights `w = Σ βᵢ xᵢ` (= `coefs · SV`). ✔
- select ν with lowest reconstruction RMSE on the standardised scale (`which.min(rmses)`). ✔
- zero-clip negatives, normalise remaining to sum 1 → cell fractions. ✔

**ν-SVR dual.** `SolveNuSvrLinear` maximises `−½ Σβᵢβⱼ⟨xᵢ,xⱼ⟩ + Σ yᵢβᵢ` s.t. `Σβᵢ=0`, `Σ|βᵢ| ≤ C·ν·ℓ`, `|βᵢ| ≤ C`, via an SMO-style maximum-violating-pair coordinate ascent that preserves `Σβ=0` and enforces the ν budget — this is the Schölkopf (2000) ν-SVR dual (Smola–Schölkopf tutorial eqs 60–62). ✔

**Edge-case semantics (sourced / defined).** No-overlap / empty matrix → empty-or-zero fractions, sentinel `BestNu=0` (no fit). All-zero mixture → zero weights (zero-SD branch), fractions all 0. Partial overlap → regression restricted to overlapping genes, fractions renormalised. ν genuinely changes the fit (tube width). All defined and consistent with the linear-mixture model.

**LM22 boundary (documented, acceptable).** LM22 (Stanford, no-redistribution) is **not** bundled; callers supply it via `LoadSignatureMatrix`. Exact-CIBERSORT/LM22 parity is **not** claimed. The bundled matrix is **ABIS-Seq** (Monaco 2019, CC-BY). Per the completion criteria this is an acceptable documented boundary (not LIMITED), because the ν-SVR engine itself is verified against sklearn and planted truth below.

**Independent cross-check (numbers).** See Stage B — sklearn `NuSVR(kernel='linear', C=1)` on the same z-standardised problems reproduces the C# normalised fractions to < 1e-5.

Stage A verdict: **PASS** — description matches the CIBERSORT reference implementation and the Schölkopf ν-SVR formulation; ABIS provenance/licence is correct.

## Stage B — Implementation

**Code path reviewed:** `ImmuneAnalyzer.cs:650–765` (`DeconvoluteImmuneCellsNuSvr`), `788–894` (loaders), `979–1042` (standardisation), `1070–1250` (`SolveNuSvrLinear` + ν-budget clip). The code realises the validated pipeline faithfully (z-score → per-ν linear ν-SVR → primal weights → RMSE selection → zero-clip + sum-to-1).

**Independent cross-check vs scikit-learn 1.6.1 `NuSVR` (libsvm), identical z-standardised linear pipeline, C=1:**

| Case | matrix | planted | C# fractions | sklearn fractions | max |Δ| C#–sklearn |
|------|--------|---------|--------------|-------------------|-----|
| Disjoint 3×3 | TypeA/B/C, 3 markers each | 0.50 / 0.20 / 0.30 | A=0.508464, B=0.179557, C=0.311979 | A=0.508464, B=0.179557, C=0.311979 | **< 1e-6** |
| ABIS-Seq (bundled) | 1296×17 | NK 0.60 / Mono-C 0.40 | NK=0.650132, Mono-C=0.349868 | NK=0.650132, Mono-C=0.349868 | **< 1e-6** |
| Default 22-type | 5 markers × 22 | CD8 0.60 / B 0.30 / Mono 0.10 | 0.597095 / 0.298895 / 0.104010 | (sklearn overflow on this rank-deficient toy matrix — see note) | planted-truth oracle |

Both well below the code's claimed **2e-3** vs sklearn. Planted-truth recovery: disjoint within 0.012, default-22 within 0.005, ABIS NK within 0.05 (matches `AbisRecoveryTolerance=0.06`) — all within the documented tolerances.

**Note on the default-22 matrix.** sklearn's libsvm `NuSVR` overflows the *primal weights* on the deliberately tiny, rank-deficient 5-marker × 22-type toy matrix (22 columns, 85 collinear gene rows) before normalisation; it is not a stable cross-check there. This is a sklearn-side numerical artifact of a degenerate toy matrix, **not** a C# defect — the C# engine recovers the planted truth cleanly on that matrix and matches sklearn exactly on the well-conditioned disjoint and ABIS problems. The decisive sklearn-vs-C# comparisons are the disjoint 3×3 and the full bundled ABIS matrix, both exact to 6 decimals.

**ABIS loader integrity (verified against the embedded TSV):** 1296 data rows × (1 gene + 17 cell-type) columns; the 17 cell-type names match Table S5; spot values exact: `S1PR3/Monocytes C=45.720735005602499`, `CD8A/T CD8 Memory=1060.1507652944399`, `MS4A1/B Naive=3220.5650656491198`, `S1PR3/mDCs=3.9962058331855701`. Provenance/licence header present (PMC6367568 mmc6.xlsx; CC BY 4.0).

**ν-effect verified (engine):** single-ν sweeps on the disjoint problem give TypeA = 0.7374 (ν=0.25) vs 0.5085 (ν=0.75) — ν is genuinely wired through `SolveNuSvrLinear`.

**Edge cases in code (traced + now tested):** empty matrix → empty result, `BestNu=0`; all-zero mixture → all-zero fractions (no NaN, zero-SD branch); partial overlap → overlap=3, Σ=1; no-overlap → zeros; null profile → `ArgumentNullException`; determinism confirmed.

**Test quality audit.** Existing fixture is evidence-based, not green-washing: NSVR-M2 asserts the **sklearn/libsvm reference** numbers (would fail for any non-ν-SVR solver); NSVR-M1 / ABIS-B3 / ABIS-B4 assert **planted-truth** recovery; loader tests assert exact ABIS values + format rejection. Hard gate applied — I added 4 tests to close Stage-A edge-case gaps the prompt requires:
- `…_AllZeroMixture_ReturnsZeroFractions` (NSVR-S7)
- `…_EmptySignatureMatrix_ReturnsEmptyResult` (NSVR-S8)
- `…_PartialGeneOverlap_RestrictsToOverlapAndNormalizes` (NSVR-S9)
- `…_NuParameterChangesSolution` (NSVR-S10, with sklearn-/engine-traced expected values)

Expected values trace to sklearn / planted truth / the published ABIS table — no code echoes.

**Tests run:** `ImmuneAnalyzer_ImmuneInfiltration_Tests` 65/65 passed; full unfiltered `dotnet test Seqeron.sln -c Debug` → Failed: 0 (Seqeron.Genomics.Tests 18760 passed; all projects green); 0 warnings on the changed file.

Stage B verdict: **PASS** — code matches the validated CIBERSORT ν-SVR pipeline; sklearn agreement < 1e-6 (≪ 2e-3); planted truth recovered within documented tolerances; ABIS bundle integrity confirmed.

## Verdict & follow-ups
- **State: ✅ CLEAN.** No defect. The ν-SVR engine is independently verified vs scikit-learn `NuSVR` (< 1e-6) and planted truth; the bundled ABIS-Seq matrix is byte-faithful to the published CC-BY source. The "LM22 caller-supplied, no exact-CIBERSORT/LM22 parity" boundary is correctly documented and is an acceptable boundary (not LIMITED).
- No FINDINGS_REGISTER entry (no defect).
