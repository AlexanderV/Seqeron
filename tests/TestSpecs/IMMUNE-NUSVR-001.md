# Test Specification: IMMUNE-NUSVR-001

**Test Unit ID:** IMMUNE-NUSVR-001
**Area:** Oncology
**Algorithm:** CIBERSORT ν-SVR Immune Deconvolution — core algorithm (`DeconvoluteImmuneCellsNuSvr`), pipeline (`RunCibersort`), LIBSVM ν-SVR port, bundled ABIS-Seq signature matrix
**Status:** ☑ Validated — B26 full review 2026-12-23: Stage A PASS-WITH-NOTES (the previous description claimed agreement with scikit-learn for a pipeline that is not CIBERSORT's) / Stage B FIXED (solver, standardisation, ν selection and pipeline replaced; now equal to R `e1071` / `preprocessCore`)
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

| # | Source |
|---|--------|
| 1 | Newman AM et al. (2015) "Robust enumeration of cell subsets…", Nat Methods 12(5):453–457, doi:10.1038/nmeth.3337 — CIBERSORT (ν-SVR, ν ∈ {0.25, 0.5, 0.75}, lowest RMSE, permutation P-value, quantile normalisation). |
| 2 | CIBERSORT R script v1.04 (Stanford; read only, not copied) — `CIBERSORT()`, `CoreAlg()`, `doPerm()`: global signature standardisation (`(X−mean(X))/sd(X)`), per-sample `(y−mean(y))/sd(y)`, `svm(type="nu-regression", kernel="linear", nu, scale=FALSE)`, `q = t(coefs)%*%SV`, clip, normalise, `which.min(rmse)`, `max<50 ⇒ 2^Y`, quantile normalisation, `p = 1 − which.min(abs(null − r))/length(null)`, absolute modes. |
| 3 | LIBSVM (Chang & Lin, ACM TIST 2011; github.com/cjlin1/libsvm `svm.cpp`: `Solver_NU`, `solve_nu_svr`) — the solver behind R `e1071`; BSD-3-Clause, notice shipped (`Resources/LIBSVM_NOTICE.txt`). |
| 4 | Schölkopf B, Smola A, Williamson R, Bartlett P (2000) Neural Comput 12(5):1207–1245; Smola & Schölkopf (2004) eqs 60–62 — ν-SVR dual. |
| 5 | Bolstad et al. (2003) Bioinformatics 19:185; `preprocessCore` `qnorm.c` — quantile normalisation and its tie rule. R `RNG.c` / `random.c` — Mersenne-Twister, `set.seed`, `sample()` rejection sampling. |
| 6 | Monaco G et al. (2019) Cell Reports 26(6):1627–1640.e7, doi:10.1016/j.celrep.2019.01.041 (CC BY 4.0) — ABIS-Seq matrix (Table S5; 1296 genes × 17 cell types); the authors' `giannimonaco/ABIS` `sigmatrixRNAseq.txt` and `TPMPBMC.txt`. |
| 7 | Reference runs: R 4.3.3, `e1071` 1.7-14, `preprocessCore` 1.64.0 (`tools/review/oracles/B26/cibersort_oracle.R`, `cibersort_toy_oracle.R`, `libsvm_small_oracle.R`). Numbers: `docs/Evidence/IMMUNE-NUSVR-001-Evidence.md`. |

## 2. Canonical Method(s)

`DeconvoluteImmuneCellsNuSvr`, `RunCibersort`, `LoadBundledAbisSignatureMatrix`, `LoadSignatureMatrix` (and the internal `LibSvmNuSvr.Fit`, the canonical `Infrastructure/RDefaultRandom`, `QuantileNormalize`, `Standardize`, `StandardizeMatrix`)

- **Source files:** `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs`, `LibSvmNuSvr.cs`
- **Bundled resources:** `Resources/ABIS_sigmatrixRNAseq.tsv` (embedded; CC BY 4.0), `Resources/LIBSVM_NOTICE.txt` (packed)
- **Test fixtures:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/ImmuneAnalyzer_CibersortReference_Tests.cs` (reference tests), `ImmuneAnalyzer_ImmuneInfiltration_Tests.cs` (NSVR-*, ABIS-*), `ImmuneAnalyzer_NumericKernels_Tests.cs`; Fuzzing/Properties/Metamorphic/Algebraic/Combinatorial/Mutation classes for Oncology.

## 3. Contract / Invariants

- R (range): fractions ≥ 0 and (when any positive weight) Σ = 1; zero-clip + renormalise.
- D (deterministic): identical inputs (and seed) → identical fractions, ν and P-values.
- INV-A: the coefficients of `LibSvmNuSvr.Fit` equal R `e1071::svm` (and satisfy `Σcoef = 0`, `abs(coef) ≤ C`, `Σ abs(coef) ≤ Cνℓ`).
- INV-B: `RunCibersort` equals the CIBERSORT R script (fractions, P-value, correlation, RMSE, ν) for QN on/off, permutations, absolute modes, anti-log on/off.
- INV-C: `DeconvoluteImmuneCellsNuSvr` equals R `CoreAlg` (planted toy / default / ABIS cases).
- INV-D: ν is selected from the supplied list by lowest standardised-scale RMSE with `which.min` semantics (first minimum, NaN skipped; a degenerate ν is never chosen over a valid one).
- INV-E: the result does not depend on the enumeration order of the gene dictionaries or of the samples.
- No-overlap / empty matrix → zero fractions, sentinel `BestNu = 0`; constant mixture / constant matrix → zero fractions, `BestNu` = first ν, correlation = RMSE = 0 (the R script stops with an error).
- Non-finite expression → `ArgumentException`; invalid ν → `ArgumentOutOfRangeException`; `permutations < 0` → `ArgumentOutOfRangeException`.
- `LoadSignatureMatrix` rejects empty input, header without cell types, ragged rows, non-numeric and non-finite values, duplicate gene / cell-type names, empty names; strips double quotes.
- ABIS bundle: 1296 genes × 17 cell types; exact reference values; gene names `MARCH3` / `MARC2` (not the Excel serials 43162 / 43161).
- Strict `LimitationPolicy` (`ONCO-IMMUNE-001`) throws `SeqeronLimitationException`; Moderate allows.

## 4. Cross-check / Differential Oracle

- **Reference:** R 4.3.3 `e1071::svm` (LIBSVM), `preprocessCore::normalize.quantiles`, `set.seed`/`sample`, applied by re-expressing the CIBERSORT script steps (no Stanford code in the repository).
- **Comparison numbers (B26 review):**
  - LIBSVM port vs `e1071` on the 1296×17 ABIS problem (ν 0.25/0.5/0.75): max |Δ coefficient| = 0.0 (identical).
  - `RunCibersort` vs the R pipeline on 12 ABIS mixtures (QN off/on): worst |Δ fraction| 2.2e-16, same ν.
  - Real data: 12 PBMC TPM samples (17,487 genes; values rounded to 1/1024), QN on: worst |Δ fraction| 5.6e-17, |Δ correlation| ≤ 3.2e-15, same ν (evidence only; the data are not committed).
  - Small case (60 genes × 6 types × 5 samples), 8 configurations incl. 200 permutations: fractions ≤ 1.1e-16, P-values identical.
  - Planted toy / default / ABIS cases: C# = R to ≤ 3.6e-15 (R itself returns absent types ≈ 1e-6 and 0.5909/0.1096/0.2995 for the 0.5/0.2/0.3 toy).
- **Tolerances in tests:** 1e-9 fractions vs R (planted cases), 1e-10 (small-case configurations), 1e-12 P-values, 1e-12 solver coefficients; recovery of planted truth stated with R's own deviations (default matrix 0.025; ABIS absent types ≤ 1e-5, as R).

## 5. Validation Checklist

- [x] Stage A: CIBERSORT script, LIBSVM, preprocessCore and R RNG sources read; the description (dual, ν sweep, RMSE selection) was correct but the claimed pipeline equality with scikit-learn was false for CIBERSORT (per-column standardisation, custom SMO) — description rewritten.
- [x] Stage B: implementation replaced by a LIBSVM port + CIBERSORT standardisation / selection / pipeline; verified against R as above.
- [x] ABIS loader integrity and gene-name correction verified against the authors' file (1294 names equal, two corrected; all 22,032 values within 5.6e-17).
- [x] Targeted test tier (see report) green; full-tree status is the lead's.
- [ ] Flip `☐ → ☑` in `ALGORITHMS_CHECKLIST_V2.md` and `docs/checklists/*.md` — lead's files (not edited by B26).

## 6. Notes / Boundaries

- **LM22 not bundled** (Stanford no-redistribution): the caller supplies it via `LoadSignatureMatrix`. The *algorithm* is identical to the CIBERSORT script and verified with ABIS, real PBMC data and synthetic matrices; no run with LM22 itself was possible under its licence.
- `DefaultSignatureMatrix` (used when `signatureMatrix == null`) is an illustrative toy (22 LM22 cell-type names × 5 hand-assigned markers), not LM22.
- Reported `Rmse` / `Correlation` are CIBERSORT's standardised-scale columns (behaviour change 2026-12-23; before: raw scale). `NaN` P-value without permutations (the script prints 9999).
- Real R reproduces planted fractions only to the SMO tolerance (≈ 1e-3 for the 3-type toy: 0.5909 vs 0.5); absent cell types come out at ≈ 1e-6, not exactly 0.
- R's `read.table` decimal parsing differs by one ulp from correct rounding for some inputs and SMO stops at a tolerance, so reference inputs in the tests are exactly representable (multiples of 2⁻¹⁰) or generated by an exact integer LCG.
