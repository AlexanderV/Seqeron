# Evidence Artifact: IMMUNE-NUSVR-001

**Test Unit ID:** IMMUNE-NUSVR-001
**Algorithm:** CIBERSORT ν-SVR immune deconvolution (+ bundled ABIS-Seq signature matrix)
**Date Collected:** 2026-12-23 (B26 full review; supersedes the sections on ν-SVR / ABIS of `ONCO-IMMUNE-001-Evidence.md`, 2026-06-25)

This file is the evidence record of the unit. The earlier evidence (sources 7–10 and datasets 4–6 of `ONCO-IMMUNE-001-Evidence.md`) described
a *CIBERSORT-style* ν-SVR with a custom solver and a per-column standardisation that was cross-checked against scikit-learn on a problem
that CIBERSORT itself does not solve. The review of 2026-12-23 compared the implementation with the **real CIBERSORT pipeline** (R `e1071` =
LIBSVM, `preprocessCore`, base-R random numbers) and replaced the solver and the pre-processing. All numbers below are from R, not from
the previous C# code.

---

## Online Sources (opened for this review)

### 1. CIBERSORT R script v1.04 (Newman 2015) — the algorithm of record

**What was read:** the script `CIBERSORT.R` v1.04 (last updated 10-24-2016, Aaron M. Newman, Stanford University) as redistributed in the
open-source R packages **IOBR** (github.com/IOBR/IOBR) and **CIBERSORT** (github.com/Moonerss/CIBERSORT). The script is under the Stanford
non-commercial licence (https://cibersortx.stanford.edu/CIBERSORT_License.txt); it was read in a scratch directory only and **nothing of it is in
the repository** — `tools/review/oracles/B26/cibersort_oracle.R` is an independent re-expression of the algorithm steps below.
**Authority rank:** 1 (the reference implementation of the published method).

**Extracted facts (decisive for the implementation):**

1. Both inputs are sorted by gene name; `if (max(Y) < 50) Y <- 2^Y`; optional quantile normalisation of the mixture samples
   (`preprocessCore::normalize.quantiles`); `Ymedian <- max(median(Y), 1)` is taken after QN and before the gene intersection; genes are
   intersected.
2. **Signature standardisation is global:** `X <- (X - mean(X)) / sd(as.vector(X))` — one mean and one *sample* standard deviation (n − 1) for the whole
   matrix, not per column. Each mixture: `y <- (y - mean(y)) / sd(y)`.
3. `CoreAlg`: for ν ∈ {0.25, 0.5, 0.75} `e1071::svm(X, y, type = "nu-regression", kernel = "linear", nu = ν, scale = FALSE)` (cost 1, tolerance 0.001,
   shrinking on); `q = t(coefs) %*% SV`; `q[q < 0] = 0`; `w = q / sum(q)`; `rmse = sqrt(mean((X %*% w − y)^2))`, `cor(X %*% w, y)`;
   the best model is `which.min(rmse)` — **`which.min` ignores NaN**, so a ν whose weights are all ≤ 0 (0/0 = NaN) is never selected while another ν is valid.
4. P-value (`doPerm`): `perm` null mixtures made of `nrow(X)` values drawn **without replacement** (`sample()`) from all values of the normalised, gene-intersected mixture
   matrix (column-major), each standardised and run through `CoreAlg`; `p = 1 − which.min(abs(sort(nulldist) − r)) / length(nulldist)`; 9999 without permutations.
5. Absolute mode: `sig.score` multiplies the fractions by `median(y_raw) / Ymedian`; `no.sumto1` reports `q` unnormalised; absolute score = sum.

### 2. LIBSVM `svm.cpp` (Chang & Lin) and the `e1071` copy

**URLs:** github.com/cjlin1/libsvm (`svm.cpp`: `Solver`, `Solver_NU`, `SVR_Q`, `solve_nu_svr`); the `e1071` (CRAN) `src/svm.cpp` was compared with it — identical solver.
**Licence:** 3-clause BSD ("Copyright (c) 2000-2023 Chih-Chung Chang and Chih-Jen Lin"). `LibSvmNuSvr.cs` is a port; the licence text is shipped as
`Resources/LIBSVM_NOTICE.txt` (packed with the library).
**Facts used:** the ν-SVR is solved as a 2ℓ-variable dual with Solver_NU (same-sign pair working-set selection, shrinking, gradient reconstruction, Qfloat = float32 kernel
rows, stop at `max(Gmaxp + Gmaxp2, Gmaxn + Gmaxn2) < eps`, eps = 0.001, `max_iter = max(10^7, 100 ℓ)`). A solver that merely maximises the same dual to a different tolerance does
**not** reproduce CIBERSORT: the SMO stops at its tolerance, so the answer depends on the path (see "Reference comparison" below).

### 3. preprocessCore `qnorm.c` (Bolstad)

**URL:** github.com/bmbolstad/preprocessCore (`src/qnorm.c`, `R/normalize.quantiles.R`; LGPL ≥ 2; only read). **Facts:** target distribution = mean of the sorted columns (the threaded
build used by R on Linux sums each order statistic in an 80-bit `long double`, converts to double and divides by the number of columns); a value of average rank r takes `target[⌊r⌋−1]`, or the mean of `target[⌊r⌋−1]` and `target[⌊r⌋]`
when `r − ⌊r⌋ > 0.4` (ties). Bolstad BM, Irizarry RA, Åstrand M, Speed TP (2003) Bioinformatics 19:185–193.

### 4. R random number generation

R `src/main/RNG.c`, `random.c` (Mersenne-Twister, `set.seed` scrambling, `R_unif_index` rejection sampling since R 3.6, `sample()` without replacement): ported in the canonical `Infrastructure/RDefaultRandom.cs` (B15; `ImmuneAnalyzer` calls it, B26 removed its own copy `RCompatibleRandom`)
and verified against `set.seed(s); sample(n, k)` of R 4.3.3 for seven (seed, n, k) combinations including seed −5 and 2147483647.

### 5. Monaco et al. (2019) — ABIS-Seq matrix and the authors' own file

**URLs:** https://doi.org/10.1016/j.celrep.2019.01.041 (Cell Reports 26:1627, CC BY 4.0, PMC6367568); the authors' repository github.com/giannimonaco/ABIS (`data/sigmatrixRNAseq.txt`, `TPMPBMC.txt`).
**Finding:** the supplementary spreadsheet (`mmc6.xlsx`, Table S5) that the bundled matrix was extracted from has two gene names that Excel had converted into date serials (`43161`, `43162`);
the authors' own matrix names them `MARC2` and `MARCH3`; the other 1294 gene names and all 1296 × 17 values agree (largest absolute difference 5.6e-17). The bundled resource is corrected accordingly.

### 6. Primary literature

Newman AM et al. (2015) Nature Methods 12:453–457 (Methods: ν-SVR, ν ∈ {0.25, 0.5, 0.75}, lowest RMSE, permutation P-value, QN); Schölkopf B, Smola AJ, Williamson RC, Bartlett PL (2000) Neural Computation
12:1207–1245 (ν-SVR dual); Chang C-C, Lin C-J (2011) ACM TIST 2(3):27 (LIBSVM); Smola & Schölkopf (2004) Statistics and Computing 14:199–222 (eqs 60–62).

---

## Reference comparison (R 4.3.3, e1071 1.7-14, preprocessCore 1.64.0; C# Debug build)

| Check | Inputs | Result |
|-------|--------|--------|
| LIBSVM port vs `e1071::svm` coefficients | 1296 × 17 ABIS problem, ν = 0.25 / 0.5 / 0.75 (266 531 / 80 756 / 51 349 SMO iterations) | max \|Δ coef\| = 0.0 (identical to the last bit) |
| Same, small 14 × 3 problem incl. `shrinking = FALSE` | `libsvm_small_oracle.R` | coefficients and ρ within 1e-12 (unit tests) |
| Standardisation | `(X − mean(X)) / sd(as.vector(X))` on 1296 × 17 | 0 of 22 032 elements differ from R (R's `mean`/`sd` use long double → `StatisticsHelper.ExtendedPrecision*`) |
| Quantile normalisation | 12 mixtures × 1296 genes | within 2.2e-16 of `normalize.quantiles`; ties rule verified on three tied matrices |
| R `sample()` stream | seven (seed, n, k) configurations + consecutive draws | identical |
| Full pipeline, 12 ABIS mixtures (rounded to 1/1024), QN off / on, permutations 0 | `cibersort_oracle.R` vs `RunCibersort` | worst \|Δ fraction\| 1.1e-16 / 2.2e-16; same ν for every sample; \|Δ correlation\| ≤ 6e-15 |
| Permutation P-values | small case (60 genes × 6 cell types × 5 samples), 200 permutations, `set.seed(2024)`, QN | P-values identical to R (P1/P2 0, N1 0.47, N2 0.10, N3 0.15); null distribution within 2.8e-16 |
| Absolute modes, anti-log, no anti-log, log-scale inputs | same small case, 8 configurations | all fractions within 1.1e-16 of R, all P-values equal |
| **Real data**: 12 PBMC TPM samples (authors' `TPMPBMC.txt`, 17 487 genes, rounded to 1/1024) vs bundled ABIS, QN on | `RunCibersort` vs R | worst \|Δ fraction\| 5.6e-17, identical ν, \|Δ correlation\| ≤ 3.2e-15 |

Why inputs are rounded to multiples of 2⁻¹⁰: R's `read.table` parses decimals with `R_strtod` (long-double scaling), which differs from a correctly rounded parse by one ulp for some decimals
(e.g. `23.67039113029149`); because SMO stops at a tolerance (1e-3), the answer depends on the whole path, so a one-ulp change of an input can move the fractions by an amount of the order of that tolerance (the exact effect was not quantified; the inputs were rounded instead). With exactly representable inputs C# and R follow the same path.

### What the real CIBERSORT does on planted mixtures (so tests do not over-claim)

| Case (CoreAlg, ν ∈ {0.25, 0.5, 0.75}) | R e1071 result |
|---|---|
| 9-gene 3-type toy matrix, planted 0.5 / 0.2 / 0.3 | ν = 0.25; 0.5909 / 0.1096 / 0.2995 (r 0.9853, RMSE 0.4898) — *not* 0.5 / 0.2 / 0.3 |
| Same, ν = 0.75 only | 0.50007 / 0.19998 / 0.29995 |
| 85-gene 22-type default (illustrative) matrix, CD8 0.6 / B naive 0.3 / Mono 0.1 | 0.60001 / 0.29999 / 0.09998, ν = 0.5; absent types ≤ 1.2e-5 |
| Bundled ABIS, NK 0.6 / Monocytes C 0.4 | 0.59999 / 0.39999, ν = 0.5; absent types ≤ 2.9e-6, r = 0.99999999999 |
| Bundled ABIS, Monocytes C 1.0 | 0.99998745; absent types ≤ 3.0e-6 |

The previous implementation's "cross-implementation reference" (scikit-learn, per-column standardisation: 0.508497 / 0.179491 / 0.312012, ν = 0.75) is **not** what CIBERSORT computes for the toy matrix.

---

## Derived expected values used by the tests

All in `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/ImmuneAnalyzer_CibersortReference_Tests.cs` (generated inputs: 31-bit LCG, exact arithmetic) and
`ImmuneAnalyzer_NumericKernels_Tests.cs` (`scale()` of R: `scale(c(1,2,3)) = −1, 0, 1`; global `StandardizeMatrix`). Commands (all deterministic):

```
python3 tools/review/oracles/B26/cibersort_small_case.py OUT                       # sig.tsv mix.tsv mixlog.tsv mix4.tsv
LC_ALL=C Rscript tools/review/oracles/B26/cibersort_oracle.R OUT/sig.tsv OUT/mix.tsv ref.tsv 200 2024 1 none    # QN, 200 permutations, set.seed(2024)
LC_ALL=C Rscript tools/review/oracles/B26/cibersort_oracle.R OUT/sig.tsv OUT/mix.tsv ref.tsv 100 7 0 none      # no QN, 100 permutations, seed 7
LC_ALL=C Rscript tools/review/oracles/B26/cibersort_oracle.R OUT/sig.tsv OUT/mix.tsv ref.tsv 0 1 1 sig.score   # absolute modes: sig.score | no.sumto1
LC_ALL=C Rscript tools/review/oracles/B26/cibersort_oracle.R OUT/sig.tsv OUT/mix4.tsv ref.tsv 100 5 1 none     # max >= 50: no anti-log
LC_ALL=C Rscript tools/review/oracles/B26/cibersort_oracle.R OUT/sig.tsv OUT/mix.tsv ref.tsv 0 1 1 none 0      # anti-log off
python3 tools/review/oracles/B26/dump_default_matrix.py ImmuneAnalyzer.cs default_sig.tsv
LC_ALL=C Rscript tools/review/oracles/B26/cibersort_toy_oracle.R default_sig.tsv ref_toy.tsv ABIS_sigmatrixRNAseq.tsv
LC_ALL=C Rscript tools/review/oracles/B26/libsvm_small_oracle.R
python3 tools/review/oracles/B26/cibersort_mixtures.py ABIS.tsv mixtures.tsv     # 12 rounded ABIS mixtures used for the full-size comparison
```

## Documented corner cases and decisions

- **Constant / zero-variance mixture or matrix:** R divides by sd = 0 (NaN, the script stops); the library returns zero fractions, `BestNu` = first ν, correlation/RMSE 0.
- **All ν degenerate** (all weights ≤ 0): zero fractions (the R script errors); a degenerate ν is never chosen over a valid one (`which.min` semantics).
- **`Rmse` / `Correlation` of `DeconvoluteImmuneCellsNuSvr`** are CIBERSORT's output columns, on the standardised scale (behaviour change: the previous implementation reported them on the raw scale).
- **LM22 is not bundled** (Stanford licence forbids redistribution; `LoadSignatureMatrix` loads a caller-supplied file, quoted fields as in `LM22.txt`). The bundled ABIS-Seq matrix is a different signature matrix; parity with CIBERSORT *run on LM22* is therefore the
  caller's to establish — the *algorithm* is identical to the script, verified above.
- **Licence of the code:** LIBSVM (BSD-3) ported with notice; CIBERSORT.R and preprocessCore (LGPL) and R sources were read only, not copied.

## Recommendations for test coverage

1. **MUST** LIBSVM port equals `e1071` coefficients/ρ on small problems (both shrinking modes) and satisfies the ν-SVR dual constraints.
2. **MUST** `RunCibersort` equals R for QN on/off, permutations, absolute modes, anti-log, ν list.
3. **MUST** `DeconvoluteImmuneCellsNuSvr` equals R CoreAlg on toy / default / ABIS planted mixtures; recovery bounds quoted from R.
4. **MUST** `RDefaultRandom` (R `set.seed` + `sample`), `QuantileNormalize`, `Standardize`, `StandardizeMatrix` equal R.
5. **MUST** loader strictness (duplicate genes/cell types, non-finite values, quoted fields) and the ABIS gene-name correction.
6. **SHOULD** input validation, degenerate inputs, LimitationPolicy (ONCO-IMMUNE-001, Strict throws, Moderate allows), order invariance of the gene dictionaries.

## Change History

- **2026-12-23 (B26):** Replaced the custom SMO solver by a port of LIBSVM `Solver_NU`/`solve_nu_svr`; switched to CIBERSORT's global signature standardisation and sample sd; ν selection by `which.min` on the clipped, normalised weights;
  added `RunCibersort` (anti-log, quantile normalisation, permutation P-value with R's random stream, absolute modes); hardened `LoadSignatureMatrix`; corrected two corrupted gene names of the bundled ABIS matrix; added LIBSVM notice.
