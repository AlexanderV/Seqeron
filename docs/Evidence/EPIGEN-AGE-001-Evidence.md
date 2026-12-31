# Evidence Artifact: EPIGEN-AGE-001

**Test Unit ID:** EPIGEN-AGE-001
**Algorithm:** Epigenetic Age Estimation (Horvath DNA methylation clock)
**Date Collected:** 2026-06-13

---

## Online Sources

### Horvath S (2013) — DNA methylation age of human tissues and cell types (primary paper)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC4015143/
**Accessed:** 2026-06-13 (fetched via WebFetch; original NCBI PMC URL https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4015143/ 301-redirected to pmc.ncbi.nlm.nih.gov, then fetched)
**Authority rank:** 1 (peer-reviewed paper, Genome Biology)

**Key Extracted Points:**

1. **Clock size:** The multi-tissue age predictor uses **353 CpGs** automatically selected by elastic-net regression (193 positively correlated, 160 negatively correlated with age). Extracted from the fetched Methods/Results text.
2. **Penalized regression:** A *transformed* version of chronological age is regressed on the CpGs using elastic net (alpha = 0.5, lambda = 0.0226). The predictor is therefore a linear combination of CpG methylation values plus an intercept, in transformed-age units.
3. **Calibration shape:** The paper states the calibration curve shows "a logarithmic dependence until adulthood that slows to a linear dependence later in life" — i.e. a piecewise log/linear transform with a break at adult age. The explicit formula for transform F and its inverse is in Additional file 2 (not reproduced in the main HTML), so the exact two-branch formula was taken from reference implementations below.

### Horvath 2013 reference R implementation (aldringsvitenskap/epigeneticclock)

**URL:** https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/horvath2013.R
**Accessed:** 2026-06-13 (fetched verbatim via `curl -sL` and via WebFetch)
**Authority rank:** 3 (reference implementation of the Horvath 2013 method)

**Key Extracted Points (verbatim R code):**

1. **adult.age constant = 20** (default parameter of both transform functions).
2. **Forward transform `trafo`:**
   ```r
   trafo = function(x, adult.age = 20) {
     x = (x + 1) / (1 + adult.age)
     y = ifelse(x <= 1, log(x), x - 1)
     y
   }
   ```
3. **Inverse transform `anti.trafo`:**
   ```r
   anti.trafo = function(x, adult.age = 20) {
     ifelse(x < 0, (1 + adult.age) * exp(x) - 1, (1 + adult.age) * x + adult.age)
   }
   ```
   i.e. DNAm age = `(1+20)·exp(x) − 1` when `x < 0`, else `(1+20)·x + 20`.

### Horvath 2013 reference R implementation — age computation (StepwiseAnalysis.R)

**URL:** https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/StepwiseAnalysis.R
**Accessed:** 2026-06-13 (fetched via WebFetch)
**Authority rank:** 3 (reference implementation)

**Key Extracted Points:**

1. **Predicted age formula (verbatim):**
   ```r
   predictedAge = as.numeric(anti.trafo(
     datClock$CoefficientTraining[1] + as.matrix(datMethClock) %*% as.numeric(datClock$CoefficientTraining[-1])))
   ```
   The **intercept** is `CoefficientTraining[1]`; the **per-CpG coefficients** are `CoefficientTraining[-1]`; the linear predictor `intercept + Σ coef_i · β_i` is passed to `anti.trafo` to yield DNAm age in years.

### Horvath 2013 Additional file 3 — the 353-CpG coefficient table (PRIMARY supplement)

**URL:** https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2013-14-10-r115/MediaObjects/13059_2013_3156_MOESM3_ESM.csv
**Accessed:** 2026-06-22 (fetched via WebFetch and downloaded via `curl -sL`)
**Authority rank:** 1 (official supplement of the peer-reviewed paper, Genome Biology 14:R115)

**Key Extracted Points:**

1. **Columns:** `CpGmarker, CoefficientTraining, CoefficientTrainingShrunk, varByCpG, ...` (23 columns). The age-relating weights are in `CoefficientTraining`; the file header states "These coefficient values relate CpGs to a transformed version of age".
2. **Intercept:** the `(Intercept)` row has `CoefficientTraining = 0.695507258`.
3. **353 CpG rows:** rows 5..357 of the CSV are the 353 probe coefficients (e.g. cg00075967 = 0.12933661, cg00374717 = 0.005017857, cg00864867 = 1.59976405, cg09809672 (EDARADD) = -0.391318905, last row cg27544190 = -0.869124446).
4. **Note (memory-trap probe):** cg22454769 is **not** in the multi-tissue 353-CpG table — confirmed absent in the retrieved CSV. (Recorded because the task warned not to trust that probe from memory.)

### Cross-verification source — aldringsvitenskap/epigeneticclock AdditionalFile3.csv (GitHub mirror)

**URL:** https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/AdditionalFile3.csv
**Accessed:** 2026-06-22 (fetched via WebFetch and `curl -sL`)
**Authority rank:** 3 (faithful mirror of the supplement bundled with a reference R implementation)

**Key Extracted Points:**

1. Same header columns and same `(Intercept) = 0.695507258`.
2. A complete field-by-field diff of all 353 `(CpGmarker, CoefficientTraining)` pairs against the Springer supplement showed **zero differences** — the two independent sources are byte-identical. This is the cross-check that authorised embedding the table.

### Second independent reference implementation (meffonym, perishky/meffonym)

**URL:** https://github.com/perishky/meffonym (searched + fetched R/horvath.r)
**Accessed:** 2026-06-13 (WebSearch + WebFetch)
**Authority rank:** 3 (reference implementation, Bioconductor-style R package)

**Key Extracted Points:**

1. Confirms the Horvath DNAmAge model applies an `anti.trafo` inverse log-transform (default behaviour of `meffonym.score()` for the Horvath model) to the linear model estimate to convert child/young ages, matching the two-branch transform above. Corroborates source #2/#3.

### B15 review sources (2026-10-24, all opened and executed)

| # | Source | Used for |
|---|--------|----------|
| 7 | Horvath 2018 SD5 csv (`cdn.aging-us.com/article/101508/supplementary/SD5/0/…SD5.csv`) | 391-CpG table + intercept −0.447119319; field-by-field compare with the C# table: 0 differences |
| 8 | Levine 2018 SD2 csv, Supplement 1 PDF (`…/SD1/0/…SD1.pdf`, formulas, Table S1), PMC5940111 (Table 1) | 513-CpG table + intercept 60.664 (0 differences); clinical Phenotypic Age formula/constants |
| 9 | `probeAnnotation21kdatMethUsed.csv` + `StepwiseAnalysis.R` (aldringsvitenskap/epigeneticclock) | `goldstandard2` (353 clock probes, equal to pyaging `horvath2013.reference_values` to the last digit); NA → goldstandard2 imputation; stop on absent probes |
| 10 | BioAge `R/phenoage_calc.R` (`orig = TRUE`) | Levine's unrounded Phenotypic Age parameters (−19.90667, −0.03359355 … 0.08035356, γ 0.007692696, 0.0055305, 0.090165, 141.50225); executed in R |
| 11 | pyaging 0.6.6 model files (`huggingface.co/pyaging/{horvath2013,skinandblood,dnamphenoage,phenoage}`) parsed without torch; biolearn 0.9.1 `data/*.csv` | independent weights/intercepts: max |Δ| 5.9e-8 / 5.5e-8 / 1.5e-6 (float32) vs C#; biolearn identical (0.0). Full-profile ages reproduced to ≤ 2e-6 |
| 12 | biolearn 0.9.1 sdist (PyPI): `imputation.py` `hybrid_impute`, `model_gallery.py` (`global_default = "sesame_450k"`, threshold 0.8), `data/sesame_450k_median.csv`; `LICENSE` (New BSD) | Reference imputation vector for every biolearn clock: 486,427 per-probe 450K β medians (SeSAMe pipeline, Zhou 2018); covers Horvath1 353/353, Horvath2 391/391, PhenoAge 513/513; the 1,119 clock rows are embedded verbatim (`Data/sesame_450k_clock_medians.csv`, licence note `.LICENSE.md`). Oracle: the unmodified `hybrid_impute` source run on single-sample and 5-sample test matrices (`biolearn.util`/`torch` stubbed only to import) |
| 13 | sesameData v1.17.1 `HM450.imputationDefault` / `EPIC.imputationDefault` (Bioconductor ExperimentHub EH8067/EH8066, files at `mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/sesameData/v1.17.1/`; `experimenthub.bioconductor.org/metadata/experimenthub.sqlite3`; sesameData 1.32.0 `metadata.csv`; sesame `R/impute.R`, `R/age.R`; biolearn 0.10.0 sdist `model_gallery.py`) | Origin of #12: biolearn `sesame_450k_median.csv` = `round(Blood$median, 3)` of the 450K table (cnt = 2000 blood arrays): 486,425 / 486,425 non-NaN rows exact, 2 NaN (`ctl_*`) rows NaN in both; the 1,119 embedded rows 1,119 / 1,119. sesameData v1.21.1 (EH8557) is a different 20-tissue table (Blood medians differ on 253,529 probes, max 0.425). EPIC table: 1,100 of 1,119 clock CpGs, blood medians differ from 450K by mean 0.020 / max 0.357. biolearn commit history / README not reachable (GitHub API blocked, no `data/README` in the repo; sdist `doc/` does not mention the file) |

Oracle execution: `Rscript` with Horvath's own `anti.trafo` (source #2) and the `StepwiseAnalysis.R` prediction formula on the supplement CSVs
(probes sorted ordinally; deterministic profiles g1(i) = ((i·7919+13) mod 1000)/1000, g2(i) = ((i·31337+101) mod 1009)/1008).

**Discrepancies recorded, not adopted:** (a) biolearn `Horvathv1` uses the rounded intercept 0.696 (the supplement says 0.695507258); biolearn `hematology.py`
uses rounded/typo coefficients (albumin −0.034, RDW 0.3356 vs 0.3306156); (b) pyaging ≥ 0.6.2 converts the Gompertz score with slope 0.09165 / 141.50
(Kuo 2021 re-derivation) whereas Levine Supplement 1 and BioAge print 0.090165 / 141.50225 — the primary source is followed; (c) Table S1 prints γ = 0.0077 while the
Supplement text gives γ = 0.0076927 (BioAge 0.007692696) — the full-precision value is used; the paper's 0.00553 is 0.0055305 in BioAge (0.001 y effect).

**Missing-CpG corner case (new):** `StepwiseAnalysis.R` replaces NA β by `goldstandard2` and stops when a clock probe is absent from the input; the previous
"only CpGs present contribute" behaviour of the built-in clocks equals imputing β = 0 and is not a reference behaviour.

---

### BMIQ calibration (B15 audit A12, 2026-12-23; all opened and executed)

| # | Source | Used for |
|---|--------|----------|
| 13 | `NORMALIZATION.R` (sha256 `28cef415…`), `StepwiseAnalysis.R`, `probeAnnotation21kdatMethUsed.csv` (sha256 `03801fda…`), `LICENSE` (Apache 2.0), aldringsvitenskap/epigeneticclock (raw.githubusercontent.com) | `BMIQcalibration`, `blc2`, `betaEst2`, `CalibrateUnitInterval`, the data steps, the 21,368-probe gold standard |
| 14 | CRAN `RPMM_1.25.tar.gz` (Archive; sha256 `f04a524b…`) | `blc`, `betaEst` (BFGS), `betaObjf` |
| 15 | R 4.3.3 sources (wch/r-source): `src/appl/optim.c`, `library/stats/src/optim.c`, `nmath/dbeta.c`, `dbinom.c`, `lbeta.c`; `density.default` | `vmmin`, `nmmin`, numerical gradient, `dbeta` |
| 16 | `pyaging.s3.amazonaws.com/example_data/GSE139307.pkl` (GEO GSE139307, 450K; read with a pandas/numpy-only unpickler) | real samples GSM4137709 / GSM4137710 |

**Oracle run:** the unmodified R files (only `printFlush` / `incProgress` defined as no-ops). Profiles: GSM4137709,
GSM4137710, the synthetic and stretched profiles of the test header. C# minus R over all 21,368 probes of the four
profiles ≤ 2.8e-11; DNAm ages (normalised) 29.179048671 / 27.751283037 / 39.811206175 / 40.976069028 years against
33.624764407 / 28.829349136 / 43.823176982 / 39.624080912 without normalisation. No Infinium design-type vector is used
by the reference calibration (the audit's A12.1 premise), so none is embedded.


### R5-A7 sources (further published clocks; opened 2026-12-30)

| # | Source | Used for |
|---|--------|----------|
| 20 | Hannum et al. 2013 Mol Cell 49:359, Supplementary Table S3 (mmc2.xlsx, sheet Model_PrimaryData) | 71 CpG coefficients, no intercept; identical to biolearn, pyaging max diff 7.6e-7 |
| 21 | Weidner et al. 2014 Genome Biol 15:R24, text of the three-CpG model | 38.0 - 26.4a - 23.7b + 164.7g; the third site is pyrosequenced next to cg17861230 |
| 22 | Vidal-Bralo et al. 2016 Front Genet 7:126, Table 2 | 84.7 + 8 CpGs |
| 23 | McEwen et al. 2019 PNAS (PedBE); kobor-lab `PedBE.Md` and `datcoefInteresting94.csv` | 94 CpGs, intercept -2.09734933574694; biolearn rounds to -2.1 |
| 24 | Zhang et al. 2019 Genome Med 11:54; authors' `en.coef` and `pred.R` (CC BY 4.0) | 514 CpG elastic net, 65.79295, whole-array standardisation |
| 25 | Lin et al. 2016 Aging 8:394 and Lu et al. 2019 Aging 11:5895 (DNAmTL) | 99 and 140 CpG tables: supplements not machine-reachable; biolearn (full precision) and pyaging (float32) agree to 1.5e-6 |
| 26 | Lu et al. 2019 Aging 11:303 (GrimAge) and Lu et al. 2022 Aging 14:9484 (GrimAge2) | surrogate models; biolearn CSVs and pyaging agree to 4e-6; licence: Clock Foundation / UCLA |
| 27 | Belsky et al. 2022 eLife 11:e73420; `danbelsky/DunedinPACE` R package (sysdata.rda sha356f3c31..., GPL-3) | 173 weights, intercept, 20,000 gold-standard means, PACEProjector procedure |
| 28 | preprocessCore 1.68.0 `normalize.quantiles.use.target` (Bioconductor source, built locally) | `QuantileNormalization.NormalizeToTarget` values |
| 29 | Bocklandt et al. 2011 PLoS ONE 6:e14821; US patent 10435743 B2 | model form only (EDARADD, EDARADD^2, NPTX2 on pyrosequencing %); no coefficients: BLOCKED |
| 30 | biolearn 0.10.1 (BSD-3) and pyaging 0.6.6 (PyPI); Sesame data v1.17.1 (Artistic-2.0) | oracles and imputation medians |
### R6-A5 sources (remaining biolearn / pyaging clocks; opened 2026-12-30)

| # | Source | Used for |
|---|--------|----------|
| 31 | Zhang Y et al. 2017 Nat Commun 8:14617, Supplementary Information PDF (static-content.springer.com) | mortality score: 10 CpGs, formula; equal to biolearn `Zhang_10` and pyaging |
| 32 | Knight AK et al. 2016 Genome Biol 17:206, Additional file 3 | 148 CpGs, intercept 41.72579759 (biolearn rounds to 41.7) |
| 33 | `danbelsky/DunedinPoAm38` (sysdata.rda `mPOA_Models`, `PoAmProjector.R`; GPL-2, research use) | 46 weights, intercept -0.0692980470852994, model means; quantile normalisation |
| 34 | Shireby G et al. 2020 Brain 143:3763; `gemmashireby/CorticalClock` | 347 CpG coefficients, `Ref_DNAm_brain_values` |
| 35 | Teschendorff AE 2020 Genome Med 12:56; `aet21/EpiMitClocks` (`dataETOC3.rda`, `R/epiTOC1.R`, `R/epiTOC2.R`) | EpiTOC1 385 CpGs; EpiTOC2 163 x (delta, beta0) |
| 36 | Youn A, Wang S 2018 Oncotarget 9:3; `perishky/meffonym` (`inst/miage/coefs.csv`, `R/miage.r`) | MiAge 268 x (b, c, d) and the optimiser |
| 37 | Zhang Q et al. 2019 Genome Med 11:54; `qzhang314/DNAm-based-age-predictor` `blup.coef`, `pred.R` (CC BY 4.0) | BLUP: 319,607 CpGs, intercept 91.15396 |
| 38 | biolearn 0.10.1 (BSD-3) `model_gallery.py` and `data/*.csv`; pyaging 0.6.6 (MIT) weights | Bohlin 251, Lee control 546 / robust 558 / refined robust 395, Mayne 62, HRSInCHPhenoAge 959, Ying 999 / 585 / 1089, StocH / P / Z 353 / 513 / 514; primary files unreachable (aging-us.com and tandfonline.com HTTP 403); the two re-implementations agree to 3.6e-6 |
| 39 | de Lima Camillo LP et al. 2022 npj Aging 8:1; `rsinghlab/AltumAge` (MIT); `AltumAge.pt` and `AltumAge.csv` of biolearn 0.10.1 | AltumAge: 20,318 CpGs, centre / scale, network weights; preprocessing `(x - center) / (scale + 1e-8)`, BatchNorm eps 0.001 (inference), SELU; unmodified biolearn `AltumAgeModel` as oracle |
| 40 | Varshavsky M et al. 2023 Cell Rep Methods 3:100638 (cell.com HTTP 403); six trained models of biolearn 0.10.1 (`GP-age_model_*.json.zip`); GPy 1.13.2 sources (`GPRegression`, `RBF`, `ExactGaussianInference`) | GP-age posterior mean = variance exp(-r^2 / 2 l^2) . (K + (noise + 1e-8) I)^-1 Y |
| 41 | Oh HS et al. (OrganAge, medRxiv; HTTP 403); biolearn `OrganAge` models | BLOCKED: Olink plasma-protein input, not CpGs; licence not verifiable |

## Documented Corner Cases and Failure Modes

### From the reference R implementations (sources #2, #3)

1. **Two-branch transform at x = 0:** When the linear predictor `x = 0`, the `x < 0` branch is false, so the linear branch applies: `(1+20)·0 + 20 = 20`. The boundary at x = 0 evaluates to exactly the adult age (20).
2. **Negative linear predictor (young / hypomethylated profiles):** When `x < 0`, the exponential branch applies, producing ages below 20 that approach −1 as `x → −∞` (mathematical limit; biologically ages stay positive for realistic inputs).
3. **CpGs without a coefficient:** Only CpGs present in the coefficient table contribute (the R code multiplies the methylation matrix by the clock coefficient vector; CpGs not in the clock are not part of `datMethClock`). Methylation values for non-clock CpGs are ignored.

---

## Test Datasets

### Dataset: Synthetic worked examples derived from the published transform

**Source:** Horvath (2013) reference R code `anti.trafo` (source #2) — exact arithmetic computed from the published formula.

| Linear predictor Y | Branch | DNAm age = anti.trafo(Y) |
|--------------------|--------|--------------------------|
| 0.0 | linear (Y ≥ 0) | 20.0 |
| 1.0 | linear | 41.0 |
| −1.0 | exponential | 21·e⁻¹ − 1 = 6.7254682646002895 |
| −2.5 | exponential | 21·e⁻²·⁵ − 1 = 0.7237849711018749 |

### Dataset: Linear-predictor assembly (intercept + Σ coef·β)

**Source:** Horvath (2013) reference R code `StepwiseAnalysis.R` (source #3).

| Component | Value |
|-----------|-------|
| intercept | 0.695507258 |
| (coef, β) pairs | (0.0127, 0.5), (−0.0312, 0.8), (0.0245, 0.3) |
| Y = intercept + Σ coef·β | 0.684247258 |
| DNAm age = 21·Y + 20 (linear branch) | 34.369192418 |

---

## Assumptions

1. **RESOLVED (2026-06-22): the 353-CpG coefficient table is now embedded.** Previously the table was externalised to the caller because it had not been retrieved. It has since been retrieved verbatim from Horvath (2013) Additional file 3 (Springer supplement, source #5) and cross-verified byte-identical against an independent GitHub mirror (source #6) for all 353 `(CpGmarker, CoefficientTraining)` pairs plus the intercept (0.695507258). The built-in clock is exposed via `HorvathMultiTissueCoefficients` / `HorvathMultiTissueIntercept` and a parameterless `CalculateEpigeneticAge(methylation)` overload; the caller-supplied overload is retained unchanged. No correctness-affecting assumption remains for the multi-tissue clock.
2. **Scope note (updated 2026-10-24):** all three clocks (Horvath 2013 353 CpGs, Horvath 2018 skin & blood 391 CpGs, Levine 2018 PhenoAge 513 CpGs) are embedded and verified (sources #7, #8, #11), plus the clinical Phenotypic Age (sources #8, #10). BMIQ calibration (optional step of Horvath's calculator) was added by audit A12 (section "BMIQ calibration").

---

## Recommendations for Test Coverage

1. **MUST Test:** Linear branch with intercept + multiple CpGs gives `21·Y + 20` — Evidence: sources #2, #3 (worked example Y = 0.684247258 → 34.369192418).
2. **MUST Test:** Boundary Y = 0 → exactly 20.0 (adult age) — Evidence: source #2 (`x < 0` false → linear branch).
3. **MUST Test:** Negative branch Y < 0 → `21·exp(Y) − 1` (Y = −1 → 6.7254682646002895) — Evidence: source #2.
4. **MUST Test:** CpGs absent from the coefficient table are ignored — Evidence: source #3 (only clock CpGs enter the matrix product).
5. **MUST Test:** Null/empty coefficient table and null methylation map raise the documented exceptions — Evidence: contract/precondition (empty clock has no defined output).
6. **SHOULD Test:** `HorvathAntiTransform` directly at the x = 0 boundary and a strong-negative value — Rationale: isolates the published transform from the predictor assembly.
7. **COULD Test:** Empty methylation map with non-empty coefficients → age = anti.trafo(intercept) (no CpG contributions) — Rationale: confirms intercept-only behaviour.

---

## References

1. Horvath S. (2013). DNA methylation age of human tissues and cell types. Genome Biology 14:R115. https://doi.org/10.1186/gb-2013-14-10-r115 (full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC4015143/)
2. aldringsvitenskap/epigeneticclock. Horvath 2013 reference R implementation, `horvath2013.R` (trafo / anti.trafo, adult.age = 20). https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/horvath2013.R (accessed 2026-06-13)
3. aldringsvitenskap/epigeneticclock. Horvath 2013 reference R implementation, `StepwiseAnalysis.R` (predictedAge = anti.trafo(intercept + meth %*% coef)). https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/StepwiseAnalysis.R (accessed 2026-06-13)
4. perishky/meffonym. R package implementing DNA methylation clocks incl. Horvath anti.trafo. https://github.com/perishky/meffonym (accessed 2026-06-13)
5. Horvath S. (2013). Additional file 3 (353-CpG `CoefficientTraining` table), Genome Biology 14:R115. https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2013-14-10-r115/MediaObjects/13059_2013_3156_MOESM3_ESM.csv (accessed 2026-06-22)
6. aldringsvitenskap/epigeneticclock. AdditionalFile3.csv (GitHub mirror of the supplement; cross-verification source). https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/AdditionalFile3.csv (accessed 2026-06-22)

### Cohort `impute.knn` (B15 audit R2-A10, 2026-12-25; all opened and executed)

| # | Source | Used for |
|---|--------|----------|
| 17 | Bioconductor 3.18 `impute_1.76.0.tar.gz` (`bioconductor.org/packages/3.18/bioc/src/contrib/`): `R/allknnimp.R` (`impute.knn`, `knnimp`, `knnimp.internal`, `knnimp.split`, `mean.miss`, `meanimp`, `twomeans.miss`), `src/knnimpute.f` (`knnimp`, `misdis`, `misave`, `porder`, `twomis`), `man/impute.knn.Rd`; built with `R CMD INSTALL` | the algorithm and the oracle (R 4.3.3) |
| 18 | `StepwiseAnalysis.R` lines 21-60 (aldringsvitenskap/epigeneticclock) | `noMissingPerSample`, `impute.knn(t(datMethUsed))`, the 3000 rule, gold-standard fill for a single sample |
| 19 | Troyanskaya O et al. (2001) Bioinformatics 17:520-525 (cited by the package man page; not opened) | method description |

**Oracle run:** `impute.knn` on nine matrices (17-digit output) and the unmodified `StepwiseAnalysis.R` + `NORMALIZATION.R`
(RPMM 1.25) on a 4-sample × 21,368-probe table (the >`maxp` branch ran on 21,368 rows: 16 clusterings); the C# values agree
to 1e-12 (matrices) and 1e-6 (ages with BMIQ; 1e-9 without). The first oracle run exposed the `mean.miss` index-vector quirk
(first-row/first-column value averaged as 0): R 0.5012609 vs the plain mean 0.5167022 on the omit-3 matrix.

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-06-22**: Embedded the published Horvath (2013) 353-CpG multi-tissue clock coefficients (intercept 0.695507258 + 353 weights from Additional file 3), cross-verified byte-identical against an independent GitHub mirror; resolved the "coefficients are caller-supplied" assumption (sources #5, #6).
- **2026-10-24 (B15 review)**: all three coefficient tables re-verified against the primary supplements, biolearn and pyaging; added gold-standard imputation (`goldstandard2`) and `ClockMissingCpGHandling`; added clinical Phenotypic Age (Levine 2018, BioAge-run); recorded the discrepancies above.
- **2026-12-23 (B15 audit A13)**: the claim "no reference means exist for skin & blood / PhenoAge" was wrong — biolearn 0.9.1 imputes every clock from `sesame_450k_median.csv` (source #12). Embedded the 1,119 clock-CpG medians (BSD-3 note), made them the default reference of `CalculateSkinBloodAge` / `CalculatePhenoAge`, added `referenceMeans` to the Horvath 2013 overload and `HybridImputeClockMatrix` (= `hybrid_impute`); verified against the biolearn run. Note: biolearn is BSD-3, not MIT. Horvath 2013 keeps `goldstandard2` (the clock author's own reference) by default.
- **2026-12-26 (B15 audit R3-A12)**: traced the Sesame 450K medians to sesameData v1.17.1 `HM450.imputationDefault$Blood$median` rounded to 3 decimals (source #13, 486,425 / 486,425 rows); 450K vs EPIC difference measured; the "derivation undocumented" caveat is replaced by the recorded origin (what stays undocumented: the GEO accessions of the 2,000 blood arrays).
- **2026-12-30 (B15 audit R4-A8)**: embedded the EPIC sibling (source #13, `EPIC.imputationDefault.rda` v1.17.1, 22,179,442 B, sha256 `2013fa19…a851d4`; `Blood` 866,553 rows, cnt 2000/1999): `Data/sesame_epic_clock_medians.csv` = `round(Blood$median, 3)` for the 1,100 clock CpGs on the EPIC array (1,100 / 1,100 equal; the 19 450K-only CpGs are absent from the EPIC table and are completed with the 450K median); licence Artistic-2.0 (modified reduced copy, stated in `.LICENSE.md`). Oracles: R (`tools/review/oracles/B15/sesame_epic_median_origin.R`) and biolearn 0.9.1 `hybrid_impute` with the EPIC vector (`sesame_epic_clock_ages_oracle.py`).
- **2026-12-25 (B15 audit R2-A10)**: cohort `impute.knn` (`ImputeKnn`) and the multi-sample `StepwiseAnalysis.R` path (`CalculateEpigeneticAgeCohort`); sources #17-#19, tests K1-K6, MCP `impute_knn` / `epigenetic_age_cohort`.
- **2026-12-30 (B15 audit R5-A7)**: embedded Hannum, Weidner, Vidal-Bralo, Lin, PedBE, DNAmTL, Zhang EN, GrimAge V1/V2 and DunedinPACE (sources #20-#30) with oracle-locked tests; Bocklandt 2011 BLOCKED (no coefficients in paper or patent).
- **2026-12-30 (B15 audit R6-A5)**: embedded Bohlin, Knight, Lee x3, Mayne, Zhang 2017 mortality, DunedinPoAm38, HRSInCHPhenoAge, Ying x3, EpiTOC1 / 2, MiAge, StocH / P / Z, DNAmClockCortical, Zhang 2019 BLUP, AltumAge and GP-age (sources #31-#40) with oracle-locked tests; OrganAge BLOCKED (source #41); the R5-A7 statement "Zhang 2019 BLUP / Zhang 2017 not embedded" is removed. Reference medians: `published_clock_r6*_medians.csv` (Sesame 450K / EPIC, 3 decimals).
