# Epigenetic Age Estimation (Horvath DNA Methylation Clock)

| Field | Value |
|-------|-------|
| Algorithm Group | Epigenetics |
| Test Unit ID | EPIGEN-AGE-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Production |
| Last Reviewed | 2026-10-24 (B15 review) |

## 1. Overview

Estimates DNA methylation ("epigenetic") age from methylation β-values measured at clock CpG sites,
following three published epigenetic clocks: the Horvath (2013) multi-tissue clock [1], the Horvath
(2018) skin &amp; blood clock [5], and the Levine (2018) DNAm PhenoAge clock [6]. The Horvath clocks are a
two-stage computation — a linear predictor `Y = intercept + Σ coef_i · β_i` over the clock CpGs, followed
by the Horvath inverse calibration `F⁻¹` (`anti.trafo`, adult.age = 20) that maps transformed age to years
[2][3]. PhenoAge is a one-stage linear predictor in years with **no** transform [6]. All three coefficient
tables (353, 391, and 513 CpGs) and their intercepts are **embedded** from the papers' supplements and
cross-verified against the supplements, biolearn and pyaging, so a caller can compute each age directly via a
parameterless overload. Further published clocks with embedded coefficients (§2.9: Hannum, Weidner, Vidal-Bralo, Lin,
PedBE, DNAm telomere length, Zhang elastic net, GrimAge / GrimAge2, DunedinPACE) are computed the same way. Missing
clock CpGs are handled explicitly (§2.5), and the blood-chemistry Phenotypic Age that PhenoAge was trained on is
available as `CalculatePhenotypicAge` (§2.6).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

DNA methylation at CpG dinucleotides changes systematically with age. Horvath (2013) selected 353 CpGs
by elastic-net regression of a *transformed* version of chronological age, yielding a predictor that
generalises across tissues [1]. Methylation is measured as a β-value in [0, 1] (fraction methylated).

### 2.2 Core Model

Let `β_i` be the methylation value at clock CpG `i` with coefficient `coef_i`, and `intercept` the model
intercept. The linear predictor in transformed-age units is [3]:

> `Y = intercept + Σ_i (coef_i · β_i)`

DNAm age in years is the inverse calibration `F⁻¹(Y)`, with adult-age constant `adult.age = 20` [2]:

> `F⁻¹(Y) = (1 + 20)·exp(Y) − 1`   if `Y < 0`
> `F⁻¹(Y) = (1 + 20)·Y + 20`        if `Y ≥ 0`

This is the `anti.trafo` function from the Horvath 2013 reference R code [2]; the forward calibration `F`
is logarithmic below adult age and linear above, reflecting the paper's observation that methylation–age
dependence is "logarithmic until adulthood … linear later in life" [1]. The **Horvath (2018) skin &amp;
blood clock** uses the SAME `anti.trafo` (adult.age = 20) with its own 391-CpG table and intercept
−0.447119319 [5][7]. The **Levine (2018) PhenoAge clock** is different: DNAm PhenoAge = `intercept + Σ
weight_i · β_i` is returned directly with **no** transform — the linear predictor is already in years [6].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Coefficients and intercept come from a validly trained clock on comparable normalised data | Output is not interpretable as age; arbitrary numbers in, arbitrary numbers out |
| ASM-02 | Methylation β-values are on [0, 1] and measured at the same CpGs the clock was trained on | Mis-scaled predictor; biased age |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | For `Y ≥ 0`, age = `21·Y + 20` | Linear branch of `anti.trafo` [2] |
| INV-02 | For `Y < 0`, age = `21·exp(Y) − 1` | Exponential branch of `anti.trafo` [2] |
| INV-03 | At `Y = 0`, age = 20.0 exactly | `Y < 0` false → linear branch → `21·0 + 20` [2] |
| INV-04 | Age is strictly increasing and continuous in `Y` | Both branches strictly increasing; meet at `(0, 20)` [2] |
| INV-05 | CpGs absent from the coefficient table do not change the result (every missing-CpG mode) | Only clock CpGs enter the weighted sum [3] |
| INV-06 | Under `ImputeReferenceMeans`, a missing/NaN CpG gives the same age as supplying its reference mean | NA → `goldstandard2` in `StepwiseAnalysis.R` [3] |
| INV-07 | The 10-year mortality score is in [0, 1] and Phenotypic Age is finite for finite inputs | Gompertz CDF; closed-form log (§2.6) [6] |

### 2.5 Missing clock CpGs

The reference script (`StepwiseAnalysis.R`) replaces every NA β of a sample by the probe's gold-standard mean
`probeAnnotation21kdatMethUsed$goldstandard2` (single-sample / `fastImputation` path) and **stops with an error** when
a clock probe is not in the input at all [3][9]. A dictionary input cannot tell "probe absent" from "NA", so
`ClockMissingCpGHandling` makes the choice explicit; a CpG is *missing* when it is absent from the map or NaN:

| Mode | Behaviour | Default for |
|------|-----------|-------------|
| `ImputeReferenceMeans` | β := reference mean (Horvath 2013: embedded `goldstandard2`, all 353 CpGs; skin & blood and PhenoAge: embedded Sesame 450K medians `Sesame450kClockMedians`, all 391 / 513 CpGs; any built-in clock: caller `referenceMeans` overrides; caller-table overloads without `referenceMeans`: `ArgumentException`) | all three built-in clocks |
| `Throw` | `ArgumentException` naming the missing CpGs (reference-script stop; biolearn `imputation_method="none"` "Missing required CpG sites") | opt-in |
| `Skip` | contributes 0 — a partial sum, **not** a published procedure (equals β = 0) | caller-supplied-table overloads (sparse dot product) |

The clock papers publish no reference means for the skin & blood and PhenoAge clocks, but the reference tool does:
biolearn 0.9.1 imputes every clock without an explicit override with `hybrid_impute(dnam, sesame_450k_median, required_cpgs,
threshold = 0.8)` (`model_gallery.py`, `global_default = "sesame_450k"`), and `data/sesame_450k_median.csv` (486,427
per-probe 450K β medians from the SeSAMe pipeline, Zhou 2018 NAR) covers all 353 / 391 / 513 clock CpGs. The 1,119 distinct
clock rows are embedded (`Data/sesame_450k_clock_medians.csv`, BSD-3 licence note in the sibling `.LICENSE.md`) and are the
default reference of `CalculateSkinBloodAge` / `CalculatePhenoAge`; `CalculateEpigeneticAge` keeps the Horvath
`goldstandard2` default and accepts `referenceMeans: Sesame450kClockMedians` to impute as biolearn does. For EPIC-array
data the sibling `EPIC.imputationDefault` blood medians are embedded too (`Data/sesame_epic_clock_medians.csv`, 1,100 of
the 1,119 clock CpGs, Artistic-2.0 note in `.LICENSE.md`): `SesameEpicClockMedians`, or `ClockReferencePlatform.Epic`
(`GetClockReferenceMedians`, the EPIC table completed with the 450K median for the 19 450K-only CpGs) as the
`referencePlatform` option of `CalculateSkinBloodAge` / `CalculatePhenoAge` (default `Hm450`, as biolearn). For one sample
`hybrid_impute` reduces to filling the missing CpGs from the reference vector (verified, Evidence #12); for a cohort matrix
`HybridImputeClockMatrix` reproduces it (a CpG observed in ≥ 80 % of samples → mean of the observed values, otherwise the
reference value in every sample). Medians are a tool-default reference, not a value published in the clock papers.

### 2.6 Clinical Phenotypic Age (Levine 2018)

`CalculatePhenotypicAge` implements the blood-chemistry score that DNAm PhenoAge predicts [6][8]: a Gompertz
proportional-hazards model on albumin (g/L), creatinine (µmol/L), glucose (mmol/L), ln CRP (mg/dL), lymphocyte %, MCV,
RDW %, ALP, WBC and age. With `xb = c + Σ w_k x_k` and `γ = 0.007692696`, the 10-year mortality score is
`M = 1 − exp(−exp(xb)·(e^{120γ}−1)/γ)` and `PhenotypicAge = 141.50225 + ln(−0.0055305·ln(1−M))/0.090165`.
It is evaluated as `141.50225 + (xb + ln(0.0055305·(e^{120γ}−1)/γ))/0.090165` (identical, because
`ln(1−M) = −exp(xb)(e^{120γ}−1)/γ`), which stays finite where `M` rounds to 0 or 1. The parameters are Levine's
unrounded originals as executed by BioAge (`phenoage_calc.R`, `orig = TRUE`) [8]; Table 1 / S1 of the paper print
them rounded (e.g. ALP 0.0019, constant −19.9067, γ 0.0077) [6]. Variants with slope 0.09165 (pyaging ≥ 0.6.2)
are **not** used: the primary Supplement 1 states 0.090165.

### 2.7 BMIQ calibration (`NormalizeBmiq`)

Horvath's calculator normalises each sample with `BMIQcalibration` (`NORMALIZATION.R`, derived from BMIQ 1.2 of
Teschendorff 2013) before prediction. It does **not** use Infinium I / II design types: the whole sample is calibrated to
a gold-standard β vector, `goldstandard2` of `probeAnnotation21kdatMethUsed.csv` (21,368 probes, embedded).

1. Take the sample on the gold-standard probes; a missing probe takes its gold-standard value; with 3000 or more missing
   the script does not normalise (the C# API throws). Values outside [0, 1] are mapped linearly onto [0.001, 0.999].
2. Fit a three-state beta mixture (unmethylated / hemi / methylated) by EM to the gold standard (RPMM `blc`: weighted
   maximum likelihood by R's BFGS) and to the sample (`blc2`: R's Nelder-Mead, `maxit = 50`), 5 iterations, tolerance
   0.001, on the 20,000 probes R draws after `set.seed(1)`. Initial classes: thresholds 0.2 / 0.75, shifted for the
   sample by the difference of the density modes.
3. Unmethylated and methylated probes are mapped to the gold-standard quantile of their state at the same tail
   probability; hemi-methylated probes and the lower methylated tail are shifted and dilated to fit between them.

The class thresholds are those R computes from `mean(max(..), min(..))`, i.e. the first argument (reference behaviour).

### 2.8 Cohort path: `impute.knn` (`ImputeKnn`, `CalculateEpigeneticAgeCohort`; B15 audit R2-A10)

For more than one sample `StepwiseAnalysis.R` imputes the missing β of the CpG × sample table with
`impute.knn(t(datMethUsed))` of Bioconductor `impute` 1.76.0 (Troyanskaya et al. 2001), then (when every sample has fewer
than 3000 missing) calibrates each sample (§2.7) and predicts. `ImputeKnn(matrix, k = 10, rowMax = 0.5, colMax = 0.8,
maxP = 1500, rngSeed = 362436069)` is that function, including its details: the distance of two rows is the mean squared
difference over the columns observed in both; the `k` nearest other rows (`porder`, ties keep the earlier row) supply the
column means; rows with more than `trunc(rowMax · columns)` missing entries are column-mean imputed and are not
neighbours; entries without a neighbour value fall back to the column mean; more than `maxP` rows are split recursively
by a two-means clustering started from two rows drawn by R's `sample` after `set.seed(rngSeed)` (`RDefaultRandom`). Two
quirks of the reference are reproduced because they change its output: `knnimp.split` clusters the zero-filled matrix with
no missingness information and leaves the missing entries of a block of at most `k` rows at 0, and `mean.miss` receives
the integer 0/1 missing pattern as an index vector, so the first-row/first-column value counts as 0 in its column mean
(`x[imiss] <- 0`). `CalculateEpigeneticAgeCohort` follows the script around it: `noMissingPerSample`; knn when
samples > 1 and 0 < max missing < 3000; a single sample (or max ≥ 3000) skips it and fills a missing β with its gold-standard
value (< 3000) or leaves it missing and switches the BMIQ step off (≥ 3000); an age is NaN when a clock CpG stays missing.
Probes of the gold standard that no sample supplies take their gold-standard value (library convention, as `NormalizeBmiq`;
the script presumes a table aligned to the 21,368 probes). The row order of the table is part of the result for the split
branch and for ties.

### 2.9 Further published clocks (B15 audit R5-A7)

All tables are embedded (`Data/published_clock_coefficients.csv`, `grimage_coefficients.csv`, `dunedinpace_model.csv`,
`dunedinpace_gold_standard_means.csv.gz`; provenance and licences in `Data/published_clock_coefficients.LICENSE.md`).
Linear clocks `Y = intercept + Σ coef · β` over `CalculateHannumAge` (71 CpGs, no intercept, years), `CalculateWeidnerAge`
(38.0 − 26.4·β_cg02228185 − 23.7·β_cg25809905 + 164.7·β_cg17861230; the paper's third site is pyrosequenced next to the array
probe), `CalculateVidalBraloAge` (84.7, 8 CpGs), `CalculateLinAge` (12.2169841, 99 CpGs), `CalculatePedBeAge` (McEwen 2019,
94 CpGs, intercept −2.09734933574694 of the authors' `datcoefInteresting94.csv`, Horvath anti.trafo; biolearn rounds the
intercept to −2.1 which shifts ages by about 0.01 years) and `CalculateDnamTelomereLength` (7.924780053, 140 CpGs, kb).
Missing CpGs take the Sesame blood medians (`GetPublishedClockReferenceMedians`, 450K or EPIC, as biolearn) unless
`Throw` / `Skip` is chosen.

`CalculateZhangElasticNetAges` replicates the authors' `pred.R` (Zhang 2019): per-probe cohort mean for missing β, standardisation
of every sample over **all** its probes (so the whole array must be passed), then `65.79295 + Σ coef · z` over the 514 clock
CpGs present. `CalculateGrimAge` / `CalculateGrimAgeAcceleration` compute DNAm surrogates (8 in v1, 10 in v2), the Cox score
and `(COX − m_cox) / sd_cox · sd_age + m_age`; AgeAccelGrim is the OLS residual on age. `CalculateDunedinPace` follows the
official PACEProjector (probe-overlap thresholds, gold-standard fill, cohort-mean or model-mean fill, quantile normalisation
to the 20,000 gold-standard means by `QuantileNormalization.NormalizeToTarget`, `−1.9498585554021499 + Σ weight · β`).

Oracles: biolearn 0.10.1 (linear clocks, GrimAge), the kobor-lab `PedBE.Md` code (R), Zhang's `pred.R` and the DunedinPACE R
package (`PACEProjector`, preprocessCore 1.68.0) executed on shared deterministic profiles
(`TestData/Epigenetics/published_clocks_oracle.tsv`); pyaging 0.6.6 agrees to 4e-6.

### 2.10 Remaining catalogue clocks, mitotic clocks, BLUP, AltumAge and GP-age (B15 audit R6-A6 / R6-A5)

Tables: `Data/published_clock_coefficients_r6.csv` and companions (provenance, licences and the sources actually opened in
`Data/published_clock_coefficients_r6.LICENSE.md`; Evidence sources #31-#41).

- `CalculateFurtherClock(FurtherPublishedClock, ...)` (17 clocks): Bohlin (gestational age, weeks), Knight (cord-blood gestational age, intercept 41.72579759),
  Lee control / robust / refined robust (placental gestational age), Mayne (placental), Zhang 2017 mortality score (10 CpGs), HRSInCHPhenoAge, Ying AdaptAge / CausAge / DamAge,
  EpiTOC1 (mean β of the 385 CpGs; `Skip` averages the CpGs present, as the authors' `epiTOC1`), StocH / StocP / StocZ (stochastic clocks), DNAmClockCortical (Horvath anti.trafo,
  default reference `Ref_DNAm_brain_values`) and DunedinPoAm38 (pace of ageing of a single profile). Intercepts and transforms are those of the biolearn `model_gallery`
  (Knight and DunedinPoAm38 intercepts replaced by the primary values). Missing CpGs: Sesame blood medians (`GetExtendedClockReferenceMedians`, 450K / EPIC), `Throw`, `Skip`.
- `CalculateEpiToc2` (Teschendorff 2020): TNSC = 2 · mean over the 163 CpGs of `(β - β0) / (δ (1 - β0))` (`EpiToc2Parameters`; `epiTOC2.R`); `CalculateMiAge` (Youn and Wang 2018): the number of
  divisions n in [10, 10000] minimising `Σ (c + b^(n-1) d - β)^2` over the 268 CpGs `(b, c, d)` (`MiAgeParameters`; a grid followed by Brent's method to 1e-8; the authors' `meffonym::miage` uses `optim`, agreement tested).
- `CalculateZhangBlupAges` (Zhang 2019, 319,607 CpGs, intercept 91.15396): the same procedure as `CalculateZhangElasticNetAges` (probe-mean fill, per-sample standardisation
  over all probes) with the BLUP weights.
- `CalculateDunedinPoAm38` (cohort): the authors' `PoAmProjector` (quantile normalisation to the model means, `Σ weight · β + intercept`); a sample with too few probes gives `null`.
- `CalculateAltumAge` (de Lima Camillo 2022): `x = (β - center) / (scale + 1e-8)` over 20,318 CpGs, six blocks of BatchNorm (inference, eps 0.001), linear (20318 -> 32 -> 32 -> 32 -> 32 -> 32 -> 1)
  and SELU in single precision; the weights are read by the `TorchCheckpoint` reader of the Analysis assembly. Missing CpGs: Sesame medians (biolearn default), the training centres
  (`GetAltumAgeCenters`, biolearn `altumage_center`) or `Skip` (biolearn `none`: missing = 0).
- `CalculateGpAge(GpAgeModel, ...)` (Varshavsky 2023, models 10 / 30 / 71 / a / b / c with 10 / 30 / 71 / 18 / 32 / 21 CpGs): the posterior mean of the published Gaussian-process regression,
  `variance · Σ_i exp(-||x - x_i||^2 / (2 l^2)) · alpha_i`, alpha = (K + (noise + 1e-8) I)^-1 Y precomputed from the published training data (8,085 or 8,337 profiles) and hyper-parameters.
  `Skip` takes the training mean of a missing CpG.

Not offered: OrganAge (plasma-protein input, not CpGs; BLOCKED, B15.md F237), Bocklandt 2011 and Garagnani 2012 (the biolearn tables are 1-CpG placeholders; BLOCKED).
Oracles: the unmodified biolearn 0.10.1 `ModelGallery` (torch float32 for AltumAge), the authors' R code (`epiTOC1.R`, `epiTOC2.R`, `miage.r`, `pred.R`, `PoAmProjector.R`, `CorticalClock.r`) and the GPy
prediction formula; tests `EpigeneticsAnalyzer_PublishedClocksR6_Tests`, `EpigeneticsAnalyzer_AltumAgeGpAge_Tests`. The CpG tables of Bohlin, Lee, Mayne, HRSInCHPhenoAge, Ying and Stoc* are the
biolearn CSVs, cross-checked equal to the pyaging weights (3.6e-6); their primary supplements were not reachable.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| methylationAtClockCpGs | `IReadOnlyDictionary<string,double>` | required | CpG id → methylation β-value | values typically [0,1]; non-null |
| coefficients | `IReadOnlyDictionary<string,double>` | required (explicit overload) | CpG id → clock coefficient | non-null, non-empty |
| intercept | `double` | 0.0 (explicit overload) | Model intercept added before the inverse transform | finite |

`missingHandling` (`ClockMissingCpGHandling`, §2.5) and `referenceMeans` (optional, `ImputeReferenceMeans` only) are
accepted by the built-in overloads and by the explicit 5-argument `CalculateEpigeneticAge` / `CalculatePhenoAge`
overloads; the 3-argument caller-table overloads keep the sparse `Skip` semantics.

The parameterless overloads use embedded tables: `CalculateEpigeneticAge(methylation)` →
`HorvathMultiTissueCoefficients` / intercept 0.695507258; `CalculateSkinBloodAge(methylation)` →
`HorvathSkinBloodCoefficients` / intercept −0.447119319 (anti.trafo path); `CalculatePhenoAge(methylation)`
→ `PhenoAgeCoefficients` / intercept 60.664 (no transform).

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (return) | `double` | Estimated DNAm age in years (`F⁻¹` of the linear predictor) |

### 3.3 Preconditions and Validation

- `methylationAtClockCpGs == null` → `ArgumentNullException`.
- `coefficients == null` → `ArgumentNullException`.
- `coefficients.Count == 0` → `ArgumentException` (an empty clock has no defined output).
- An empty methylation map is valid for the caller-table overloads (`Skip`): the result is `F⁻¹(intercept)`. For the
  built-in clocks it is the gold-standard-profile age (Horvath 2013 default, 37.2063 y) or an `ArgumentException`
  (`Throw` mode only; the defaults impute).
- `missingHandling` outside the enum → `ArgumentOutOfRangeException`; `Throw`/`ImputeReferenceMeans` with an
  unresolvable missing CpG → `ArgumentException` naming up to five of them.
- `CalculatePhenotypicAge` / `CalculatePhenotypicMortalityScore`: non-finite value, or CRP ≤ 0 → `ArgumentOutOfRangeException`.
- CpG ids are matched by exact dictionary key; case sensitivity follows the supplied dictionary's comparer.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate inputs (null map, null/empty coefficients).
2. Initialise the linear predictor `Y` to `intercept`.
3. `Skip`: for each `(cpg, β)` in the methylation map, if `cpg` is in the coefficient table add `coef·β` to `Y`.
   `ImputeReferenceMeans` / `Throw`: for each `(cpg, coef)` of the clock take the measured β (present and not NaN),
   else the reference mean (impute) or fail (throw), and add `coef·β`.
4. Return `HorvathAntiTransform(Y)` (the two-branch `F⁻¹`).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Gold standard**: `HorvathMultiTissueGoldStandard` — 353 `goldstandard2` means from Horvath's
  `probeAnnotation21kdatMethUsed.csv` [9] (identical to pyaging's `reference_values`).
- **adult.age = 20**: the calibration break between the logarithmic and linear regimes [2].
- **Intercept = 0.695507258**: `CoefficientTraining[1]` of the embedded multi-tissue clock [4].
- The 353-CpG Horvath multi-tissue coefficient table is **embedded** (`HorvathMultiTissueCoefficients`),
  retrieved from Additional file 3 [4] and cross-verified byte-identical against an independent mirror
  (Evidence sources #5, #6). The tables of the further published clocks are embedded as well (§2.9).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CalculateEpigeneticAge (`Skip`) | O(n) | O(1) | n = number of methylation entries; one dictionary lookup each |
| CalculateEpigeneticAge (impute/throw) | O(k) | O(1) | k = clock size (353 / 391 / 513); one lookup per clock CpG |
| NormalizeBmiq | O(p·I) | O(p) | p = 21,368 probes, I = likelihood evaluations; a few seconds per sample (as the R code) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [EpigeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs) and the embedded table [EpigeneticsAnalyzer.HorvathClock.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.HorvathClock.cs)

- `EpigeneticsAnalyzer.CalculateEpigeneticAge(methylationAtClockCpGs)`: computes DNAm age using the built-in Horvath multi-tissue clock.
- `EpigeneticsAnalyzer.CalculateEpigeneticAge(methylationAtClockCpGs, coefficients, intercept)`: computes the linear predictor and applies the inverse transform with caller-supplied coefficients.
- `EpigeneticsAnalyzer.HorvathMultiTissueCoefficients` / `HorvathMultiTissueIntercept`: the embedded 353-CpG table and intercept.
- `EpigeneticsAnalyzer.HorvathAntiTransform(transformedAge)`: the published two-branch `anti.trafo`.
- `EpigeneticsAnalyzer.NormalizeBmiq` / `BmiqCalibrate` / `CalculateEpigeneticAge(betaByProbe, normalizeBmiq)` /
  `HorvathBmiqGoldStandard` (`EpigeneticsAnalyzer.Bmiq.cs`, §2.7); R-equivalent numerics in `StatisticsHelper`
  (`BetaLogDensities`, `BetaCdf`, `BetaQuantile`, `MinimizeBfgsR`, `MinimizeNelderMeadR`) and `RDefaultRandom`.
- `EpigeneticsAnalyzer.CalculateSkinBloodAge` / `CalculatePhenoAge`: built-in Horvath 2018 / Levine 2018 clocks
  (`EpigeneticsAnalyzer.SkinBloodClock.cs`, `EpigeneticsAnalyzer.PhenoAgeClock.cs`).
- `EpigeneticsAnalyzer.CalculatePhenotypicAge` / `CalculatePhenotypicMortalityScore` (`PhenotypicAgeBiomarkers`): clinical Phenotypic Age (§2.6).

### 5.2 Current Behavior

- No search/matching is performed, so the repository suffix tree is **not applicable** (this is a weighted
  sum over a dictionary, not occurrence finding).
- The Horvath multi-tissue coefficient table is built in; the parameterless overload computes age directly.
  The explicit overload still accepts caller coefficients for other clocks, and a null/empty coefficient
  table there is rejected rather than silently substituted.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Linear predictor `Y = intercept + Σ coef_i · β_i` over clock CpGs [3].
- Inverse calibration `F⁻¹`: `21·exp(Y)−1` for `Y < 0`, `21·Y + 20` otherwise, with adult.age = 20 [2].
- The published 353-CpG multi-tissue coefficient table and intercept (0.695507258), embedded verbatim from
  Additional file 3 [4] (cross-verified byte-identical against an independent mirror).

**Intentionally simplified:**

- (none)

**Not implemented:**

- (none) — BMIQ calibration, the calculator's optional normalisation step, is implemented (§2.7).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | 353-CpG coefficient table embedded | Resolved | Multi-tissue clock computes age directly; no caller table needed | resolved 2026-06-22 | Retrieved from Additional file 3 [4], cross-verified byte-identical (Evidence #5,#6) |
| 2 | Prior code used `exp(x)−1` single-branch transform and hard-coded example coefficients | Deviation (fixed) | Produced incorrect ages | fixed | Replaced with two-branch `anti.trafo` + published coefficients |
| 3 | Skin-&-blood and PhenoAge tables embedded | Resolved | All three published clocks compute directly | resolved | Tables verified against supplements, biolearn and pyaging (max diff 0 / 6e-8 relative, float32) |
| 4 | Missing clock CpGs silently contributed 0 (equals β = 0) in the built-in clocks | Deviation (fixed, B15 F30) | Ages biased by up to Σ|coef|; reference imputes `goldstandard2` or stops | fixed | `ClockMissingCpGHandling`; Horvath 2013 imputes gold standard by default |
| 5 | Clinical Phenotypic Age absent | Scope (added, B15 F31) | The target of DNAm PhenoAge was not computable | fixed | BioAge `orig` parameters; R-oracle-run |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `Y = 0` | age = 20.0 | Linear branch at boundary [2] |
| `Y < 0` | age = `21·exp(Y)−1` (< 20) | Exponential branch [2] |
| Empty methylation map, caller table (`Skip`) | age = `F⁻¹(intercept)` | No CpG contributions; intercept still applies [3] |
| Empty methylation map, built-in Horvath 2013 | age of the gold-standard profile (37.2063 y) | Every CpG is NA → `goldstandard2` [3][9] |
| NaN β in the built-in clocks | treated as missing (§2.5) | NA handling of the reference script [3] |
| CpG not in coefficient table | ignored | Only clock CpGs enter the sum [3] |
| null map / null coefficients | `ArgumentNullException` | Contract |
| empty coefficients | `ArgumentException` | Empty clock undefined |

### 6.2 Limitations

- Bocklandt 2011 is not available: the paper and patent US10435743B2 give the model form (EDARADD, EDARADD², NPTX2 on
  pyrosequencing percentages) but not the coefficients; a caller-supplied-coefficients overload covers it (§2.9).
- Weidner's third CpG is a pyrosequenced site next to the array probe cg17861230 (§2.9); DNAmTL, Lin and GrimAge tables were
  checked against two independent implementations because the journal supplements are not machine-reachable.
- Normalisation is opt-in (`normalizeBmiq`) and needs the whole array (the 21,368 gold-standard probes); the calculator's
  k-nearest-neighbour imputation across a cohort (`impute.knn`, used by `StepwiseAnalysis.R` for more than one sample) is
  not part of the single-sample API (a missing probe takes its gold-standard value, the script's single-sample path); the
  cohort path is `CalculateEpigeneticAgeCohort` / `ImputeKnn` (§2.8).
- Imputation hides a poor array: an age computed mostly from gold-standard means carries little information; check
  how many clock CpGs were measured (use `Throw` to reject incomplete profiles).
- Sesame medians come from biolearn's bundled file. Origin (traced 2026-12-26): biolearn does not document it, but the
  file equals `round(Blood$median, 3)` of the sesameData v1.17.1 `HM450.imputationDefault` resource (Bioconductor
  ExperimentHub EH8067, Zhou Lab; 2,000 blood arrays per probe; 486,425 / 486,425 rows), i.e. peripheral-blood medians
  on the 450K platform; which GEO arrays form the 2,000-sample set is not documented by sesameData. The clock papers do
  not publish reference means for skin & blood / PhenoAge. For EPIC data the sibling `EPIC.imputationDefault` table
  differs on the clock CpGs by 0.020 on average (max 0.357); biolearn applies the 450K vector to all arrays, as does
  this library by default; the EPIC table is embedded (R4-A8, `ClockReferencePlatform.Epic`; verified against biolearn
  `hybrid_impute` with that vector, e.g. single-sample skin & blood 2.5815 (450K) → 2.3208 (EPIC)). Both are replaceable
  via `referenceMeans`.
- Clinical Phenotypic Age is calibrated on adult NHANES III; no clamping of extreme inputs (finite, but not meaningful).
- The transform is biologically meaningful for realistic predictors; for extreme negative `Y` the formula
  approaches −1 (a mathematical artefact, not a biological age).

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var coefficients = new Dictionary<string, double>
{
    ["cg00000029"] = 0.0127,
    ["cg00000165"] = -0.0312,
    ["cg00000363"] = 0.0245,
};
var methylation = new Dictionary<string, double>
{
    ["cg00000029"] = 0.5,
    ["cg00000165"] = 0.8,
    ["cg00000363"] = 0.3,
};
// intercept 0.695507258 → Y = 0.684247258 → age = 21*Y + 20 = 34.369192418
double age = EpigeneticsAnalyzer.CalculateEpigeneticAge(methylation, coefficients, 0.695507258);
```

**Numerical walk-through:** `Y = 0.695507258 + 0.0127·0.5 + (−0.0312)·0.8 + 0.0245·0.3 = 0.684247258`;
`Y ≥ 0` → age `= 21·0.684247258 + 20 = 34.369192418` years.

**Built-in clock example:**

```csharp
// Uses the embedded Horvath 2013 353-CpG multi-tissue table + intercept 0.695507258.
var betas = new Dictionary<string, double> { ["cg00864867"] = 1.0 };
// Y = 0.695507258 + 1.59976405·1.0 = 2.295271308 → 21·Y + 20 = 68.200697468
double age = EpigeneticsAnalyzer.CalculateEpigeneticAge(betas);
```

**Reference-locked values (R oracle):** the deterministic profile `g1(i) = ((i·7919+13) mod 1000)/1000` over the
ordinally sorted 353 probes gives 3.1727621534818597 y (exponential branch); `g2(i) = ((i·31337+101) mod 1009)/1008`
gives 92.40752651977084 y; the gold-standard profile gives 37.206298507985167 y.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [EpigeneticsAnalyzer_CalculateEpigeneticAge_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_CalculateEpigeneticAge_Tests.cs) — covers `INV-01`..`INV-05`;
  [EpigeneticsAnalyzer_ClockReference_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_ClockReference_Tests.cs) — reference-locked ages of all three clocks, missing-CpG handling (`INV-06`), clinical Phenotypic Age (`INV-07`)
- Evidence: [EPIGEN-AGE-001-Evidence.md](../../../docs/Evidence/EPIGEN-AGE-001-Evidence.md)
- Related algorithms: [Methylation_Analysis](./Methylation_Analysis.md)

## 8. References

1. Horvath S. 2013. DNA methylation age of human tissues and cell types. Genome Biology 14:R115. https://doi.org/10.1186/gb-2013-14-10-r115
2. aldringsvitenskap/epigeneticclock. 2013-method reference R implementation, `horvath2013.R` (trafo / anti.trafo, adult.age = 20). https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/horvath2013.R
3. aldringsvitenskap/epigeneticclock. 2013-method reference R implementation, `StepwiseAnalysis.R` (predictedAge = anti.trafo(intercept + meth·coef)). https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/StepwiseAnalysis.R
4. Horvath S. 2013. Additional file 3 — 353-CpG `CoefficientTraining` table (intercept 0.695507258 + 353 weights), Genome Biology 14:R115. https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2013-14-10-r115/MediaObjects/13059_2013_3156_MOESM3_ESM.csv (cross-verified against https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/AdditionalFile3.csv)
5. perishky/meffonym. R package implementing DNA methylation clocks (independent anti.trafo confirmation). https://github.com/perishky/meffonym
6. Levine ME et al. 2018. An epigenetic biomarker of aging for lifespan and healthspan. Aging 10(4):573-591 (PMC5940111; Table 1, Methods) and its Supplement 1 (PDF: Gompertz model, mortality score → years, Table S1) and Supplementary Dataset 2 (513-CpG weights, intercept 60.664). https://doi.org/10.18632/aging.101414
7. Horvath S et al. 2018. Epigenetic clock for skin and blood cells applied to Hutchinson Gilford Progeria Syndrome and ex vivo studies. Aging 10(7):1758-1775, Supplementary Dataset 2 (391-CpG table, intercept −0.447119319). https://doi.org/10.18632/aging.101508
8. Kwon D, Belsky DW. 2021. BioAge R package, `phenoage_calc.R` (`orig = TRUE`: Levine's unrounded Phenotypic Age parameters). https://raw.githubusercontent.com/dayoonkwon/BioAge/master/R/phenoage_calc.R
9. aldringsvitenskap/epigeneticclock. `probeAnnotation21kdatMethUsed.csv` (`goldstandard2`). https://raw.githubusercontent.com/aldringsvitenskap/epigeneticclock/master/probeAnnotation21kdatMethUsed.csv ; pyaging 0.6 model files `horvath2013`, `skinandblood`, `dnamphenoage`, `phenoage` (huggingface.co/pyaging/…) and biolearn 0.9.1 `data/*.csv` (independent cross-checks).

## MCP exposure

MCP: `epigenetic_age` (`model` = custom / custom_linear / horvath2013 / skin_blood / phenoage, missing-CpG handling), `phenotypic_age`, `hybrid_impute_clock_matrix`, `bmiq_calibrate`, `horvath_anti_transform`, `impute_knn`, `epigenetic_age_cohort`.
