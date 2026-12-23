# Test Specification: ONCO-MRD-001

**Test Unit ID:** ONCO-MRD-001
**Area:** Oncology
**Algorithm:** Minimal (Molecular) Residual Disease Detection — tumor-informed panel-level ctDNA MRD call
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-22

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Reinert et al. (2019), JAMA Oncol 5(8):1124–1131 | 1 | https://pubmed.ncbi.nlm.nih.gov/31070691/ (DOI:10.1001/jamaoncol.2019.0528) | 2026-06-15 |
| 2 | Natera Signatera analytical-validation white paper (2020) | 3 | https://www.natera.com/wp-content/uploads/2020/11/Oncology-Clinical-A-personalized-tumor-informed-approach-to-detect-molecular-residual-disease-SGN_SR_WP.pdf | 2026-06-15 |
| 3 | Wan et al. (2020), Sci Transl Med 12(548):eaaz8084 (INVAR/IMAF) | 1 | https://www.science.org/doi/10.1126/scitranslmed.aaz8084 | 2026-06-15 |
| 4 | Tumor-informed ctDNA MRD review, Table 1 (quotes Reinert/Signatera rule) | 4 | https://pmc.ncbi.nlm.nih.gov/articles/PMC9265001/ | 2026-06-15 |
| 5 | Avanzini et al. (2020), Sci Adv 6(50):eabc4308 (Poisson distributed mutant genomes; the closed form is from [2] and US 11,085,084) | 1 | DOI:10.1126/sciadv.abc4308 | 2026-06-15 |
| 6 | INVAR2 reference implementation (nrlab-CRUK), detectionFunctions.R / generalisedLikelihoodRatioTest.R | 3 | https://github.com/nrlab-CRUK/INVAR2 | 2026-06-23 |
| 7 | López-Ratón et al. (2014), J. Stat. Softw. 61(8) (OptimalCutpoints, `MaxSpSe`) | 3 | https://doi.org/10.18637/jss.v061.i08 | 2026-12-22 |
| 8 | Silverman (1986), Density Estimation for Statistics and Data Analysis (Gaussian kernel eq. 2.2a, bandwidth eq. 3.31) | 1 | https://ned.ipac.caltech.edu/level5/March02/Silverman/paper.pdf | 2026-06-24 |
| 9 | R `bw.nrd0` / `density` (Silverman's rule; Gaussian kernel; `adjust`) | 3 | https://stat.ethz.ch/R-manual/R-devel/library/stats/html/bandwidth.html ; .../density.html ; source https://raw.githubusercontent.com/wch/r-source/trunk/src/library/stats/R/bandwidths.R | 2026-06-24 |

### 1.2 Key Evidence Points

1. Tumor-informed MRD tracks up to **16** patient-specific somatic SNVs selected from tumor WES — Signatera white paper.
2. A plasma sample is **MRD/ctDNA-positive when ≥ 2 of the tracked variants are detected**; < 2 ⇒ negative — PMC9265001 Table 1 (verbatim, quoting Reinert 2019).
3. Panel-level Poisson detection probability `p = 1 − e^(−n·f·m)` (n=genome equivalents, f=VAF, m=tracked mutations) — Signatera white paper Figure 2; reuses ONCO-CTDNA-001 `CtDnaDetectionProbability`.
4. ctDNA burden summarized as the **integrated (depth-weighted) mutant allele fraction (IMAF)** across tracked loci — Wan 2020.
5. **INVAR background subtraction + AF-weighted GLRT** (caller supplies per-locus background `e`): per-read mixture `q = AF·(1−e)·p + (1−AF)·e·p + e·(1−p)`; log-likelihood, one row per read (`DP = 1`), `Σ[M·log(q)+(R−M)·log(1−q)]/ΣR`; EM for `p̂` (init 0.01, 200 iters); detection statistic `LR = logL(p̂)−logL(0)` — INVAR2 `calc_log_likelihood` / `estimate_p_EM` / `calc_likelihood_ratio`.
6. **IMAFv2** = depth-weighted mean over mutation contexts of `max(0, pooled VAF − background)` — INVAR2 `calculateIMAFv2`.
7. Zero background replaced by `1/BACKGROUND_DP`; only loci with tumour AF > 0 are informative — INVAR2 `doMain`.
8. **Fragment-size profile** `P0`/`P1`: R `density()` on the length counts (weights `count/Σcount`, `bw.nrd0`·adjust, 512 points on `[min−0.5, max+0.5]`), interpolated and integrated over each integer bin, not renormalised — INVAR2 `estimate_real_length_probability`; adjust 0.03 (script) or 0.25 (pipeline).
9. EM result worse than `p = 0` ⇒ grid search — INVAR2 `calc_likelihood_ratio_with_RL`.
10. Detection cut-off from controls — INVAR2 `cutPointGLRT` with OptimalCutpoints `MaxSpSe`.

### 1.3 Documented Corner Cases

- Exactly 1 variant detected ⇒ MRD-negative (below the ≥2 threshold) — PMC9265001/Reinert 2019.
- 0 variants detected ⇒ MRD-negative.
- Empty marker panel ⇒ undefined (no loci to interrogate) — invalid input.

### 1.4 Known Failure Modes / Pitfalls

1. Tracking ≤ 8 markers compromises sensitivity at ≤ 0.1% VAF (calling rule unaffected) — Signatera white paper.
2. Per-locus signal must exceed background; loci with no alt reads do not count as detected — Wan 2020.
3. Without per-locus background subtraction, a flat read pool counts background errors as ctDNA signal; without AF weighting, low-SNR loci dilute the statistic — INVAR2 motivation.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `DetectMRD(plasmaVariants, positivityThreshold, minSupportingReads)` | OncologyAnalyzer | Canonical | Panel-level ≥2 rule; reports detected count, IMAF, Poisson p |
| `TrackVariantsOverTime(timepoints, ...)` | OncologyAnalyzer | Canonical | Longitudinal per-timepoint MRD status + first-positive timepoint |
| `EstimateInvarSignal(loci, detectionThreshold)` | OncologyAnalyzer | Canonical | INVAR background-subtracted, AF-weighted GLRT: IMAFv2, ML `p̂`, LR, detection call |
| `IntegratedMutantAlleleFractionV2(loci)` | OncologyAnalyzer | Canonical | Background-subtracted, depth-weighted aggregate (IMAFv2) |
| `EstimateInvarSignalWithSize(molecules, sizeProfile, detectionThreshold)` | OncologyAnalyzer | Canonical | INVAR fragment-size-weighted GLRT (with-RL): ML `p̂`, LR, detection call |
| `FragmentSizeProfile(mutantCounts, normalCounts, …)` (ctor) | OncologyAnalyzer.FragmentSizeProfile | Convenience | Unsmoothed histogram `COUNT/TOTAL` (not used by INVAR2) |
| `FragmentSizeProfile.FromKernelDensity(mutantCounts, normalCounts, bandwidth, bandwidthAdjust, …)` | OncologyAnalyzer.FragmentSizeProfile | Canonical | INVAR2 size profile (R `density`, integrated per bin) |
| `FragmentSizeProfile.ExcludeSampleMutantMolecules(counts, molecules)` | OncologyAnalyzer.FragmentSizeProfile | Canonical | Leave-one-out counts |
| `EstimateContextBackgrounds(observations)` | OncologyAnalyzer | Canonical | Background rate per mutation class and trinucleotide |
| `IsInvarContaminationRisk(loci, afThreshold)` | OncologyAnalyzer | Canonical | Sample unusable as control |
| `ScoreInvarControl(molecules, profile, …)` | OncologyAnalyzer | Canonical | Control scores (1 + bootstrap resamples) |
| `CalibrateInvarDetectionThreshold(patients, controls, minReads)` | OncologyAnalyzer | Canonical | Detection cut-off |
| `FilterInvarPileup(records, options)` | OncologyAnalyzer | Canonical | Pileup record filters and multiallelic blacklist (INVAR2 `createMutationsTable.R`) |
| `MatchFragmentSizesToPileup(loci, seed, …)` | OncologyAnalyzer | Canonical | Fragment lengths resampled to the pileup counts (INVAR2 `equaliseSizeCounts`) |
| `SelectInvarMolecules(reads)` | OncologyAnalyzer | Canonical | One read per molecule (INVAR2 `doMain`) |
| `CallInvarSamples(patientScores, controlScores, …)` | OncologyAnalyzer | Canonical | Final call per sample (INVAR2 `getIFPatientData`) |
| `SuppressOutlierLoci(loci, α, afThreshold, maxMutantReads)` | OncologyAnalyzer | Canonical | INVAR patient-specific outlier suppression (Bonferroni binomial test) |
| `EstimateLocusBackground(controlObservations, controlProportion, maxBgAf)` | OncologyAnalyzer | Canonical | Control-derived per-locus background error + locus-noise verdict |
| `PassesBothStrandsFilter(altF, altR)` | OncologyAnalyzer | Canonical | INVAR both-strands filter |
| `IsVariantDetected(variant, minSupportingReads)` | OncologyAnalyzer | Internal | Per-locus presence (alt reads ≥ min) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | MRD-positive ⟺ DetectedVariantCount ≥ positivityThreshold (default 2) | Yes | PMC9265001 Table 1 / Reinert 2019 |
| INV-2 | 0 ≤ DetectedVariantCount ≤ TrackedVariantCount | Yes | counting |
| INV-3 | IMAF ∈ [0, 1] and equals Σalt / Σtotal over tracked loci | Yes | Wan 2020 |
| INV-4 | Panel Poisson p = 1 − e^(−n·f·m) ∈ [0, 1], non-decreasing in m | Yes | white paper Fig 2 |
| INV-5 | TrackVariantsOverTime preserves timepoint order; FirstPositiveIndex = earliest positive (or −1) | Yes | longitudinal monitoring (Reinert 2019) |
| INV-6 | IMAFv2 ≥ 0; a context with VAF ≤ background contributes 0 | Yes | INVAR2 calculateIMAFv2 (pmax(0,·)) |
| INV-7 | Pure-background sample ⇒ p̂ ≈ 0 and LR ≈ 0 (not detected) | Yes | INVAR2 GLRT (synthetic dataset inj=0) |
| INV-8 | LR monotone non-decreasing in injected ctDNA signal | Yes | INVAR2 GLRT (synthetic dataset) |
| INV-9 | AF-weighted LR ≥ flat-pooled (mean-AF) LR on same data | Yes | INVAR2 GLRT (AF-weighting dataset) |
| INV-10 | Short-tumour-fragment size-weighted LR ≥ no-size LR on same molecules | Yes | INVAR2 calc_likelihood_ratio_with_RL (size dataset) |
| INV-11 | Flat size profile (P1==P0) ⇒ size-weighted LR == no-size LR | Yes | INVAR2 with-RL (size factor cancels) |
| INV-12 | A locus whose mutant-read count exceeds the null binomial tail (≤ Bonferroni α/n) is flagged outlier | Yes | INVAR2 repolish |
| INV-13 | Estimated background = Σ(ALT_F+ALT_R)/Σ DP over controls; locus-noise pass ⟺ signalFrac < proportion AND bg < maxBg | Yes | INVAR2 createLociErrorRateTable |
| INV-14 | BothStrands pass ⟺ (ALT_F>0 AND ALT_R>0) OR no alt reads | Yes | INVAR2 BOTH_STRANDS.PASS |
| INV-15 | Size masses ≥ 0, sum to the share of reads inside the window, and are unimodal around a single observed mode | Yes | Silverman 1986 (Gaussian kernel ∫K=1, smooth single bump) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | 2 of 3 detected | panel of 3 markers, 2 with alt reads | MRD-positive, DetectedVariantCount=2 | PMC9265001 Table 1 |
| M2 | 1 of 3 detected | only 1 marker has alt reads | MRD-negative, DetectedVariantCount=1 | PMC9265001 Table 1 |
| M3 | 0 of 3 detected | no marker has alt reads | MRD-negative, DetectedVariantCount=0 | PMC9265001 Table 1 |
| M4 | 3 of 3 detected | all markers have alt reads | MRD-positive, DetectedVariantCount=3 | PMC9265001 Table 1 |
| M5 | TrackedVariantCount | panel of 16 markers reported | TrackedVariantCount=16 | Signatera white paper |
| M6 | IMAF worked example | loci (3,200),(1,150),(0,180) | IMAF = 4/530 = 0.0075471698…; detected=2; positive | Wan 2020 (IMAF) |
| M7 | Panel Poisson p, m=16 | n=1000, f=0.001, m=16 ⇒ λ=16 | p = 1−e^(−16) = 0.9999998874648253 | white paper Fig 2 |
| M8 | Longitudinal status | 4 timepoints det=[0,1,2,3] | status=[neg,neg,pos,pos]; FirstPositiveIndex=2 | Reinert 2019 (serial) |
| M9 | IMAFv2 two loci above bg | (50,1000,bg0.01),(20,1000,bg0.01) | IMAFv2 = (0.04·1000+0.01·1000)/2000 = 0.025 | INVAR2 calculateIMAFv2 |
| M10 | IMAFv2 locus below bg | second locus VAF 0.005 < bg 0.01 | contributes 0 ⇒ IMAFv2 = 0.02 | INVAR2 pmax(0,·) |
| M11 | IMAFv2 pure background | every VAF == bg | IMAFv2 = 0 | INVAR2 (subtraction removes noise) |
| M12 | GLRT pure background | 50 loci, M=1/1000, e=0.001, AF=0.4 | p̂ = 3.2757e-5, LR = −8.4847e-8; not detected | INVAR2 GLRT (inj=0) |
| M13 | GLRT recovers 1% | 50 loci, M=5/1000, AF=0.4, e=0.001 | p̂ = 0.01002004, LR = 0.00405521 per read; detected | INVAR2 GLRT (inj=0.01) |
| M14 | GLRT recovers 5% | 50 loci, M=21/1000, AF=0.4 | p̂ = 0.05010020, LR = 0.04413652 per read; detected | INVAR2 GLRT (inj=0.05) |
| M15 | GLRT monotonicity | M/locus=[1,5,5,9,21] | LR non-decreasing; endpoints ≈0 and 0.04413652 | INVAR2 GLRT (dataset) |
| M16 | AF weighting boosts LR | mixture AF{0.5,0.05}, inj 0.008 | weighted LR 0.00132784 > flat LR 0.00095607 | INVAR2 GLRT (AF-weighting dataset) |
| M17 | Size weighting boosts LR | 200 mols, short tumour frags, AF 0.4, e 0.002 | size LR = 0.19691792427890276, p̂ = 0.12042621132507245; size LR > no-size LR | INVAR2 calc_likelihood_ratio_with_RL (size dataset) |
| M18 | Flat profile = no-size | same mols, P1==P0 | size-weighted LR == no-size LR | INVAR2 with-RL (cancellation) |
| M19 | Outlier flagged & removed | 9×(1/1000) + 1×(50/1000), AF 0.4, e 0.001 | clean tail 0.6323…, planted tail 3.726e-66 ≤ 0.05/9 ⇒ planted is outlier, clean are not | INVAR2 repolish |
| M20 | Outlier removal recovers signal | drop planted locus | kept = 9 loci; IMAFv2 = 0 (clean = background); inflated before removal | INVAR2 repolish + calculateIMAFv2 |
| M21 | Background = pooled control AF | 20 controls, 2 alt/1000 each | BACKGROUND_AF = 40/20000 = 0.002 (= injected) | INVAR2 createLociErrorRateTable |
| M22 | Locus-noise clean passes | 20 controls, signal in 1 (1 alt) | bg 5e-5, signalFrac 0.05 ⇒ LOCUS_NOISE.PASS true | INVAR2 createLociErrorRateTable |
| M23 | Recurrent signal fails | signal in 5/20 | signalFrac 0.25 ≥ 0.1 ⇒ LOCUS_NOISE.PASS false | INVAR2 createLociErrorRateTable |
| M24 | High background fails | 1 control, 250 alt/1000 | bg 0.0125 ≥ 0.01 ⇒ LOCUS_NOISE.PASS false | INVAR2 createLociErrorRateTable |
| M25 | Both-strands filter | (3,2),(3,0),(0,4),(0,0) | true, false, false, true | INVAR2 BOTH_STRANDS.PASS |
| K1 | explicit bandwidth, half of the reads outside the window | lengths 100, 200; h=0.5; window 99..101 | 0.0786710, 0.3413051, 0.0786710 (not renormalised) | original INVAR2 R code |
| K2 | cohort profiles, smoothing 0.03 and 0.25 | 111 lengths, 9 probe lengths, both profiles | R values within 1e-6 | original INVAR2 R code |
| K3 | KDE unimodal | one dominant length 130, h=8 | strictly increasing to 130, strictly decreasing after | Silverman (smooth single Gaussian bump) |
| K4 | KDE smooths sparse bins | counts {120,170}, h=6 | unobserved 122 gets positive KDE weight > discrete uniform fall-back | INVAR2 estimate_real_length_probability (smoothing) |
| K6 | KDE drives with-RL GLRT | KDE short-tumour vs long-normal profiles | size-weighted LR > no-size LR | INVAR2 calc_likelihood_ratio_with_RL (with KDE P0/P1) |

Added by review B25 (reference: original INVAR2 R code, `tools/review/oracles/B25/mrd_invar2_oracle.R`):

| ID | Test method | Behaviour locked |
|----|-------------|------------------|
| M26 | `IntegratedMutantAlleleFractionV2_LociOfOneContext_ArePooledBeforeSubtraction` | pooling per mutation context, outlier filter |
| M27 | `EstimateInvarSignal_ZeroBackgroundWithDepth_MatchesInvar2` | `1/BACKGROUND_DP` |
| M28 | `EstimateInvarSignal_MixedDepths_MatchesInvar2PerReadStatistic` | mean per read |
| M29 | `EstimateInvarSignal_FilteredLoci_AreIgnored`, `EstimateInvarSignal_ZeroStatistic_NotDetected` | filter flags, score 0 |
| M30 | `EstimateInvarSignalWithSize_OnlyWeighMutants_MatchesInvar2` | `onlyWeighMutants` |
| M31 | `EstimateInvarSignalWithSize_EmNotConverged_UsesGridSearch` | grid search |
| M32 | `EstimateInvarSignalWithSize_ZeroBackground_UsesBackgroundDepthAndIgnoresOrder` | order independence |
| M33 | `EstimateInvarSignalWithSize_KernelProfile_MatchesInvar2` (8) | profile + likelihood end to end, leave-one-out |
| M34 | `SuppressOutlierLoci_MatchesInvar2Repolish` (7) | estimate, weights, threshold, edge cases |
| M35 | `EstimateLocusBackground_RepeatedSampleId_CountsDistinctSamples`, `EstimateLocusBackground_NoControlCoverage_DoesNotPass` | `n_distinct`, NaN |
| M36 | `EstimateContextBackgrounds_MatchesInvar2` | background per class and trinucleotide |
| M37 | `IsInvarContaminationRisk_PooledFractionAboveThreshold` | contamination rule |
| M38 | `CalibrateInvarDetectionThreshold_MatchesInvar2CutPoint`, `CalibrateInvarDetectionThreshold_ZeroControls_UsesTinyThreshold` | cut-off |
| M39 | `ScoreInvarControl_FirstScoreIsTheSample_OthersAreResamples` | control scores |
| K7–K12 | `FromKernelDensity_DefaultSmoothing_IsInvar2Default`, `FromKernelDensity_LengthOutsideWindow_LowersTotalMass`, `FromKernelDensity_NoMolecules_Throws`, `ExcludeSampleMutantMolecules_SubtractsMutantMoleculesOnly` | size profile |
| M40 | `CallInvarSamples_Cohort_MatchesInvar2`, `CallInvarSamples_ContaminationLimitOne_KeepsAllControls`, `CallInvarSamples_DeepPatients_CalibratesOnDeepControlsOnly` | ADJUSTED_IMAF, DETECTED, SPECIFICITY, LOW_SENSITIVITY (`mrd_invar2_calls_oracle.R`; file `OncologyAnalyzer_InvarSampleCalls_Tests.cs`) |
| M41 | `FilterInvarPileup_MatchesInvar2` (5) | records kept and blacklist under script, pipeline and three other settings (`mrd_invar2_pileup_oracle.R`; file `OncologyAnalyzer_InvarPileup_Tests.cs`) |
| M42 | `FilterInvarPileup_VerdictNamesTheFailedFilter`, `FilterInvarPileup_OneAlternateAllele_IsNeverMultiallelic` | reason per record, `n() > 1` |
| M43 | `MatchFragmentSizesToPileup_MatchingCounts_AreInvar2Reads`, `SelectInvarMolecules_KeepsEverySecondRead_AsInvar2`, `SelectInvarMolecules_UsesPassingLociAndKeepsRates` | reads and molecules without random choice (`mrd_invar2_size_sampling_oracle.R`) |
| M44 | `MatchFragmentSizesToPileup_UnequalCounts_SampleLikeInvar2`, `MatchFragmentSizesToPileup_SeedAndWindow` | selection frequencies with and without replacement; seed; length window |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | threshold=1 | single detected variant with threshold 1 | MRD-positive | parameterized threshold |
| S2 | threshold=3, 2 detected | stricter threshold | MRD-negative | parameterized threshold |
| S3 | minSupportingReads=3 | locus with 2 alt reads not counted | detected excludes it | per-variant presence cutoff |
| S4 | all-negative timeline | det=[0,0,0] | all neg; FirstPositiveIndex=−1 | INV-5 |
| S5 | detectionThreshold gates | LR 0.004055 vs thresholds 0 and 0.005 | detected at 0, not detected at 0.005 | specificity knob |
| S6 | zero background | e=0, clear signal | LR finite, p̂>0, detected | INVAR2 replaces a zero rate |
| S7 | no sized scores | `CallInvarSamples_NoSizedScores_UsesScoresWithoutSize` | unsized verdicts unchanged and decisive | library convention |
| K5 | automatic bandwidth, sparse counts | adjust 0.3 and 1.5 | R values within 1e-6 | original INVAR2 R code |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | null panel | DetectMRD(null) | ArgumentNullException | validation |
| C2 | empty panel | DetectMRD(empty) | ArgumentException | validation |
| C3 | invalid threshold | positivityThreshold < 1 | ArgumentOutOfRangeException | validation |
| C4 | null timepoints | TrackVariantsOverTime(null) | ArgumentNullException | validation |
| C5 | impossible read counts | alt < 0, total < 0, alt > total in markers and INVAR loci | ArgumentException | validation |
| C6 | impossible strand counts | a strand < 0 or ALT_F + ALT_R > DP | ArgumentException | validation |
| C7 | IMAFv2 no coverage | locus depth 0 | IMAFv2 = 0 | validation |
| C8 | IMAFv2 null | IntegratedMutantAlleleFractionV2(null) | ArgumentNullException | validation |
| C9 | EstimateInvarSignal null | EstimateInvarSignal(null) | ArgumentNullException | validation |
| C10 | no informative locus | all tumour AF = 0 | ArgumentException | validation |
| C11 | negative threshold | detectionThreshold < 0 | ArgumentOutOfRangeException | validation |
| C12 | tumour AF > 1 | AF = 1.5 | ArgumentOutOfRangeException | validation |
| C13 | background ≥ 1 | e = 1.0 | ArgumentOutOfRangeException | validation |
| C14 | size: null molecules | EstimateInvarSignalWithSize(null, profile) | ArgumentNullException | validation |
| C15 | size: null profile | EstimateInvarSignalWithSize(mols, null) | ArgumentNullException | validation |
| C16 | size: no informative molecule | all AF = 0 | ArgumentException | validation |
| C17 | outlier: null loci | SuppressOutlierLoci(null) | ArgumentNullException | validation |
| C18 | outlier: empty loci | SuppressOutlierLoci(empty) | ArgumentException | validation |
| C19 | outlier: invalid α | α = 0 | ArgumentOutOfRangeException | validation |
| C20 | background: null controls | EstimateLocusBackground(null) | ArgumentNullException | validation |
| C21 | background: empty controls | EstimateLocusBackground(empty) | ArgumentException | validation |
| C22 | KDE: null counts | FromKernelDensity(null, …) / (…, null) | ArgumentNullException | validation |
| C23 | KDE: invalid params | bandwidth 0 / adjust 0 / maxLength<minLength | ArgumentOutOfRangeException | validation |
| C24 | KDE: single observed length | one length, count 100 | every probability 0 (INVAR2 `length(counts) > 1` guard) | validation |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- Initial unit: 16 tests for `DetectMRD` / `TrackVariantsOverTime` in `OncologyAnalyzer_DetectMRD_Tests.cs`. ctDNA primitives tested in `OncologyAnalyzer_CtDnaAnalysis_Tests.cs` (ONCO-CTDNA-001), reused for the Poisson model.
- 2026-06-23 INVAR extension: no prior tests for `EstimateInvarSignal` / `IntegratedMutantAlleleFractionV2` — all new (M9–M16, S5–S6, C7–C13).
- 2026-06-23 residual closure: no prior tests for `EstimateInvarSignalWithSize` / `SuppressOutlierLoci` / `EstimateLocusBackground` / `PassesBothStrandsFilter` — all new (M17–M25, C14–C21).
- 2026-06-24 KDE smoothing: no prior tests for `FragmentSizeProfile.FromKernelDensity` — all new (K1–K6, C22–C24).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new unit |
| M2 | ❌ Missing | new unit |
| M3 | ❌ Missing | new unit |
| M4 | ❌ Missing | new unit |
| M5 | ❌ Missing | new unit |
| M6 | ❌ Missing | new unit |
| M7 | ❌ Missing | new unit |
| M8 | ❌ Missing | new unit |
| S1 | ❌ Missing | new unit |
| S2 | ❌ Missing | new unit |
| S3 | ❌ Missing | new unit |
| S4 | ❌ Missing | new unit |
| C1 | ❌ Missing | new unit |
| C2 | ❌ Missing | new unit |
| C3 | ❌ Missing | new unit |
| C4 | ❌ Missing | new unit |
| M9–M16 | ❌ Missing | INVAR extension (GLRT / IMAFv2) |
| S5–S6 | ❌ Missing | INVAR extension |
| C7–C13 | ❌ Missing | INVAR extension (validation) |
| M17–M25 | ❌ Missing | residual closure (size / outlier / background / both-strands) |
| C14–C21 | ❌ Missing | residual closure (validation) |
| K1–K6 | ❌ Missing | KDE smoothing (FromKernelDensity) |
| C22–C24 | ❌ Missing | KDE smoothing (validation) |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_DetectMRD_Tests.cs` — all cases for this unit.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `OncologyAnalyzer_DetectMRD_Tests.cs` | canonical | see §4 |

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
| 9 | S1 | ❌ Missing | implemented | ✅ Done |
| 10 | S2 | ❌ Missing | implemented | ✅ Done |
| 11 | S3 | ❌ Missing | implemented | ✅ Done |
| 12 | S4 | ❌ Missing | implemented | ✅ Done |
| 13 | C1 | ❌ Missing | implemented | ✅ Done |
| 14 | C2 | ❌ Missing | implemented | ✅ Done |
| 15 | C3 | ❌ Missing | implemented | ✅ Done |
| 16 | C4 | ❌ Missing | implemented | ✅ Done |
| 17 | M9 | ❌ Missing | implemented | ✅ Done |
| 18 | M10 | ❌ Missing | implemented | ✅ Done |
| 19 | M11 | ❌ Missing | implemented | ✅ Done |
| 20 | M12 | ❌ Missing | implemented | ✅ Done |
| 21 | M13 | ❌ Missing | implemented | ✅ Done |
| 22 | M14 | ❌ Missing | implemented | ✅ Done |
| 23 | M15 | ❌ Missing | implemented | ✅ Done |
| 24 | M16 | ❌ Missing | implemented | ✅ Done |
| 25 | S5 | ❌ Missing | implemented | ✅ Done |
| 26 | S6 | ❌ Missing | implemented | ✅ Done |
| 27 | C7 | ❌ Missing | implemented | ✅ Done |
| 28 | C8 | ❌ Missing | implemented | ✅ Done |
| 29 | C9 | ❌ Missing | implemented | ✅ Done |
| 30 | C10 | ❌ Missing | implemented | ✅ Done |
| 31 | C11 | ❌ Missing | implemented | ✅ Done |
| 32 | C12 | ❌ Missing | implemented | ✅ Done |
| 33 | C13 | ❌ Missing | implemented | ✅ Done |
| 34 | M17 | ❌ Missing | implemented | ✅ Done |
| 35 | M18 | ❌ Missing | implemented | ✅ Done |
| 36 | M19 | ❌ Missing | implemented | ✅ Done |
| 37 | M20 | ❌ Missing | implemented | ✅ Done |
| 38 | M21 | ❌ Missing | implemented | ✅ Done |
| 39 | M22 | ❌ Missing | implemented | ✅ Done |
| 40 | M23 | ❌ Missing | implemented | ✅ Done |
| 41 | M24 | ❌ Missing | implemented | ✅ Done |
| 42 | M25 | ❌ Missing | implemented | ✅ Done |
| 43 | C14 | ❌ Missing | implemented | ✅ Done |
| 44 | C15 | ❌ Missing | implemented | ✅ Done |
| 45 | C16 | ❌ Missing | implemented | ✅ Done |
| 46 | C17 | ❌ Missing | implemented | ✅ Done |
| 47 | C18 | ❌ Missing | implemented | ✅ Done |
| 48 | C19 | ❌ Missing | implemented | ✅ Done |
| 49 | C20 | ❌ Missing | implemented | ✅ Done |
| 50 | C21 | ❌ Missing | implemented | ✅ Done |
| 51 | K1 | ❌ Missing | implemented (exact Φ-derived bin integral) | ✅ Done |
| 52 | K2 | ❌ Missing | implemented | ✅ Done |
| 53 | K3 | ❌ Missing | implemented | ✅ Done |
| 54 | K4 | ❌ Missing | implemented | ✅ Done |
| 55 | K5 | ❌ Missing | implemented | ✅ Done |
| 56 | K6 | ❌ Missing | implemented | ✅ Done |
| 57 | C22 | ❌ Missing | implemented | ✅ Done |
| 58 | C23 | ❌ Missing | implemented | ✅ Done |
| 59 | C24 | ❌ Missing | implemented | ✅ Done |

**Total items:** 59
**✅ Done:** 59 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `DetectMRD_TwoOfThreeDetected_PositiveCall` |
| M2 | ✅ Covered | `DetectMRD_OneOfThreeDetected_NegativeCall` |
| M3 | ✅ Covered | `DetectMRD_ZeroDetected_NegativeCall` |
| M4 | ✅ Covered | `DetectMRD_ThreeOfThreeDetected_PositiveCall` |
| M5 | ✅ Covered | `DetectMRD_SixteenMarkers_ReportsTrackedCount` |
| M6 | ✅ Covered | `DetectMRD_ImafWorkedExample_DepthWeightedMeanVaf` |
| M7 | ✅ Covered | `DetectMRD_PanelDetectionProbability_PoissonM16` |
| M8 | ✅ Covered | `TrackVariantsOverTime_RisingSignal_FirstPositiveAtIndexTwo` |
| S1 | ✅ Covered | `DetectMRD_ThresholdOne_SingleDetectedIsPositive` |
| S2 | ✅ Covered | `DetectMRD_ThresholdThree_TwoDetectedIsNegative` |
| S3 | ✅ Covered | `DetectMRD_MinSupportingReadsThree_LowSupportNotDetected` |
| S4 | ✅ Covered | `TrackVariantsOverTime_AllNegative_FirstPositiveMinusOne` |
| C1 | ✅ Covered | `DetectMRD_NullPanel_Throws` |
| C2 | ✅ Covered | `DetectMRD_EmptyPanel_Throws` |
| C3 | ✅ Covered | `DetectMRD_InvalidThreshold_Throws` |
| C4 | ✅ Covered | `TrackVariantsOverTime_NullTimepoints_Throws` |
| M9 | ✅ Covered | `IntegratedMutantAlleleFractionV2_TwoLociAboveBackground_DepthWeightedSubtractedMean` |
| M10 | ✅ Covered | `IntegratedMutantAlleleFractionV2_LocusBelowBackground_ContributesZero` |
| M11 | ✅ Covered | `IntegratedMutantAlleleFractionV2_PureBackground_Zero` |
| M12 | ✅ Covered | `EstimateInvarSignal_PureBackground_NotDetectedAndZeroFraction` |
| M13 | ✅ Covered | `EstimateInvarSignal_InjectedOnePercent_RecoversFractionAndDetects` |
| M14 | ✅ Covered | `EstimateInvarSignal_InjectedFivePercent_RecoversFraction` |
| M15 | ✅ Covered | `EstimateInvarSignal_RisingSignal_LikelihoodRatioMonotoneIncreasing` |
| M16 | ✅ Covered | `EstimateInvarSignal_AfWeighting_HigherLikelihoodRatioThanFlatPooling` |
| S5 | ✅ Covered | `EstimateInvarSignal_HighDetectionThreshold_WeakSignalNotDetected` |
| S6 | ✅ Covered | `EstimateInvarSignal_ZeroBackground_FiniteAndDetects` |
| C7 | ✅ Covered | `IntegratedMutantAlleleFractionV2_NoCoverage_Zero` |
| C8 | ✅ Covered | `IntegratedMutantAlleleFractionV2_Null_Throws` |
| C9 | ✅ Covered | `EstimateInvarSignal_NullLoci_Throws` |
| C10 | ✅ Covered | `EstimateInvarSignal_NoInformativeLocus_Throws` |
| C11 | ✅ Covered | `EstimateInvarSignal_NegativeThreshold_Throws` |
| C12 | ✅ Covered | `EstimateInvarSignal_TumourAfAboveOne_Throws` |
| C13 | ✅ Covered | `EstimateInvarSignal_BackgroundRateAtOne_Throws` |
| M17 | ✅ Covered | `EstimateInvarSignalWithSize_ShortTumourFragments_HigherLikelihoodRatioThanNoSize` |
| M18 | ✅ Covered | `EstimateInvarSignalWithSize_FlatProfile_NoSizeAdvantage` |
| M19 | ✅ Covered | `SuppressOutlierLoci_PlantedHighSignalLocus_FlaggedAndRemoved` |
| M20 | ✅ Covered | `SuppressOutlierLoci_RemovingOutlier_RecoversCleanSignal` |
| M21 | ✅ Covered | `EstimateLocusBackground_CleanControls_RecoversInjectedErrorRate` |
| M22 | ✅ Covered | `EstimateLocusBackground_CleanLocus_PassesNoiseFilter` |
| M23 | ✅ Covered | `EstimateLocusBackground_RecurrentSignal_FailsNoiseFilter` |
| M24 | ✅ Covered | `EstimateLocusBackground_HighBackgroundAf_FailsNoiseFilter` |
| M25 | ✅ Covered | `PassesBothStrandsFilter_StrandSupport_MatchesInvarRule` |
| C14 | ✅ Covered | `EstimateInvarSignalWithSize_NullMolecules_Throws` |
| C15 | ✅ Covered | `EstimateInvarSignalWithSize_NullProfile_Throws` |
| C16 | ✅ Covered | `EstimateInvarSignalWithSize_NoInformativeMolecule_Throws` |
| C17 | ✅ Covered | `SuppressOutlierLoci_Null_Throws` |
| C18 | ✅ Covered | `SuppressOutlierLoci_Empty_Throws` |
| C19 | ✅ Covered | `SuppressOutlierLoci_InvalidAlpha_Throws` |
| C20 | ✅ Covered | `EstimateLocusBackground_Null_Throws` |
| C21 | ✅ Covered | `EstimateLocusBackground_Empty_Throws` |
| K1 | ✅ Covered | `FromKernelDensity_ExplicitBandwidth_MatchesInvar2AndIsNotRenormalised` |
| K2 | ✅ Covered | `FromKernelDensity_CohortCounts_MatchInvar2` |
| K3 | ✅ Covered | `FromKernelDensity_SingleMode_IsUnimodalAroundTheMode` |
| K4 | ✅ Covered | `FromKernelDensity_SparseHistogram_SmoothsMassOntoEmptyBins` |
| K5 | ✅ Covered | `FromKernelDensity_AutoBandwidth_MatchesInvar2` |
| K6 | ✅ Covered | `FromKernelDensity_UsedInWithSizeGlrt_ShortTumourFragmentsRaiseLikelihood` |
| C22 | ✅ Covered | `FromKernelDensity_NullCounts_Throws` |
| C23 | ✅ Covered | `FromKernelDensity_InvalidParameters_Throws` |
| C24 | ✅ Covered | `FromKernelDensity_SingleLength_HasZeroProbability` |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Per-variant "detected" = alt reads ≥ minSupportingReads (default 1); panel-level ≥2 rule is source-exact. Threshold is a tunable parameter. | DetectMRD per-locus detection |
| 2 | Zero background without a known depth ⇒ one error in the informative sample depth (INVAR2 always knows `BACKGROUND_DP`). | EstimateInvarSignal, EstimateInvarSignalWithSize, SuppressOutlierLoci |

---

## 7. Open Questions / Decisions

1. The INVAR paper does not give every formula; the INVAR2 reference implementation (nrlab-CRUK/INVAR2) is the specification of the INVAR methods, and its original R code is the test oracle.
2. Parameter defaults are those of the INVAR2 functions/scripts; the differing `nextflow.config` values are named in the XML docs.
3. The kernel profile uses the corrected kernel lattice of R ≥ 4.4; R ≤ 4.3 gives densities about 0.1 % higher.
