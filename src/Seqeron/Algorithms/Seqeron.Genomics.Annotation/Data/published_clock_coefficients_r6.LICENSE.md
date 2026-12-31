# Provenance & Licence - further published epigenetic-clock tables (R6-A5, retrieved 2026-12-30)

Embedded resources of `Seqeron.Genomics.Annotation` (sha256 in parentheses); generators `tools/review/oracles/B15/otherclocks_r6/export_primary_r6.R`,
`gen_published_clocks_r6.py`, `gen_published_clocks_r6_oracle.py`; checks listed in F233-F237 of `docs/Validation/review-2026-09/B15.md`.

| File | Content |
|------|---------|
| `published_clock_coefficients_r6.csv` (`06d22e1d…`) | `clock,term,coefficient`: Bohlin 251, Knight 148, Lee control 546 / robust 558 / refined robust 395, Mayne 62, Zhang 2017 mortality score 10, DunedinPoAm38 46, HRSInCHPhenoAge 959, Ying AdaptAge 999 / CausAge 585 / DamAge 1089, EpiTOC1 385, StocH 353 / StocP 513 / StocZ 514, DNAmClockCortical 347 |
| `published_clock_reference_means_r6.csv` (`e1e48d0a…`) | DunedinPoAm38 model means; cortical-clock reference means (`Ref_DNAm_brain_values`) |
| `published_mitotic_clock_parameters.csv` (`7c5e56f6…`) | EpiTOC2 163 x (delta, beta0); MiAge 268 x (b, c, d) |
| `zhang_blup_coefficients.csv.gz` (`1b44215c…`) | Zhang 2019 BLUP predictor: intercept 91.15396 and 319,607 CpG weights |
| `published_clock_r6_450k_medians.csv` (`080b3180…`), `published_clock_r6_epic_medians.csv` (`4d7da0f6…`) | Sesame blood medians (3 decimals) of 6,913 CpGs of these clocks and of the earlier ones that `published_clock_450k_medians.csv` lacks; 6,641 are on the EPIC array |
| `published_clock_r6b_450k_medians.csv`, `published_clock_r6b_epic_medians.csv` | Sesame blood medians of the 18,986 (EPIC: 18,969) AltumAge / GP-age CpGs that the other median files lack |
| `altumage_model.pt`, `altumage_scaling.csv` | AltumAge: PyTorch state dict (20318 -> 32 x5 -> 1, BatchNorm, SELU; 2,958,229 B) and the per-CpG `center`, `scale` of 20,318 CpGs |
| `gpage_model_{10,30,71,a,b,c}.json.gz`, `gpage_sites.csv`, `gpage_alpha.csv.gz` | GP-age: the six trained Gaussian-process models (training matrix `X`, `Y`, RBF kernel variance / lengthscale, noise) as shipped by biolearn; the CpG order of each model; alpha = (K + (noise + 1e-8) I)^-1 Y computed from them (`gen_altumage_gpage_data.py`) |

## Sources actually opened

| Table | Primary source opened | Cross-check |
|-------|-----------------------|-------------|
| Zhang 2017 mortality score | Zhang Y et al. (2017) Nat Commun 8:14617, Supplementary Information PDF (`41467_2017_BFncomms14617_MOESM2261_ESM.pdf`, static-content.springer.com): the 10-CpG formula | biolearn `Zhang_10`, pyaging `zhangmortality`: equal |
| Knight | Knight AK et al. (2016) Genome Biol 17:206, Additional file 3: intercept 41.72579759 (biolearn rounds it to 41.7, pyaging 41.7258; the primary value is used) | biolearn `Knight.csv`, pyaging `knight`: coefficients equal |
| DunedinPoAm38 | the authors' R package `danbelsky/DunedinPoAm38` (`R/sysdata.rda`, object `mPOA_Models`: 46 probes, intercept -0.0692980470852994, model means; GPL-2, "research use only"; `PoAmProjector.R`) | biolearn, pyaging `dunedinpoam38` |
| DNAmClockCortical | Shireby G et al. (2020) Brain 143:3763, authors' repository `gemmashireby/CorticalClock`: `CorticalClockCoefs.txt` (347 CpGs), `Ref_DNAm_brain_values.rdat` | biolearn `DNAmClockCortical.csv` |
| EpiTOC1 / EpiTOC2 | Teschendorff AE (2020) Genome Med 12:56, authors' repository `aet21/EpiMitClocks` `data/dataETOC3.rda` (epiTOC1 385 CpGs; epiTOC2 163 x (delta, beta0)) and `R/epiTOC1.R`, `R/epiTOC2.R` | biolearn `EpiTOC2Model` |
| MiAge | Youn A, Wang S (2018) Oncotarget 9:3 ; the 268 (b, c, d) of `perishky/meffonym` `inst/miage/coefs.csv`, optimiser of `R/miage.r` (equal to biolearn's CSV to 1e-15) | biolearn `MiAgeModel` |
| Zhang BLUP | Zhang Q et al. (2019) Genome Med 11:54, `qzhang314/DNAm-based-age-predictor` `blup.coef` and `pred.R` (repository licence CC BY 4.0) | pyaging `zhangblup` |
| Bohlin, Lee x3, Mayne, HRSInCHPhenoAge, Ying x3, StocH / P / Z | not reachable as primary data here: Bohlin's supplement lists CpGs only; aging-us.com (Lee, Ying) and tandfonline.com (Mayne) return HTTP 403; the PC-Clocks repository holds no coefficient file; the Stoc* models were published as R objects | two independent re-implementations agree: biolearn CSV (BSD-3) and pyaging weights (MIT), max difference 3.6e-6 (pyaging stores float32) |
| AltumAge | the authors' repository `rsinghlab/AltumAge` (LICENSE: MIT, "Copyright (c) 2025 Lucas Paulo de Lima Camillo"; fetched from raw.githubusercontent.com); weights and scaling as shipped in biolearn 0.10.1 (`AltumAge.pt`, `AltumAge.csv`; BSD-3) | forward pass of the unmodified biolearn `AltumAgeModel` (torch), equal to float32 precision |
| GP-age | Varshavsky M et al. (2023) Cell Rep Methods 3:100638 (cell.com returns HTTP 403); the six trained models as redistributed by biolearn 0.10.1 (BSD-3, `GP-age_model_*.json.zip`, gzip files); the prediction formula from GPy 1.13.2 sources (`GPRegression`, `ExactGaussianInference`, `RBF`; BSD-3) | numpy / scipy reproduction of GPy's `predict` (GPy 1.13 does not import under numpy 2.5) |
| Sesame medians | sesameData v1.17.1 `HM450.rda` (`58972b9d…`), `EPIC.rda` (`2013fa19…`), `Blood$median` rounded to 3 decimals (Artistic-2.0) | the 5,889 CpGs also in biolearn `sesame_450k_median.csv` are equal |

## OrganAge (not embedded: BLOCKED)

biolearn's `OrganAge` models are linear models of **plasma protein levels measured with the Olink platform** (inputs: NPX values of ~3,000 / 1,500 proteins and
`olink3000_deviations.csv` / `olink1500_deviations.csv` standardisation), not DNA-methylation clocks; the data type is outside the methylation unit (no CpG input
exists to feed `CalculateEpigeneticAge`). The source publication (Oh HS et al., medRxiv preprint) returned HTTP 403 and its licence could not be verified, so the
coefficients are not redistributed.

## Licences

Published numerical results of the cited papers (attributed). biolearn 0.10.1: BSD-3-Clause (Copyright Bio-Learn contributors). pyaging 0.6.6: MIT. AltumAge repository: MIT. GPy: BSD-3-Clause.
`qzhang314/DNAm-based-age-predictor`: CC BY 4.0. `DunedinPoAm38`: GPL-2 with a research-use-only notice (the 46 weights and model means are data of the
published model; the code is not copied). `EpiMitClocks`, `CorticalClock`, `meffonym` data are the published model parameters of the cited papers; their code was only run.
Clock names of Horvath-lab clocks are the property of their authors; Seqeron redistributes no proprietary software.
