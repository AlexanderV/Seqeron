# Provenance & Licence — published epigenetic-clock tables (R5-A7, retrieved 2026-12-30)

Files (all embedded resources of `Seqeron.Genomics.Annotation`; sha256 in parentheses):

| File | Content |
|------|---------|
| `published_clock_coefficients.csv` (`ae1d66e7…c2481`) | `clock,term,coefficient`: Hannum (71 CpGs), Weidner (3), Vidal-Bralo (8), Lin (99), PedBE (94), DNAmTL (140), Zhang elastic net (514); `(Intercept)` rows |
| `published_clock_450k_medians.csv` (`d072e9c1…`) | Sesame 450K blood medians of the 1,400 CpGs of those clocks and of GrimAge V1/V2 (default imputation reference of biolearn) |
| `published_clock_epic_medians.csv` | the same from `EPIC.imputationDefault` (1,391 of 1,400 are on the EPIC array) |
| `grimage_coefficients.csv` (`38747d7d…`) | GrimAge (V1) and GrimAge2 (V2): 8 / 10 DNAm surrogate models, Cox weights, calibration constants |
| `dunedinpace_model.csv` (`d354eedd…`), `dunedinpace_gold_standard_means.csv.gz` (`47663e68…`) | DunedinPACE: 173 weights, intercept, model means; 20,000 gold-standard probe means |

The generators are `tools/review/oracles/B15/otherclocks/gen_published_clocks.py`, `gen_grimage_dunedin.py`,
`sesame_medians_for_cpgs.R`; the checks against the reference implementations are listed in F182-F184 of
`docs/Validation/review-2026-09/B15.md`.

## Sources actually opened and what each table is

| Table | Primary source (opened) | Cross-check |
|-------|-------------------------|-------------|
| Hannum | Hannum G et al. (2013) *Mol Cell* 49:359, Supplementary Table S3, sheet `Model_PrimaryData` (`ars.els-cdn.com/content/image/1-s2.0-S1097276512008933-mmc2.xlsx`, sha256 `4ee9bf92…`): 71 markers, column `Coefficient`; the table has no intercept (0) | biolearn `Hannum.csv`: identical; pyaging `hannum`: max diff 7.6e-7 (float32), bias 0 |
| Weidner | Weidner CI et al. (2014) *Genome Biol* 15:R24, Results text: "Predicted age in years = 38.0 - 26.4 α - 23.7 β + 164.7 γ" (α cg02228185, β cg25809905, γ a pyrosequenced CpG upstream of cg17861230) | biolearn `Weidner.csv` + `sum + 38.0`; pyaging `weidner` (bias 38) |
| Vidal-Bralo | Vidal-Bralo L et al. (2016) *Front Genet* 7:126, Table 2 (multiple linear regression, `B` column, intercept 84.7), `frontiersin.org/articles/10.3389/fgene.2016.00126/full` | biolearn `VidalBralo.csv` + `sum + 84.7`; pyaging `vidalbralo` |
| PedBE | McEwen LM et al. (2019) *PNAS* 117:23329: the authors' `datcoefInteresting94.csv` and `PedBE.Md` (`raw.githubusercontent.com/kobor-lab/Public-Scripts/master/`, sha256 `8423ad8b…`): first row `(Intercept)` = -2.09734933574694, 94 coefficients, `anti.trafo(intercept + Σ coef·β)`, adult.age = 20 | biolearn `PEDBE.csv`: 94 coefficients identical, but biolearn uses the rounded intercept -2.1 (`anti_trafo(sum - 2.1)`); pyaging `pedbe` bias -2.0973494 |
| Zhang elastic net | Zhang Q et al. (2019) *Genome Med* 11:54: the authors' `en.coef` and `pred.R` (`raw.githubusercontent.com/qzhang314/DNAm-based-age-predictor/master/`, `en.coef` sha256 `c8096ead…`; repository licence CC BY 4.0): intercept 65.79295 and 514 coefficients | biolearn `Zhang2019.csv` identical; pyaging `zhangen` (bias 65.7929535) |
| Lin | Lin Q et al. (2016) *Aging* 8:394, Supplementary Table 1 (99-CpG model; the PMC / aging-us.com supplement is behind a captcha / HTTP 403 here, not opened) | two independent re-implementations agree: biolearn `Lin.csv` (full precision, row `intercept` = 12.2169841) and pyaging `lin` (float32, bias 12.2169838): max coefficient diff 1.5e-6 |
| DNAmTL | Lu AT et al. (2019) *Aging* 11:5895, Supplementary file (PMC6738410 `bin/aging-11-102173-s001..s004.xlsx` returned the PMC bot-check page, not opened) | biolearn `DNAmTL.csv` (140 CpGs + `intercept` 7.924780053) and pyaging `dnamtl` (bias 7.9247799): max diff 3.8e-8 |
| GrimAge V1 / V2 | Lu AT et al. (2019) *Aging* 11:303 / Lu AT et al. (2022) *Aging* 14:9484; the supplements are not reachable here (aging-us.com HTTP 403, PMC bot check) | biolearn `GrimAgeV1.csv` / `GrimAgeV2.csv` (sha256 `c787e6ec…` / `437290aa…`), validated end-to-end against biolearn's `GrimageModel` and pyaging `grimage` / `grimage2` (F184) |
| DunedinPACE | Belsky DW et al. (2022) *eLife* 11:e73420; the official R package `danbelsky/DunedinPACE` (`R/sysdata.rda` object `mPACE_Models`, sha256 `356f3c31…`, exported with `tools/review/oracles/B15/otherclocks/export_dunedinpace.R`): 173 weights, intercept -1.9498585554021499, `model_means` and the 20,000 `gold_standard_means` | biolearn `DunedinPACE.csv` (intercept rounded -1.949859) and `DunedinPACE_Gold_Means.csv`: identical to the sysdata values; pyaging `dunedinpace` |
| Sesame medians | sesameData v1.17.1 `HM450.imputationDefault` / `EPIC.imputationDefault`, `Blood$median` rounded to 3 decimals (R 4.3.3; `sesame_medians_for_cpgs.R`; origin and the 486,425/486,425 equality with biolearn's `sesame_450k_median.csv`: `sesame_450k_clock_medians.LICENSE.md`) | all 1,400 rows equal biolearn's `sesame_450k_median.csv` |

## Licences

* Hannum, Weidner, Vidal-Bralo, PedBE, Zhang, Lin, Lu 2019/2022: the coefficients are the published numerical
  results of the cited papers (facts reproduced for interoperability, attributed above). Weidner (Genome Biol, CC BY 2.0)
  and Vidal-Bralo (Front Genet, CC BY 4.0) are open access; the Zhang repository states CC BY 4.0.
* biolearn (source of the GrimAge, Lin and DNAmTL copies and the cross-check CSVs) is BSD-3-clause, Copyright (c) 2023
  The biolearn developers; its model gallery records for **PhenoAge, DNAmTL, GrimAge V1/V2** the usage note
  "For cosmetics or life insurance applications, contact UCLA TDG regarding licensing status. For all other commercial
  usage contact the Clock Foundation (https://clockfoundation.org/contact-us/)". The same restriction applies to the
  GrimAge and DNAmTL tables embedded here (the PhenoAge table was already embedded under F30).
* DunedinPACE: the official R package is GPL-3 (`DESCRIPTION`: `License: GPL-3 + file LICENSE`); the numeric
  tables are used as the model's published parameters with attribution (flag for the owner: GPL-3 for a data table
  taken from a GPL package).
* Sesame medians: Artistic-2.0 (sesameData), modified reduced copy as described in the two `sesame_*` notices.
