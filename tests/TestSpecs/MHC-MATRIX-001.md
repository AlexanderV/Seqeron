# Test Specification: MHC-MATRIX-001

**Test Unit ID:** MHC-MATRIX-001
**Area:** Oncology
**Algorithm:** SMM / BIMAS Matrix pMHC Prediction
**Status:** ☑ Validated (Stage A ✅ / Stage B ✅ / CLEAN) — 2026-06-25
**Last Updated:** 2026-12-23 (B26 review: SMM scale corrected to IEDB `10^score`; see ONCO-MHC-001 TestSpec / Evidence)

> Independently re-validated under the two-stage protocol (see
> `docs/Validation/reports/MHC-MATRIX-001.md`). The matrix is **caller-supplied** (no redistributable trained
> HLA matrix: BIMAS CGI defunct, Parker 1994 table paywalled, IEDB SMM non-commercial); validation targets the
> published scoring rules + the predict→classify chain, an acceptable documented boundary (ONCO-MHC-001).

---

## 1. Evidence Summary

| # | Source | Confirms |
|---|--------|----------|
| 1 | Peters & Sette (2005), *BMC Bioinformatics* 6:132 (PMC1173087) | SMM = additive sum of position-specific contributions **plus a constant offset/intercept** (`H·w`, first column = 1). |
| 2 | IEDB `mhc_i` SMM reference code (`seqpredictor.py` `SMMMatrix`) + live IEDB API (2026-12-23) | `score = offset + Σ mat[aa][pos]`; `IC50 = math.pow(10, score)` nM (the additive model is fitted to log(IC50)). The earlier "log50k ⇒ 50000^(1−score)" row was the neural-network target transform and is withdrawn for SMM. |
| 3 | Parker, Bednarek & Coligan (1994), *J. Immunol.* 152(1):163–175 (PMID 8254189) + BIMAS docs | BIMAS T½ = final-constant × **product** of per-position coefficients (180 = 20 aa × 9 pos); unlisted residue = 1.00; running score init 1.0. |
| 4 | IEDB / Sette 1994 thresholds | IC50 < 50 nM strong, < 500 nM weak, else non-binder (strict). |

## 2. Canonical Method(s)

`PredictIc50Smm`, `PredictBindingHalfLifeBimas`, `PredictAndClassifySmm`, `LoadScoringMatrix`
(+ `LoadIedbSmmMatrix`, `PmhcScoringMatrix` record, `SmmLogBase` const)

- **Source file:** `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs`
- **Test fixture:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifyMhcBinding_Tests.cs`

## 3. Contract / Invariants

- R: SMM IC50 = `10^(intercept + Σ contribution_i)` > 0 (score = log10 IC50 nM; a favourable residue has a NEGATIVE contribution); missing residue ⇒ +0 (additive identity).
- R: BIMAS T½ = `FinalConstant · ∏ coeff_i` ≥ 0; missing residue ⇒ ×1.0 (multiplicative identity).
- R: peptide length ≠ matrix rows / empty matrix ⇒ ArgumentException; null ⇒ ArgumentNullException.
- M: anchor (favorable residue) match ⇒ stronger binding (higher BIMAS T½ / lower SMM score and IC50).
- Chain: `PredictAndClassifySmm` = `ClassifyBindingAffinity(PredictIc50Smm(...))` (strong<50/weak<500).

## 4. Cross-check / Differential Oracle

Re-derived 2026-12-23 against the IEDB `mhc_i` reference code (`tools/review/oracles/B26/mhc_smm_oracle.py`,
verbatim port of `SMMMatrix.load_text_file` / `predict_peptide_list`) and the live IEDB API:
SMM score 0→1, 1→10, 2→100, 2.5→316.22776601683796, 3→1000; multi-pos "KAY" (intercept 2.05 + 0.30 + 0 + 0.25 = 2.60)
→10^2.6 = 398.1071705534973; real HLA-A*02:01 matrix scores 1.70711 / 3.46711 / 1.68711 → 50.95 / 2931.64 / 48.65 nM (IEDB API);
chain: intercept 3.0, "GILGFVFTL" Σ = −2.0 → 10 nM (Strong), poly-W → 1000 nM (NonBinder), score 2.0 → 100 nM (Weak);
BIMAS "LMV"×10→90, "AAA"×10→10, "LV"→20, "AA"→0.02, loader "LM"×10→60, no-CONST "LM"→6.0 (unchanged).

## 5. Validation Checklist (✅ all met)

- [x] Stage A: every source retrieved this session; SMM additive-sum-plus-offset + IC50 transform + BIMAS product confirmed against the publications.
- [x] Stage B: implementation traced; cross-check table recomputed vs code, all match.
- [x] Full unfiltered `dotnet test Seqeron.sln -c Debug` — Failed: 0 (Genomics 18756 passed), 0 warnings on changed file.
- [x] 4 tests added (multi-position additive sum + missing residue; non-AA; Weak band of chain; loader default constant).
- [x] Flipped `☐ → ☑` in `ALGORITHMS_CHECKLIST_V2.md` and the `docs/checklists/*.md`.
