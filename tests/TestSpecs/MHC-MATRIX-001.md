# Test Specification: MHC-MATRIX-001

**Test Unit ID:** MHC-MATRIX-001
**Area:** Oncology
**Algorithm:** SMM / BIMAS Matrix pMHC Prediction
**Status:** ☑ Validated (Stage A ✅ / Stage B ✅ / CLEAN) — 2026-06-25
**Last Updated:** 2026-12-23 (B26 review: SMM scale corrected to IEDB `10^score`; audit round 1: bundled BIMAS 8-/9-mer tables for 33 alleles, IEDB SMM dump tool; see ONCO-MHC-001 TestSpec / Evidence)

> Independently re-validated under the two-stage protocol (see
> `docs/Validation/reports/MHC-MATRIX-001.md`). Matrix data: the **BIMAS 8-/9-mer tables of 33 alleles are bundled**
> (`LoadBundledBimasMatrix`, epytope 4.0.1, BSD-3-Clause; 41 tables) and checked against four independently
> published whole-peptide BIMAS scores. Still caller-supplied: BIMAS 10-mer tables (BLOCKED, sources tried are
> listed in the Evidence), alleles outside the 41 tables, and the IEDB SMM / SMMPMBEC matrices (NPOSL 3.0 copyleft,
> not embedded — owner decision; `iedb_smm_dump.py` + `LoadIedbSmmMatrix` let a user load their own copy).
> The unit has no own Evidence file; it shares `docs/Evidence/ONCO-MHC-001-Evidence.md`.

---

## 1. Evidence Summary

| # | Source | Confirms |
|---|--------|----------|
| 1 | Peters & Sette (2005), *BMC Bioinformatics* 6:132 (PMC1173087) | SMM = additive sum of position-specific contributions **plus a constant offset/intercept** (`H·w`, first column = 1). |
| 2 | IEDB `mhc_i` SMM reference code (`seqpredictor.py` `SMMMatrix`) + live IEDB API (2026-12-23) | `score = offset + Σ mat[aa][pos]`; `IC50 = math.pow(10, score)` nM (the additive model is fitted to log(IC50)). The earlier "log50k ⇒ 50000^(1−score)" row was the neural-network target transform and is withdrawn for SMM. |
| 3 | Parker, Bednarek & Coligan (1994), *J. Immunol.* 152(1):163–175 (PMID 8254189) + BIMAS docs | BIMAS T½ = final-constant × **product** of per-position coefficients (180 = 20 aa × 9 pos); unlisted residue = 1.00; running score init 1.0. |
| 4 | IEDB / Sette 1994 thresholds | IC50 < 50 nM strong, < 500 nM weak, else non-binder (strict). |
| 5 | epytope 4.0.1 (BSD-3-Clause) `Data/pssms/bimas/mat/*.py` + `PSSM.py` class `BIMAS` | the 41 BIMAS coefficient tables (8-/9-mers, 33 alleles) and the scoring formula `exp(Σ ln c + ln con)`; every value is exactly a 2-significant-digit decimal. |
| 6 | Shao, Liu & Yang (2020), *J Inflamm* 17:10, Table 1 (doi:10.1186/s12950-020-00240-w, CC0) | independent BIMAS scores of four HLA-A\*0201 9-mers: VLLLTTLLV 437.482, TLLVPAHLV 257.342, LLTTLLVPA 19.425, SVLLLTTLL 6.916. |
| 7 | IEDB package `mhc_i` (`LIAI_license.txt` = NPOSL 3.0) + IEDB web API | licence reading (copyleft, not embedded); the SMM / SMMPMBEC dump round trip: HLA-A\*02:01 9-mer SMM 50.95 / 2931.64 / 48.65, SMMPMBEC 51.46 / 2880.25 / 45.75. |

## 2. Canonical Method(s)

`PredictIc50Smm`, `PredictBindingHalfLifeBimas`, `PredictAndClassifySmm`, `LoadScoringMatrix`
(+ `LoadIedbSmmMatrix`, `LoadBundledBimasMatrix`, `GetBundledBimasAlleles`, `PmhcScoringMatrix` record, `SmmLogBase` const)

- **Source file:** `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs` (data: `Resources/bimas_hla_class1.tsv`, notice `Resources/BIMAS_NOTICE.txt`)
- **Test fixtures:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifyMhcBinding_Tests.cs` (rules, loaders, chain), `OncologyAnalyzer_BundledBimasMatrix_Tests.cs` (bundled tables, 59 tests), `OncologyAnalyzer_IedbSmmDump_Tests.cs` (opt-in `[Explicit]`, env `SEQERON_IEDB_SMM_DIR`, 7 tests)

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

Audit round 1 (2026-12-23), bundled BIMAS tables (oracle `tools/review/oracles/B26/bimas_tables.py`, standard library only):
41 tables, 7,220 coefficients + 41 constants, canonical-dump SHA-256 `b0fd5f28e28955071ed985e4f4da2fb666b57420fd8dbe40dfe67cf6b96c4359`
(147,719 bytes; resource `bimas_hla_class1.tsv` 150,173 bytes, sha256 `05b2a1b01d5b0d78fa4f85e372bdbb32fcb5032b63721c4a15fa702c60f7f9e5`);
A\*02:01 9-mer anchors (position 2 L 72, M 52, I 9.9, V 6.3, Q 7.3; position 9 V 14, L 4.3, I 2.1, T 1.5; constant 0.069);
whole-peptide scores NLVPMVATV 159.9696 (= 0.069·72·2.3·14), GILGFVFTL 550.926789732, VLLLTTLLV 437.48208, TLLVPAHLV 257.3424,
LLTTLLVPA 19.42488, SVLLLTTLL 6.916077 (the last four equal Shao 2020 Table 1 to its printed three decimals);
A\*01:01 VTEHDTLLY 562.5, B\*07:02 TPRVTGGGA 20, B\*27:05 RRKWRRWHL 6000, 8-mers B\*08:01 FLRGRAYG 0.8, B\*35:01 TPGPGVRY 40.

## 5. Validation Checklist (✅ all met)

- [x] Stage A: every source retrieved this session; SMM additive-sum-plus-offset + IC50 transform + BIMAS product confirmed against the publications.
- [x] Stage B: implementation traced; cross-check table recomputed vs code, all match.
- [x] Full unfiltered `dotnet test Seqeron.sln -c Debug` — Failed: 0 (Genomics 18756 passed), 0 warnings on changed file.
- [x] 4 tests added (multi-position additive sum + missing residue; non-AA; Weak band of chain; loader default constant).
- [x] Audit round 1 (2026-12-23): 59 bundled-table tests (hash of all values, inventory, Parker anchors, whole-peptide scores incl. four published ones, allele spellings, error contract, immutability, concurrency) and 7 opt-in IEDB dump tests added; documents corrected (no "paywalled / defunct / non-commercial / no cross-verifiable matrix" claims).
- [ ] Still absent (stated, not hidden): BIMAS 10-mer tables (BLOCKED A1-13), alleles outside the 41 tables, embedded IEDB SMM / SMMPMBEC matrices (owner decision), NetMHCpan-style trained models; "MHCflurry presentation / antigen-processing models" are not implemented yet.
- [x] Flipped `☐ → ☑` in `ALGORITHMS_CHECKLIST_V2.md` and the `docs/checklists/*.md`.
