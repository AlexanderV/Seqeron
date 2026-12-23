# Validation Report: MHC-MATRIX-001 — SMM / BIMAS Matrix pMHC Prediction

- **Validated:** 2026-06-25; re-validated 2026-12-23 (B26 review and audit round 1)   **Area:** Oncology
- **Canonical method(s):** `OncologyAnalyzer.PredictIc50Smm`, `PredictBindingHalfLifeBimas`, `PredictAndClassifySmm`, `LoadScoringMatrix`, `LoadIedbSmmMatrix`, `LoadBundledBimasMatrix`, `GetBundledBimasAlleles` (+ `PmhcScoringMatrix` record, `SmmLogBase`)
- **Stage A verdict:** ✅ PASS (re-sourced 2026-12-23)
- **Stage B verdict:** ✅ PASS
- **State:** ✅ CLEAN for what is implemented (BIMAS 8-/9-mer tables bundled; SMM / BIMAS scoring rules; loaders). The items listed under "What is still absent" are stated boundaries, not hidden defects.
- **Evidence:** this unit has no Evidence file of its own; it shares `docs/Evidence/ONCO-MHC-001-Evidence.md`. Companion report: `docs/Validation/reports/ONCO-MHC-001.md`.

## Current state

| Part | State |
|---|---|
| SMM transform | `IC50 = 10^(offset + Σ contributions)` nM — the IEDB `mhc_i` reference code (`seqpredictor.py` `SMMMatrix`) and the live IEDB API agree; Peters & Sette 2005 fit log(IC50). (The `50000^(1 − score)` transform is the neural-network target scale, not the SMM scale.) |
| BIMAS scoring | `T½ = final constant · ∏ coefficient_i`, unlisted residue = 1.0 (Parker, Bednarek & Coligan 1994; NIH BIMAS scoring documentation). |
| BIMAS coefficient tables | **Bundled**: 41 tables (8 eight-mers and 33 nine-mers) for 33 HLA alleles (A 9, B 20, C 4) from epytope 4.0.1 (BSD-3-Clause), 7,220 coefficients + 41 constants, resource `Resources/bimas_hla_class1.tsv` (150,173 bytes, sha256 `05b2a1b01d5b0d78fa4f85e372bdbb32fcb5032b63721c4a15fa702c60f7f9e5`), notice `Resources/BIMAS_NOTICE.txt`. API `LoadBundledBimasMatrix(allele, peptideLength)` and `GetBundledBimasAlleles()`. |
| Verification of the bundled tables | SHA-256 of the canonical dump of all 7,261 values (`b0fd5f28e28955071ed985e4f4da2fb666b57420fd8dbe40dfe67cf6b96c4359`, 147,719 bytes) locked in a test; every value is exactly a decimal with at most 2 significant digits (distance to epytope's ln values 4.95e-12); A\*02:01 anchors (position 2: L 72, M 52, I 9.9, V 6.3, Q 7.3; position 9: V 14, L 4.3, I 2.1, T 1.5; constant 0.069); whole-peptide scores against the epytope formula; **four independently published BIMAS scores** (Shao, Liu & Yang 2020, *J Inflamm* 17:10, Table 1) reproduced: VLLLTTLLV 437.482, TLLVPAHLV 257.342, LLTTLLVPA 19.425, SVLLLTTLL 6.916. |
| IEDB SMM / SMMPMBEC matrices | **Not embedded** (the package licence is NPOSL 3.0, copyleft on distributed copies and conversions; embedding is an owner decision — exact reading of §1(a)/(b)/(c), §5, §17(a)/(d) in the Evidence file). Loader `LoadIedbSmmMatrix` exists; the tool `tools/review/oracles/B26/iedb_smm_dump.py` converts a user's own IEDB package copy; an opt-in `[Explicit]` test (`SEQERON_IEDB_SMM_DIR`) checked all 268 SMM and 270 SMMPMBEC matrices of IEDB_MHC_I-3.1.7 against `seqpredictor.py` and the HLA-A\*02:01 9-mer against the IEDB web API (SMM 50.95 / 2931.64 / 48.65 nM, SMMPMBEC 51.46 / 2880.25 / 45.75 nM). |

## What is still absent (stated precisely)

- **BIMAS 10-mer tables** — BLOCKED (A1-13). Sources tried: `www-bimas.cit.nih.gov` and `bimas.dcrt.nih.gov` (HTTP 502 through the proxy), `web.archive.org` (refused by the egress policy), Parker 1994 at `journals.aai.org` / `jimmunol.org` (403 Cloudflare), Semantic Scholar (no open-access copy), the PMC table page (browser-check page), epytope 4.0.1 and `master` (8- and 9-mers only; raw GitHub 404 for `A_0201_10.py`, `B_0702_10.py`, `A_0101_10.py`), WebSearch for a 10-mer coefficient table (none found).
- **Alleles outside the 41 tables** — `LoadBundledBimasMatrix` throws `ArgumentException` naming the bundled set; no fallback to a "similar" allele.
- **IEDB SMM / SMMPMBEC matrices** — not embedded (owner decision, above).
- **NetMHCpan-style trained models** — not implemented. (The ported MHCflurry 2.0 affinity network is a separate part of ONCO-MHC-001; MHCflurry presentation / antigen-processing models are **not implemented yet**; MHCflurry is Apache-2.0 with open weights, so this is not a licence barrier.)

## Stage A — Description

### Sources opened
- **Peters & Sette (2005), *BMC Bioinformatics* 6:132** (CC BY 2.0) — SMM prediction is the linear model `H·w`, "the first column of each row is set to 1, which serves as a constant offset"; the model is fitted to log(IC50). Confirms `score = offset + Σ_i contribution_i`.
- **IEDB `mhc_i` package IEDB_MHC_I-3.1.7** (`seqpredictor.py` class `SMMMatrix`; `generate_cpickle.py`; matrices read with a restricted unpickler) and the **live IEDB API** — `score = offset; score += mat[aa][pos]; IC50 = math.pow(10, score)`; HLA-A\*02:01 9-mer SLYNTVATL 50.95, SYFPEITHI 2931.64, GILGFVFTL 48.65 nM.
- **Parker, Bednarek & Coligan (1994), *J. Immunol.* 152(1):163–175 (PMID 8254189)** — abstract and the BIMAS scoring documentation: "theoretical binding stability was calculated by multiplying together the corresponding coefficients"; running score 1.0, unlisted residue 1.00, then the final constant. The paper's full text and the BIMAS server were **not** opened in the 2026-12-23 round (403 / 502).
- **epytope 4.0.1** wheel (sha256 `5c7a94222f2d1a189a1a0baf990f794b108e7937a8cba7064d23a3c0203b3c12`): the 41 table files, `PSSM.py` class `BIMAS`, METADATA and `LICENSE.txt` (BSD-3-Clause) — values parsed with `ast.literal_eval` only.
- **Shao, Liu & Yang (2020)**, Table 1 (CC0) — independent BIMAS whole-peptide scores (above).
- **IEDB / Sette 1994 thresholds** — IC50 < 50 nM strong, < 500 nM weak (strict).

### Cross-check (independent, not code echoes)
| Method | Input | Expected |
|---|---|---|
| SMM | score 0 / 1 / 2 / 2.5 / 3 | 1 / 10 / 100 / 316.22776601683796 / 1000 nM |
| SMM | "KAY", intercept 2.05 + 0.30 + 0 + 0.25 = 2.60 | 10^2.6 = 398.1071705534973 nM |
| SMM (real matrix) | HLA-A\*02:01 9-mer, offset 5.08211: SLYNTVATL / SYFPEITHI / GILGFVFTL | 50.9460 / 2931.6357 / 48.6530 nM (IEDB API 50.95 / 2931.64 / 48.65) |
| SMMPMBEC (real matrix) | HLA-A\*02:01 9-mer, offset 5.08043 | 51.4553 / 2880.25 / 45.7541 nM (IEDB API 51.46 / 2880.25 / 45.75) |
| SMM chain | intercept 3.0, "GILGFVFTL" Σ = −2.0; poly-W; score 2.0 | 10 nM Strong; 1000 nM NonBinder; 100 nM Weak |
| BIMAS (toy) | "LMV" const 10, 2·3·1.5; "AAA"; "LV" 5·4; "AA" 0.1·0.2; loader "LM" | 90; 10; 20; 0.02; 60 (no CONST: 6.0) |
| BIMAS A\*02:01 | NLVPMVATV | 0.069 · 72 · 2.3 · 14 = 159.9696 (epytope formula 159.96960000215304) |
| BIMAS A\*02:01 | GILGFVFTL / SLYNTVATL / SYFPEITHI / IVGAETFYV | 550.926789732 / 157.227264 / 0.01233099 / 330.032934 |
| BIMAS A\*02:01 (published) | VLLLTTLLV / TLLVPAHLV / LLTTLLVPA / SVLLLTTLL | 437.48208 / 257.3424 / 19.42488 / 6.916077 (Shao 2020: 437.482 / 257.342 / 19.425 / 6.916) |
| BIMAS other alleles | A\*01:01 VTEHDTLLY; B\*07:02 TPRVTGGGA; B\*27:05 RRKWRRWHL; 8-mers B\*08:01 FLRGRAYG, B\*35:01 TPGPGVRY | 562.5; 20; 6000; 0.8; 40 (epytope formula, 1e-9) |

**Stage A verdict: ✅ PASS.** All formulas, constants and edge conventions match the cited sources; the bundled tables are checked against the epytope reference values and an independent publication.

## Stage B — Implementation

### Code path reviewed
`src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs`:
- `PmhcScoringMatrix` record, `LoadScoringMatrix` (generic `RESIDUE=VALUE` / `CONST=VALUE` loader), `LoadIedbSmmMatrix` (IEDB file layout).
- `PredictBindingHalfLifeBimas`: `score = 1.0`; `score *= coeff` (missing → 1.0); `score · FinalConstant`. `PredictIc50Smm`: `score = FinalConstant`; `+= value` (missing → 0); `Math.Pow(10, score)`. `PredictAndClassifySmm` chains `ClassifyBindingAffinity(PredictIc50Smm(...))`. `ValidateMatrixAgainstPeptide`: empty-matrix and length-mismatch guards.
- New region "Bundled BIMAS coefficient tables": `GetBundledBimasAlleles`, `LoadBundledBimasMatrix` (length check first; allele spelling normalised — `HLA-A*02:01`, `A*02:01`, `HLA-A0201`, `A_0201`, lower case, `:01:01` suffixes, `Cw` = `C`; unknown allele or missing length → `ArgumentException` with the bundled set), `LoadBimasTables` (lazy and thread-safe through `Lazy<T>`, strict resource parsing, immutable `ReadOnlyCollection` / `ReadOnlyDictionary` rows shared between calls).
- `LimitationPolicy.Enforce("ONCO-MHC-001")` still runs inside both predictors: Strict mode rejects scoring with a bundled matrix too; the test assembly runs Permissive.

### Allele names that needed mapping (epytope file stems)
`B_40_9` (a two-digit group table with coefficients different from `B_4001_9`) is exposed as `HLA-B*40`; `B_0401_9` keeps epytope's label `HLA-B*04:01` (not an IMGT/HLA allele; the NIH label could not be read). All other stems map `X_NNNN_L` → `HLA-X*NN:NN`.

### Test-quality audit (HARD gate)
- Fixture `OncologyAnalyzer_ClassifyMhcBinding_Tests.cs` (classification, rules, loaders, chain; 71 tests) is unchanged apart from the 2026-12-23 re-sourcing.
- New fixture `OncologyAnalyzer_BundledBimasMatrix_Tests.cs` (59 tests): hash of all values, inventory, non-standard labels, per-table shape/range, Parker anchors, whole-peptide scores (exact product 1e-12 and epytope formula 1e-9), four published scores (within 0.0005), spellings, errors (exact exception types, parameter names, messages), immutability, concurrency.
- New opt-in fixture `OncologyAnalyzer_IedbSmmDump_Tests.cs` (7 tests, `[Explicit]`, `SEQERON_IEDB_SMM_DIR`): dumped matrices load and reproduce `seqpredictor.py`; HLA-A\*02:01 anchors reproduce the IEDB API.
- Oracles (standard library only): `tools/review/oracles/B26/bimas_tables.py`, `tools/review/oracles/B26/iedb_smm_dump.py`, `tools/review/oracles/B26/mhc_smm_oracle.py`.

**Stage B verdict: ✅ PASS.**

## History

- 2026-06-25: first validation. Matrix was treated as caller-supplied, with the statements "BIMAS CGI defunct, Parker 1994 paywalled, IEDB SMM non-commercial" and an SMM transform `50000^(1 − score)` with `SmmIc50Base = 50000`.
- 2026-12-23 (B26 review): the SMM transform was corrected to `10^score` (the `50000^(1 − x)` scale belongs to the neural predictors).
- 2026-12-23 (audit round 1): the "no redistributable, cross-verifiable matrix" statement was found wrong for BIMAS and withdrawn; the 41 BIMAS tables were bundled and checked; the IEDB licence claim "incompatible with MIT" was replaced by the exact NPOSL 3.0 reading (copyleft, owner decision); the dump tool and opt-in test were added; stale documents were corrected.
