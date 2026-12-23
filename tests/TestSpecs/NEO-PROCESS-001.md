# Test Specification: NEO-PROCESS-001

**Test Unit ID:** NEO-PROCESS-001
**Area:** Oncology
**Algorithm:** Class-I antigen processing: TAP transport efficiency (Peters 2003 matrix, NetCTL / NetCTLpan / IEDB rules), proteasomal cleavage (ProteaSMM constitutive / immuno matrices; caller-supplied per-residue cleavage scores for NetChop), the NetCTL / NetCTLpan weighted combined score, the IEDB processing / total score, and the MHCflurry 2.0 antigen-processing Conv1D network (caller-supplied weights). Gap item 48.
**Status:** ☐ In Progress (phase U3: spec only, no production code, no tests yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. Evidence: `docs/Evidence/NEO-PROCESS-001-Evidence.md` (S1..S9, H1..H6, D1/D2, assumptions 1..6). Oracles: `tools/review/oracles/B31/neo_process_oracle.py` (NetCTL 1.1 / NetCTLpan 1.1 / NetChop 3.1 from `IEDB_NetChop-3.0.tar.gz` md5 85df8026..., IEDB processing API, epytope 4.0.1 matrices) and `tools/review/oracles/B31/neo_process_mhcflurry_oracle.py` (mhcflurry 2.5.45, torch 2.16.0+cpu, numpy 2.5.5, Python 3.13.18; weights `models_class1_presentation.20200611` sha256 6193efee...102e).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | Larsen et al. (2005) NetCTL, Eur J Immunol 35:2295 (full text opened) | 1 | https://doi.org/10.1002/eji.200425811 | 2026-12-23 |
| S2 | Stranzl et al. (2010) NetCTLpan, Immunogenetics 62:357 (open PMC text) | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC2875469 | 2026-12-23 |
| S3 | NetCTL 1.2 service documentation (weights, threshold) | 2 | https://services.healthtech.dtu.dk/services/NetCTL-1.2/ | 2026-12-23 |
| S4 | IEDB_NetChop-3.0: original NetCTL 1.1 / NetCTLpan 1.1 / NetChop 3.1 executables, shipped example `test.out`, README | 3 | https://downloads.iedb.org/tools/netchop/3.0/ | 2026-12-23 |
| S5 | IEDB MHC-I processing tool: documentation and API outputs | 2 / 3 | https://tools.iedb.org/processing/help/ ; https://tools.iedb.org/main/tools-api/ | 2026-12-23 |
| S6 | epytope 4.0.1 (BSD-3-Clause) matrices `smmtap_9`, `proteasmm_i_10`, `proteasmm_c_10` | 3 | https://pypi.org/project/epytope/4.0.1/ | 2026-12-23 |
| S7 | Doennes and Kohlbacher (2005) Protein Sci 14:2132 | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC2279325 | 2026-12-23 |
| S8 | O'Donnell, Rubinsteyn, Laserson (2020) MHCflurry 2.0 (bioRxiv full text) | 1 | https://www.biorxiv.org/content/10.1101/2020.03.28.013714v2 ; https://doi.org/10.1016/j.cels.2020.06.010 | 2026-12-23 |
| S9 | mhcflurry 2.5.45 source + 2020 weights (original tool) | 3 | https://pypi.org/project/mhcflurry/2.5.45/ | 2026-12-23 |

Not reachable (not cited): Peters 2003 full text (abstract only), Nielsen 2005, Kesmir 2002, Tenzer 2005 (see Evidence "Sources not reachable").

### 1.2 Key Evidence Points

1. TAP: Peters 2003 matrix, 9 x 20; score = `alpha * (m1[a1] + m2[a2] + m3[a3]) + m9[a_last]` with alpha = 0.2, any length >= 8 (N-terminal three residues and the C-terminal residue); NetCTL sign = -(raw), so high = efficient; value = mean(peptide, one-residue N-extended precursor) — S1, S2, S4 pt 3-4, H1-H3.
2. Missing precursor (peptide at protein position 1): NetCTLpan uses the peptide alone; NetCTL 1.1 gives the missing residue the value 0 — S4 pt 2, 4, H3. The IEDB service differs (D1) and is not followed.
3. Cleavage: per-residue C-terminal cleavage score of the peptide's last residue (NetChop C-term 3.0 for NetCTLpan) — S2 pt 4, S4 pt 4.
4. Combined: `wMhc*mhc + wCleavage*cleavage + wTap*tap`; NetCTL weights (1, 0.1, 0.05), NetCTLpan (1, 0.225, 0.025) — S1 pt 1-2, S2 pt 1, S3, S4 pt 1-2, H4.
5. ProteaSMM score = constant + sum of the 10 window entries (P6..P4'), immuno constant 1.23437, constitutive 1.03283 — S5 pt 3, S6 pt 2, H5.
6. IEDB: `processing = proteasome + TAP(log10)`, `total = processing + (-log10 IC50 nM)` — S5 pt 3, H6.
7. MHCflurry processing: layout, forward pass, Keras weight order, heterogeneous ensemble, mean ensemble — S8 pt 1-4, S9 pt 1-6.

### 1.3 Documented Corner Cases

Protein N-terminus (policy), windows leaving the protein, 8-mers, rounding of printed outputs, 3 deviations of the IEDB service (D1 N-terminus, D2 C-terminus, unrounded matrix), peptide length 1 in the MHCflurry max-pool, empty / long / short flanks, unknown letters and lower case in the MHCflurry encoder, peptide length 0 or > 15 — Evidence "Documented Corner Cases".

### 1.4 Known Failure Modes / Pitfalls

1. Using the weight sets with components of another scale (S1 pt 2): weights are bound to NetChop-style 0..1 cleavage values.
2. Dividing the MHCflurry flank average by the flank length instead of the full sequence length (S9 pt 2).
3. Reading one hyperparameter set for all 8 released networks (S9 pt 2, Evidence corner 11).
4. Applying TF 'same' padding rules to even kernels (S9 pt 5): refused.
5. Treating the IEDB `tap_score` as the NetCTL value without dividing by ln 10 (S5 pt 3).

---

## 2. Canonical Methods Under Test

Proposed public API of the NEW files `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/AntigenProcessing.cs` (matrix models and combined score) and `AntigenProcessing.Mhcflurry.cs` (Conv1D network; same namespace `Seqeron.Genomics.Oncology`; both owned by B31; additive; the B26 files are not touched). Every XML summary carries "research-grade, alpha, not for clinical or diagnostic use" and cites S1/S2 (TAP, combined), S5/S6 (ProteaSMM, IEDB), S8/S9 (MHCflurry). Matrix literals carry the epytope BSD-3-Clause notice in a file header comment. Exceptions: `ArgumentNullException` (null), `ArgumentException` (empty, residue outside `ACDEFGHIKLMNPQRSTVWY` after upper-casing, wrong array shape), `ArgumentOutOfRangeException` (length, index, non-finite or negative numbers), `NotSupportedException` (even kernel, unknown activation), `InvalidDataException` (malformed model directory).

```csharp
public enum ProteasomeType { Constitutive, Immuno }
public enum TapPrecursorPolicy { PeptideOnly /* NetCTLpan */, ZeroPad /* NetCTL 1.1 */ }
public readonly record struct ProcessingWeights(double Mhc, double Cleavage, double Tap)
{ public static ProcessingWeights NetCtl { get; }     // (1.0, 0.1, 0.05)
  public static ProcessingWeights NetCtlPan { get; } } // (1.0, 0.225, 0.025)
public readonly record struct ProcessedPeptide(int Start /*0-based*/, string Peptide, double Mhc, double Cleavage, double Tap, double Combined);
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `const double TapNTerminalWeight = 0.2`; `const int TapMinPeptideLength = 8`, `TapMaxPeptideLength = 14`; `const int ProteasomeWindowLength = 10`, `ProteasomeResiduesUpstream = 6` | `AntigenProcessing` | Canonical | S1/S2 (0.2); S6 (window); lengths: 8 = NetCTLpan minimum, 14 = `MhcClassIMaxPeptideLength` (assumption 2) |
| `static double TapMatrixValue(int position /*0..8*/, char residue)` ; `static double ProteasomeMatrixValue(ProteasomeType, int position /*0..9*/, char residue)` ; `static double ProteasomeConstant(ProteasomeType)` | `AntigenProcessing` | Canonical | read-only access to the embedded matrices (S6), tested against the oracle `matrices` row |
| `static double TapScore(string peptide, double nTerminalWeight = TapNTerminalWeight)` | `AntigenProcessing` | Canonical | single peptide, NO precursor: `-(w*(m1+m2+m3) + m9[last])` in ln units, high = efficient (S1, H1) |
| `static double TapTransportEfficiency(string peptide, char? precursorResidue, TapPrecursorPolicy policy = PeptideOnly)` | `AntigenProcessing` | Canonical | mean of `TapScore(peptide)` and `TapScore(precursorResidue + peptide)`; `null` precursor: `PeptideOnly` -> `TapScore(peptide)`; `ZeroPad` -> mean with the precursor whose column-1 value is 0 (S2 pt 3, S4 pt 2, H2, H3) |
| `static double[] TapTransportEfficiencies(string protein, int peptideLength, TapPrecursorPolicy policy = PeptideOnly)` | `AntigenProcessing` | Canonical | one value per start `0..n-L`, precursor = residue before the start |
| `static double ToLog10Units(double lnScore)` | `AntigenProcessing` | Canonical | `ln / ln(10)`; IEDB unit (S5) |
| `static double ProteasomeCleavageScore(string protein, int cTerminalIndex, ProteasomeType type)` ; `static bool TryProteasomeCleavageScore(string protein, int cTerminalIndex, ProteasomeType type, out double score)` ; `static double[] ProteasomeCleavageScores(string protein, ProteasomeType type)` | `AntigenProcessing` | Canonical | window `protein[idx-5 .. idx+4]`, `constant + sum_j M[j][window_j]`; `Try` false and array `NaN` when the window leaves the protein (assumption 3, D2) |
| `static double CombinedScore(double mhc, double cleavage, double tap, ProcessingWeights weights)` | `AntigenProcessing` | Canonical | weighted sum (S1, S2) |
| `static IReadOnlyList<ProcessedPeptide> ScoreProtein(string protein, int peptideLength, IReadOnlyList<double> mhcScores, IReadOnlyList<double> cleavagePerResidue, ProcessingWeights weights, TapPrecursorPolicy policy = PeptideOnly)` | `AntigenProcessing` | Canonical | `mhcScores[i]` for the peptide starting at i; `cleavagePerResidue[j]` for residue j (peptide cleavage = value at its last residue; caller supplies, e.g. NetChop C-term 3.0); lengths validated |
| `static double IedbProcessingScore(double proteasomeScore, double tapScoreLog10)` ; `static double IedbTotalScore(double proteasomeScore, double tapScoreLog10, double ic50Nm)` | `AntigenProcessing` | Canonical | `p + t` ; `p + t - log10(ic50)` (S5, H6) |
| `sealed record ProcessingArray(int[] Shape, float[] Data)` ; `enum ProcessingActivation { Relu, Tanh }` ; `sealed record ProcessingNetworkConfig(int NFlankLength, int CFlankLength, int PeptideMaxLength, bool FlankingAverages, ProcessingActivation Activation)` | `AntigenProcessing.Mhcflurry.cs` | Canonical | data holders; arrays in the Keras order of Evidence S9 pt 3 |
| `static MhcflurryProcessingNetwork MhcflurryProcessingNetwork.Create(ProcessingNetworkConfig config, IReadOnlyList<ProcessingArray> kerasOrderWeights)` ; `double Predict(string peptide, string nFlank = "", string cFlank = "")` ; `double[] PredictBatch(IReadOnlyList<(string Peptide, string NFlank, string CFlank)>)` | `MhcflurryProcessingNetwork` | Canonical | forward pass of S9 pt 2 in double precision over float32 weights; kernel size and filter count inferred from the array shapes; validates every shape and the array count (`4 + 2 + ... ` rules of S9 pt 3) |
| `static string MhcflurryProcessingNetwork.EncodeLayout(string peptide, string nFlank, string cFlank, int nFlankLength, int cFlankLength, int peptideMaxLength)` | `MhcflurryProcessingNetwork` | Canonical | the 25-character index layout (S9 pt 1) |
| `MhcflurryProcessingPredictor(IReadOnlyList<MhcflurryProcessingNetwork> networks)` ; `double Predict(string peptide, string nFlank = "", string cFlank = "")` ; `static MhcflurryProcessingPredictor Load(string modelDirectory)` | `MhcflurryProcessingPredictor` | Canonical / Delegate | ensemble = arithmetic mean (S9 pt 4); `Load` reads `manifest.csv` (per-network hyperparameters) + `weights_<model_name>.npz` through `MhcflurryWeightPack.ReadManifest` / `ReadNpz` of MHC-WEIGHTS-001 (B29): **WAITING ON MHC-WEIGHTS-001 code** for the `Load` path only; the rest does not depend on it |

MCP tools (unit U7, server `Seqeron.Mcp.Oncology` of B34, names proposed): `neo_process_tap` (peptides or protein + length, policy), `neo_process_cleavage` (protein, proteasome type, optional per-residue scores), `neo_process_combined` (protein, length, MHC scores, cleavage scores, weight preset), `neo_process_mhcflurry` (peptides + flanks, model directory as a workspace handle; WAITING ON MCP-WORKSPACE-001 and the `Load` path). Each is a thin binding with the research-grade statement; Schema+Binding tests per neighbours.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `TapScore(p) = -(0.2*(m1+m2+m3) + m9[last])` for `p.Length >= 8`; only residues 1-3 and the last residue influence it (changing an interior residue 4..L-1 leaves it unchanged) | Yes | S1 pt 3, H1 |
| INV-2 | `TapTransportEfficiency(p, r)` = mean(`TapScore(p)`, `TapScore(r+p)`); with the peptide alone when no precursor and `PeptideOnly` | Yes | S2 pt 3, S4 pt 4 |
| INV-3 | `CombinedScore` is linear: increasing any component with a positive weight increases the result; weights (1,0.1,0.05) / (1,0.225,0.025) are the presets | Yes | S1, S2 |
| INV-4 | ProteaSMM score depends only on the 10 window residues; shifting the protein context outside the window does not change it | Yes | S6 pt 2 |
| INV-5 | `IedbTotal = IedbProcessing - log10(ic50)`; `IedbProcessing = proteasome + tap` | Yes | S5 pt 3 |
| INV-6 | MHCflurry output in (0,1) (sigmoid); ensemble = mean of the networks; the prediction does not depend on flank residues beyond `nFlankLength` / `cFlankLength` | Yes | S9 pt 1, 2, 4 |
| INV-7 | MHCflurry layout length = `nFlankLength + peptideMaxLength + cFlankLength`; lower and upper case give identical outputs; any non-ACDEFGHIKLMNPQRSTVWY letter encodes as X | Yes | S9 pt 1, oracle `encoding` / synthetic lower-case case |

---

## 4. Test Cases

Data files: `NetCtl/neo_process_oracle.jsonl.gz` (kinds `matrices`, `tappred`, `netctlpan`, `netchop`, `netctl_test`, `iedb`, `proteins`) and `Mhcflurry/neo_process_mhcflurry_oracle.jsonl.gz` (kinds `blosum`, `synthetic`, `real`, `encoding`, `error`), loaded through `Helpers/OracleData`. The csproj needs two `EmbeddedResource` lines (Evidence "Test Datasets"). Assertion messages cite the row kind and the source.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Matrix content | the 9 x 20 TAP values and both 10 x 20 ProteaSMM matrices plus constants equal oracle `matrices` (exact, `==`, values are 2-6 digit decimals) | equal | S6 pt 1-2; oracle `tap_matrix_identity` = true (S4 pt 3) |
| M2 | TAP of 9-mers, hand | `TapScore("SYFPEITHI")` | 0.976 (Within 1e-12) | H1; S4 pt 3 (`tappred_mat` -0.9760) |
| M3 | TAP of 27 random 9-mers | `TapScore` = -(`tappred.raw`) | within 1e-9 | S4 pt 3 (oracle `tappred`) |
| M4 | TAP in protein context, 8/9/10/11-mers | `TapTransportEfficiencies(M2, L, PeptideOnly)` for L = 8, 9, 10, 11 equals the `netctlpan.tap` of every row (start 1..n-L+1) | within 6e-4 (3-decimal print) | S1 pt 3, S2 pt 3, S4 pt 4; oracle `netctlpan` (4.4e-16 raw agreement) |
| M5 | TAP hand case with precursor | `TapTransportEfficiency("LLTEVETPI", 'S')` | 0.576 (Within 1e-12): (0.516 + 0.636)/2 | H2; NetCTLpan row start 3 prints 0.576 |
| M6 | Protein start, PeptideOnly | `TapTransportEfficiency("MSLLTEVET", null, PeptideOnly)` | -0.554 (Within 1e-12) | H3; NetCTLpan row start 1 |
| M7 | Protein start, ZeroPad (NetCTL 1.1) + all rows of the shipped example | `TapTransportEfficiencies(123-residue protein, 9, ZeroPad)` vs the 115 `netctl_test.tap` | within 6e-4; row 1 = -1.881 | S4 pt 2; H3 |
| M8 | Combined score, NetCTL | `CombinedScore(aff_rescale, cle, tap, NetCtl)` vs the 115 shipped `COMB` | within 1.5e-4 (4-decimal print); row 55 = 3.8604 | S1 pt 1-2, S3, S4 pt 2; H4 |
| M9 | Combined score, NetCTLpan + ScoreProtein | `ScoreProtein(M2, L, mhc column, NetChop C-term 3.0 scores, NetCtlPan)` for L = 8..11 vs `netctlpan.combined` (and `.tap`, `.cleavage`) of all 469 rows (the 123-residue-protein rows included) | combined within 2e-5; tap 6e-4; cleavage 6e-6; `Start`/`Peptide` equal | S2 pt 1, S4 pt 4, H4 |
| M10 | ProteaSMM vs IEDB | `ProteasomeCleavageScores(M2, type)` at the C-terminal index of every interior `iedb` row (both types, all four lengths), excluding windows with fewer than 4 downstream residues | within 1e-4 (printed 4 decimals; observed max 5.2e-5) | S5 pt 3, S6 pt 2 |
| M11 | ProteaSMM hand case | `ProteasomeCleavageScore(M2, index 10, Immuno)` = 0.82017208 (Within 1e-8); Constitutive = 0.81205 (Within 1e-5); window "EVETPIRNEW" | as stated | H5 |
| M12 | IEDB composition | `IedbProcessingScore` and `IedbTotalScore` on every interior `iedb` row from the service's own proteasome/tap/ic50 values | within 1.5e-4 of `processing_score` / `total_score` | S5 pt 3, H6 |
| M13 | TAP vs IEDB (unit conversion) | `ToLog10Units(TapTransportEfficiency(...))` vs `iedb.tap_score` for all peptides with a precursor (start > 1) | within 3e-3 (documented residual D1: unrounded matrix) | S5 pt 3 |
| M14 | Window outside the protein | `TryProteasomeCleavageScore` at indices 0..4 and the last 4 residues; `ProteasomeCleavageScores` has NaN there and a value at index 5 .. n-5; throwing overload throws `ArgumentOutOfRangeException` | false / NaN / throws | assumption 3 (D2), S6 pt 2 (window) |
| M15 | BLOSUM62 + X table | the embedded encoding table equals oracle `blosum` (21 x 21 integers, X row/column 0) | equal | S9 pt 1; oracle `blosum` |
| M16 | MHCflurry layout | `EncodeLayout` for the 13 `encoding` rows (5/5/15) | string equal (e.g. `("SIINFEKL","MKT","LLA")` -> `XXMKTSIINFEKLLLAXXXXXXXXX`) | S9 pt 1; oracle `encoding` |
| M17 | MHCflurry forward pass, synthetic | for each of the 5 `synthetic` networks x 13 cases (peptide length 1..15, empty/short/long flanks, lower case, X and unknown letters, tanh, no-average, one-sided flanks): `Predict` equals `cases[i].tool` | within 1e-6 (float32 network vs double reference; observed numpy-vs-tool 1.9e-7) | S8 pt 1-3, S9 pt 1-3; oracle `synthetic` |
| M18 | MHCflurry input contract | peptide length 0 and 16 throw `ArgumentException`/`ArgumentOutOfRangeException` (the tool raises `EncodingError`); null peptide throws | throws | S9 pt 1; oracle `error` rows |
| M19 | MHCflurry ensemble | `MhcflurryProcessingPredictor` of three synthetic networks (built from `synthetic` rows with identical config) = arithmetic mean of the three `Predict` values | exact to 1e-12 | S9 pt 4 |
| M20 | Real 2020 weights (hand-off) | with `SEQERON_MHCFLURRY_PROCESSING_DIR` pointing to the unpacked `processing_predictor_with_flanks` and `..._without_flanks` directories: each network within 2e-6 of `real.per_network_tool`, ensemble within 2e-6 of `ensemble_tool` for 13 cases x 2 variants | pass; **reported as `Assert.Inconclusive` with the documented reason when the variable is unset (never a silent skip)** | S9 pt 1-4; oracle `real` (needs `Load`: WAITING ON MHC-WEIGHTS-001) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | TAP length range | lengths 7 and 15, empty, null, residue X / `*` / digit | throws (`ArgumentOutOfRangeException` / `ArgumentException`) | assumptions 1, 2 |
| S2 | TAP lower case | `TapScore("syfpeithi")` = `TapScore("SYFPEITHI")` | equal | assumption 1 |
| S3 | TAP 12-14-mers, hand | `TapScore` of a 12-mer and 14-mer by explicit sum of the 4 matrix entries | equal | assumption 2, INV-1 |
| S4 | Interior invariance (INV-1) | change residues 4..L-1 of a 10-mer: `TapScore` unchanged | equal | INV-1 |
| S5 | Protein shorter than the peptide | `TapTransportEfficiencies("ACDE", 8)` | empty array | edge |
| S6 | `ScoreProtein` validation | `mhcScores` count != n-L+1, cleavage count != n, NaN / infinite component, negative weight | throws | input contract |
| S7 | Weight presets | `NetCtl` = (1, 0.1, 0.05), `NetCtlPan` = (1, 0.225, 0.025) | equal | S1, S2, S3, S4 pt 1 |
| S8 | MHCflurry shape validation | missing array, wrong shape (conv kernel not 21-wide, inconsistent filter counts, output length != features), even kernel, unknown activation | `ArgumentException` / `NotSupportedException` | S9 pt 3, 5 |
| S9 | Flank truncation | N flank longer than `nFlankLength`: only the last residues matter; C flank: only the first | equal outputs | S9 pt 1, INV-6 |
| S10 | Peptide length 1 | interior max-pool empty -> feature +1 | equals oracle case ("A","K","L") | S9 pt 2 / Evidence corner 10 |
| S11 | Heterogeneous ensemble | predictor of two networks with different activation / kernel / dense size | mean of the two | S9 pt 2, Evidence corner 11 |
| S12 | Manifest reader (via `Load`) | per-network hyperparameters taken from `manifest.csv` | WAITING ON MHC-WEIGHTS-001 | S9 pt 2 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Linearity / monotonicity of `CombinedScore` (INV-3) | random grid | strictly increasing in each positively weighted component | arithmetic |
| C2 | PCM and Ginodi cleavage matrices | future cleavage models (epytope matrices only, no oracle tool) | not in this unit | Evidence rec. 15 |
| C3 | NetCTLpan percent rank vs random 9-mers | needs a reference peptide set | not in this unit | S2 pt 5 |
| C4 | Determinism | repeated calls and batch vs single `Predict` give identical values | equal | repository convention |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests for antigen processing exist (`AntigenProcessing` does not exist). Neighbours for the conventions: `Unit/Oncology/OncologyAnalyzer_*_Tests.cs`, `Unit/Oncology/MhcflurryAffinityPredictor_*_Tests.cs` (B26), the oracle-corpus tests of B32 (`MrnaStability`).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M20, S1-S12, C1, C4 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files** (`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`): `AntigenProcessing_TapTransportEfficiency_Tests.cs` (M1-M7, M13, S1-S5, S7), `AntigenProcessing_ProteasomeCleavageScore_Tests.cs` (M10, M11, M14), `AntigenProcessing_CombinedScore_Tests.cs` (M8, M9, M12, S6, C1), `MhcflurryProcessingNetwork_Predict_Tests.cs` (M15-M19, S8-S11, C4), `MhcflurryProcessingPredictor_Load_Tests.cs` (M20, S12).
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| the five files above | Canonical | 20 MUST + 12 SHOULD + 2 COULD planned (several rows are data-driven, one NUnit `TestCaseSource` per corpus row group) |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1-M20 | ❌ Missing | to implement in U4 | pending |
| 2 | S1-S12 | ❌ Missing | to implement in U4 (S12 WAITING) | pending |
| 3 | C1, C4 | ❌ Missing | optional | pending |

**Total items:** 3 groups (34 tests)
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 3 groups

### 5.6 Post-Implementation Coverage

Filled after U5.

---

## 6. Assumption Register

**Total assumptions:** 6 (Evidence "Assumptions"; input-contract and scope statements, no numeric parameter)

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Matrix models accept only the 20 standard residues (X, B, Z, U, `*`, gaps throw); lower case is upper-cased (the original matrix tools were not probed on other letters) | S1, S2 |
| 2 | TAP rule for lengths 12-14 is the published "arbitrary length" rule; the tool outputs cover 8-11 | S3, constants |
| 3 | A ProteaSMM window that leaves the protein is "not available" (the IEDB padding of the last four residues is undocumented, D2) | M14 |
| 4 | No default proteasome type or MHC term; the caller chooses | API shape |
| 5 | Cleavage scores supplied to the combined score are on the NetChop 0..1 scale of the published weights; documented, not enforced | S7, XML doc |
| 6 | Even convolution kernels are refused (TF versus torch padding disagree; released kernels are 11-17 odd) | S8 |

---

## 7. Open Questions / Decisions

1. **Scope decision (documented in Evidence):** TAP, ProteaSMM, the combined scores and the MHCflurry forward pass are implemented in full; NetChop network weights are licensed and not redistributable, so cleavage scores from NetChop are caller-supplied; MHCflurry weights are caller-supplied (135 MB). A `LIMITATIONS.md` proposal text is in the Evidence.
2. **Cross-batch requests.** (a) B26: the BLOSUM62 table of `MhcflurryAffinityPredictor` is private; either make it `internal` (small request, `(B31 for B26)`) or this unit carries its own pinned copy (M15) and records the duplicate in the B31 report for the Phase-2 sweep. (b) B29: `MhcflurryWeightPack.ReadManifest` / `ReadNpz` for `Load` (WAITING ON MHC-WEIGHTS-001 code). (c) The test csproj needs two `EmbeddedResource` lines (not edited by this phase).
3. **IEDB deviations D1/D2** are measured, documented, and intentionally not reproduced (the service is not versioned; NetCTLpan, the published and shipped tool, is the reference for the protein start).
4. **MCP**: `neo_process_mhcflurry` takes the model directory as a workspace handle (WAITING ON MCP-WORKSPACE-001); the other three tools have inline inputs.
