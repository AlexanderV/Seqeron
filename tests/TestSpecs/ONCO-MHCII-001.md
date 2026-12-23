# Test Specification: ONCO-MHCII-001

**Test Unit ID:** ONCO-MHCII-001
**Area:** Oncology
**Algorithm:** MHC class II binding prediction: 9-mer binding-core registration in 13-25-mer peptides with the IEDB Combinatorial-library (comblib) and Sturniolo/TEPITOPE PSSM predictors, IEDB 280-point percentile ranks, length-adjusted rank, protein window scan, `SEQERON-MHCII-PSSM` v1 pack
**Status:** ☐ In Progress (phase U3: spec only, no production code, no tests yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. Evidence: `docs/Evidence/ONCO-MHCII-001-Evidence.md` (S1..S6, hand computations, A1..A7). Oracle: `tools/review/oracles/B31/onco_mhcii_oracle.py` (IEDB_MHC_II-3.1.12, MD5 `3ec61f66...186e1de`, Python 3.13.18). Corpora: `TestData/IedbMhcII/iedb_mhcii_synthetic.jsonl.gz`, `iedb_mhcii_real_outputs.jsonl.gz` (the lead adds `<EmbeddedResource Include="TestData\IedbMhcII\*.jsonl.gz" />` to the test csproj).

**Dependency note (to the lead).** The brief expected a class II pack from MHC-WEIGHTS-001 (B29). Its Evidence/TestSpec state that MHCflurry has no class II model and that class II is BLOCKED there; the `MHCF` v1 layout is a class I feed-forward network. This unit therefore does NOT wait on B29 code: the code phase depends only on the existing `OncologyAnalyzer.Neoantigen.cs` constants (`MhcClass`, `BindingStrength`, `ClassifyBindingRank`, `MhcClassIIMinPeptideLength`/`Max`, `ClassIIStrongBinderRankPercent`/`Weak`) and can start now.

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | IEDB MHC-II tools 3.1.12: `mhcii_tepitope_predictor`, `mhcii_comblib_predictor`, `mhcii_predictor.get_percentiles_for_scores`, `length_rescaling`, shipped tests (source code, run) | 3 | https://downloads.iedb.org/tools/mhcii/3.1.12/IEDB_MHC_II-3.1.12.tar.gz | 2026-12-23 |
| S2 | Wang et al. (2010) BMC Bioinformatics 11:568 (comblib) | 1 | https://doi.org/10.1186/1471-2105-11-568 | 2026-12-23 |
| S3 | IEDB MHC-II tool help and reference pages | 2 | https://tools.iedb.org/mhcii/help/ | 2026-12-23 |
| S4 | Wang et al. (2008) PLoS Comput Biol 4:e1000048 | 1 | https://doi.org/10.1371/journal.pcbi.1000048 | 2026-12-23 |
| S5 | Reynisson et al. (2020) NAR 48:W449 (class II %Rank 2 % / 10 %) | 1 | https://doi.org/10.1093/nar/gkaa379 | 2026-12-23 |
| S6 | Licences of MixMHC2pred, MHCnuggets, NetMHCIIpan, NN-align (why they are not used) | 2/3 | see Evidence S6 | 2026-12-23 |

### 1.2 Key Evidence Points

1. 9-mer core; the best register of a longer peptide is taken (S4: "highest affinity prediction of all possible 9-mers within the longer peptide"; S1 pt 2-4).
2. Sturniolo: sum of 9 matrix cells, clamp below -12.5, highest wins, first register on ties; comblib: sum -> EIC50 = 10^-s x geomean -> PIC via slope/intercept, clamp [0.01, 1e6] nM, lowest wins, last register on ties (S1 pt 3-4).
3. Percentile rank from a 280-point sampled random-peptide distribution per (method, allele, exact length), piecewise 0.01 / 0.1 / 1 steps, 0.01 minimum, 100 maximum; Sturniolo counted from the top (S1 pt 6). Lower = better.
4. Adjusted rank = rank / length-frequency (15-mer = 1) (S1 pt 7); not used for classification (A3).
5. Class II %Rank cut-offs 2 % strong / 10 % weak (S5; already constants in B26); weak 10 % also supported by S4 for T-cell data (A2).
6. Real class II matrices are only obtainable under licences incompatible with committing them (Evidence S1 pt 9, S6): the pack is caller-supplied.

### 1.3 Documented Corner Cases

Tie rules differ per method; Sturniolo clamp; comblib clamps; percentile saturation (0.01 / 100); invalid residues and lowercase rejected by the reference; window shorter than the peptide yields nothing; adjusted rank may exceed 100 (Evidence "Documented Corner Cases" 1-9).

### 1.4 Known Failure Modes / Pitfalls

1. The reference raises `NameError` for an invalid residue under Sturniolo (undefined `logger`): a tool defect, the C# API throws `ArgumentException` for both methods.
2. IEDB percentile tables exist for lengths 11-30 only; the repository range is 13-25 (A5).
3. A PSSM predictor is not NetMHCIIpan: expect low accuracy (Evidence S2 pt 3); never present the result as presentation probability.

---

## 2. Canonical Methods Under Test

Proposed public API of the NEW file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.MhcClassII.cs` (namespace `Seqeron.Genomics.Oncology`; additive; nothing in `OncologyAnalyzer.Neoantigen.cs` is edited; nested types live in `partial class OncologyAnalyzer` like `MhcClass`/`BindingStrength`; all XML docs carry the research-grade statement and cite S1-S5). Exceptions: `ArgumentNullException` (null argument), `ArgumentException` (invalid residue, empty), `ArgumentOutOfRangeException` (length outside 13-25, window length), `KeyNotFoundException` (allele/method/length missing in the pack), `InvalidDataException` (malformed pack).

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `enum MhcIIMethod { Sturniolo, Comblib }` | `OncologyAnalyzer` (nested) | Canonical | Sturniolo = IEDB `sturniolo`/`tepitope` (raw score, higher better); Comblib = IEDB `comblib` (nM, lower better) |
| `sealed record MhcIIMatrixModel(MhcIIMethod Method, string Allele, IReadOnlyDictionary<char, double[]> Matrix, double Geomean, double Intercept, double Slope)` | `OncologyAnalyzer` (nested) | Canonical | `Matrix`: 20 upper-case residues x 9 cells (P1..P9); `Geomean/Intercept/Slope` used by Comblib only (Sturniolo: 0) |
| `sealed class MhcIIMatrixPack` with `static MhcIIMatrixPack Load(Stream jsonLines)`, `static MhcIIMatrixPack Load(IEnumerable<string> lines)`, `static MhcIIMatrixPack LoadFile(string path)` (plain or `.gz`), `static MhcIIMatrixPack Create(IEnumerable<MhcIIMatrixModel> models, IEnumerable<MhcIIPercentileTable> tables)`, `bool TryGetModel(MhcIIMethod, string allele, out MhcIIMatrixModel)`, `IReadOnlyList<string> Alleles(MhcIIMethod)`, `bool TryGetPercentiles(MhcIIMethod, string allele, int length, out IReadOnlyList<double> scores280)`, `string? BodySha256`, `bool HasChecksum` ; `sealed record MhcIIPercentileTable(MhcIIMethod Method, string Allele, int Length, IReadOnlyList<double> Scores)` | `OncologyAnalyzer` (nested) | Canonical | `SEQERON-MHCII-PSSM` v1 JSON lines: `{"kind":"header","format":"SEQERON-MHCII-PSSM","version":1,...}`, `{"kind":"model","method":"tepitope"\|"comblib","allele","matrix":{"A":[9],...},["geomean","intercept","slope"]}`, `{"kind":"percentiles","method","allele","length","scores":[280]}`, optional last line `{"kind":"footer","sha256":hex}` = SHA-256 of the UTF-8 bytes of all preceding lines each followed by `\n` (A6). Unknown `kind` values and extra keys are ignored (committed corpora carry `meta`, `prediction`, `error`, `synthetic`); `method` accepts `tepitope` (alias of Sturniolo) and `comblib` |
| `static MhcIIBindingResult PredictMhcIIBinding(string peptide, string allele, MhcIIMatrixPack pack, MhcIIMethod method = MhcIIMethod.Comblib)` ; `bool TryPredictMhcIIBinding(..., out MhcIIBindingResult result)` ; `sealed record MhcIIBindingResult(string Peptide, string Allele, MhcIIMethod Method, int CoreStart, string Core, double Score, double? Ic50Nm, double PercentRank, double AdjustedRank, BindingStrength Strength, IReadOnlyList<double> RegisterScores)` | `OncologyAnalyzer` | Canonical | `CoreStart` 0-based (CLI `start` is 1-based window start); `Score` = Sturniolo score or comblib PIC; `Ic50Nm` = PIC for Comblib, null for Sturniolo; `PercentRank` from the 280-point table of the exact length; `AdjustedRank` = `RescalePercentRankByLength`; `Strength = ClassifyBindingRank(PercentRank, MhcClass.ClassII)`; `RegisterScores` = per-register clamped scores (length L-8) |
| `static (int CoreStart, string Core, double Score) FindBindingCore(string peptide, string allele, MhcIIMatrixPack pack, MhcIIMethod method = MhcIIMethod.Comblib)` | `OncologyAnalyzer` | Canonical | core search only (no percentile table needed) |
| `static IReadOnlyList<MhcIIWindowResult> ScanMhcIIBinding(string protein, string allele, MhcIIMatrixPack pack, MhcIIMethod method = MhcIIMethod.Comblib, int windowLength = 15)` ; `sealed record MhcIIWindowResult(int Start, int End, MhcIIBindingResult Result)` | `OncologyAnalyzer` | Canonical | IEDB protein scan: windows `[k, k+L)`, `Start`/`End` 1-based inclusive (CLI), protein shorter than the window -> empty list; window length in 13-25 |
| `static double PercentRankFromDistribution(MhcIIMethod method, IReadOnlyList<double> scores280, double score)` | `OncologyAnalyzer` | Canonical | S1 pt 6 rule, `float('%.2f')` rounding reproduced as `double.Parse(x.ToString("F2", CultureInfo.InvariantCulture))` (.NET Core 3.0+ formats the exact binary value, like Python; D5); requires exactly 280 values (sorted internally) |
| `static double RescalePercentRankByLength(double percentRank, int length)` | `OncologyAnalyzer` | Canonical | S1 pt 7: `round(rank / f(length), 2)`; length absent from the table (not possible for 13-25) returns the rank |
| `OncologyAnalyzer.ClassifyBindingRank(double, MhcClass)` | `OncologyAnalyzer` | Delegate | existing; smoke only (M13) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `Core.Length == 9`, `Peptide.Substring(CoreStart, 9) == Core`, `0 <= CoreStart <= L-9` | Yes | S1 pt 2-4 |
| INV-2 | `RegisterScores.Count == L - 8`; Sturniolo: `Score == max(RegisterScores)` and `CoreStart` = first index of the max; Comblib: `Score == min(RegisterScores)` and `CoreStart` = last index of the min | Yes | S1 pt 3, 4 |
| INV-3 | Sturniolo score >= -12.5 always; comblib PIC in [0.01, 1e6] | Yes | S1 pt 3, 4 |
| INV-4 | `0.01 <= PercentRank <= 100`; percentile is monotone: a better score never has a larger rank (same method/allele/length) | Yes | S1 pt 6 |
| INV-5 | `PercentRankFromDistribution` takes values only from the set {0.01..0.99 step 0.01, 1.0..9.9 step 0.1, 10..100 step 1} | Yes | S1 pt 6 |
| INV-6 | `ScanMhcIIBinding` window k equals `PredictMhcIIBinding(protein[k..k+L))`; number of windows = `max(0, n-L+1)` | Yes | S1 pt 2 |
| INV-7 | Result is a pure function of (peptide, allele, pack, method): repeated calls and different pack instances loaded from the same bytes agree | Yes | determinism |
| INV-8 | `AdjustedRank == PercentRank` for length 15 | Yes | S1 pt 7 (f(15) = 1) |
| INV-9 | `Strength` is a function of `PercentRank` only: `<2` Strong, `<10` Weak, else NonBinder (strict) | Yes | S5 + B26 `ClassifyBindingRank` |
| INV-10 | Pack footer checksum verifies the exact body bytes; any one-byte change is detected | Yes | A6 (own design) |

---

## 4. Test Cases

Conventions: file `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_MhcClassII_Tests.cs` (+ `OncologyAnalyzer_MhcClassII_Pack_Tests.cs` for M11/M12), namespace `Seqeron.Genomics.Tests.Unit.Oncology`; corpora through `Helpers/OracleData` (`iedb_mhcii_synthetic.jsonl`); expected numbers are the oracle rows named below. Floating tolerances: score within relative 1e-12 (same IEEE operations as the reference; reference order of summation reproduced), percentile and adjusted rank exact (values are rounded to 0.01). External tests: `[Category("RequiresExternalData")]`, pack path from `SEQERON_IEDB_MHCII_PACK`, `Assume.That` (Inconclusive, never silent); built with `onco_mhcii_oracle.py pack`.

### 4.1 MUST Tests (Required)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Sturniolo hand computation | pack with model HT1 (`F@P1 1.5, L@P4 1.0, A@P9 0.5`, rest 0) + hand percentile tables (`(i-140)/20`); `GGFGGLGGGGAGG` | Core `FGGLGGGGA`, `CoreStart` 2, score 3.0 exactly, registers `[0,0,3,0,0]`, percentile 0.81, adjusted 1.26; 15-mer `GGFGGLGGGGAGGGG`: 3.0 / 0.81 / adjusted 0.81 (INV-8); `GGGGGGGGGGGGG`: core start 0, 0.0, percentile 5.1, adjusted 7.95 | Evidence "Hand computations" HT1; oracle set `hand` |
| M2 | Comblib hand computation | model HC1 (`F@P1 0.5, L@P4 0.25, A@P9 0.25`, geomean 100, intercept 0, slope 1), table `1.0..280.0`; same peptides | `GGFGGLGGGGAGG`: core start 2, PIC 10 nM (`Ic50Nm` 10), registers `[100,100,10,100,100]`, percentile 0.09, adjusted 0.14; all-G 13-mer: PIC 100, core start 4 (last), 0.99, adjusted 1.54 | Evidence "Hand computations" HC1; S1 pt 4; oracle set `hand` |
| M3 | Tie rules | all-zero matrices TIE*01 (Sturniolo) / TIE*02 (comblib, geomean 100, intercept 0, slope 1), peptides `ACDEFGHIKLMNP` (13) and `ACDEFGHIKLMNPQR` (15) | Sturniolo core start 0 for both (`ACDEFGHIK`); comblib core start 4 / 6 (`FGHIKLMNP` / `HIKLMNPQR`); scores 0.0 / 100.0; percentiles 4.9, 4.9 / 1.8, 1.0 as oracle | S1 pt 3, 4; oracle set `tie` |
| M4 | Sturniolo clamp | model CL1 (P1 = -999 except F), `AAAAAAAAAAAAA`, `AAAFAAAAAAAAA`, `AAAAAAAAAAAAAAF` | all registers -12.5, core start 0, score -12.5, percentile 100.0, adjusted 155.94 (13-mer) / 100.0 (15-mer); `AAAFAAAAAAAAA`: core `FAAAAAAAA` start 3, score 0.0, percentile 5.1 | S1 pt 3; oracle set `clamp` |
| M5 | Comblib PIC clamps | rows of the synthetic corpus with score 1000000 and 0.01 (24 rows) | `Score` exactly 1000000 resp. 0.01, `Ic50Nm` the same, percentile as oracle | S1 pt 4; oracle set `synthetic` |
| M6 | Synthetic corpus, whole | every `prediction` row of `iedb_mhcii_synthetic.jsonl` (135 rows: 122 + hand + tie + clamp) with the corpus' own `model` and `percentiles` rows loaded into a pack | `Core`, `CoreStart`, `RegisterScores` (relative 1e-12 per element), `Score` (1e-12 relative), `PercentRank` and `AdjustedRank` exactly equal | oracle = unmodified IEDB tool + independent transcription (S1) |
| M7 | Percentile transform, both directions | distribution `1..280`, query `k+0.5` (comblib) for k = 0, 1, 2, 99, 100, 101, 189, 190, 191, 279, 280; Sturniolo with the mirrored distribution | comblib 0.01, 0.01, 0.02, 0.99, 1.0, 1.1, 9.9, 10.0, 11.0, 99.0, 100.0; Sturniolo with the mirrored (descending-sorted-equivalent) distribution gives the same list for the same k (`280 - bisect_left = k`); distribution with other than 280 values -> `ArgumentException` | S1 pt 6 (Evidence "Percentile transform table") |
| M8 | Adjusted rank | `RescalePercentRankByLength` | (13, 20.0) -> 31.19; (17, 87.0) -> 148.18; (25, 1.0) -> 67.82; (14, 3.3) -> 3.55; (15, 42.5) -> 42.5; lengths 13..25 each equal `round(rank / f(L), 2)` with f from S1 pt 7 | S1 pt 7; Evidence "Adjusted-rank values" |
| M9 | Input contract | `PredictMhcIIBinding` | null peptide/allele/pack -> ArgumentNullException; empty string -> ArgumentException; lengths 12 and 26 -> ArgumentOutOfRangeException (13 and 25 accepted); residues `X`, `B`, `U`, `*`, space, lowercase -> ArgumentException naming the residue; unknown allele -> KeyNotFoundException (`TryPredict...` false); pack without the table of that length -> KeyNotFoundException | S1 pt 3-4 (reference raises), A4, A5 |
| M10 | Classification | comblib model with the hand table `1.0..280.0` and peptides engineered (HC1-style) so that the PIC is `k + 0.5` for k = 0, 109, 110, 189, 190, 280 (percentile 0.01, 1.9, 2.0, 9.9, 10.0, 100.0) | Strong, Strong, Weak, Weak, NonBinder, NonBinder (strict inequalities at 2.0 and 10.0; uses `ClassifyBindingRank(..., ClassII)`) | S5 pt 1; INV-9 |
| M11 | Protein scan | `ScanMhcIIBinding` over the 22-residue `MSNRDFLEGVSGATWVDLVLEG` with a synthetic model; windowLength 15 | 8 windows, `Start/End` 1..15 ... 8..22, each equal to `PredictMhcIIBinding` of the window; protein of 14 residues, window 15 -> empty list; window 12 / 26 -> ArgumentOutOfRangeException; protein null -> ArgumentNullException | S1 pt 2, 8 (CLI shape); INV-6 |
| M12 | Pack reader/writer contract | `MhcIIMatrixPack.Load` | committed synthetic corpus (extra kinds ignored) loads: 7 models, 36 tables; `Alleles` sorted ordinally; checksum footer round trip: a fixed mini pack (header + 1 model + 1 table + footer) written literally in the test source: `HasChecksum` true and `BodySha256` equals the hex computed once with Python `hashlib` (written into the test, not computed by the code under test); one flipped byte -> InvalidDataException; matrix with 19 residues / a row of 8 cells / non-finite value / table with 279 scores / duplicate model -> InvalidDataException; header with another `format` or `version` != 1 -> InvalidDataException; empty stream -> InvalidDataException | A6; INV-10 |
| M13 | `ClassifyBindingRank` delegation smoke | result of M1 hand table | `Strength` equals `OncologyAnalyzer.ClassifyBindingRank(PercentRank, MhcClass.ClassII)` | B26 code, S5 |
| M14 | **[External]** real alleles, whole corpus | `iedb_mhcii_real_outputs.jsonl` `prediction` rows (6 models x 61 peptides = 366) with the caller's real pack | `Core`, `Score` (relative 1e-12), `PercentRank`, `AdjustedRank` equal the tool outputs; skipped (Inconclusive) if the variable is unset | S1 oracle on real data |
| M15 | **[External]** tool's shipped vectors | the 16 `cli` rows (comblib DRB1*01:01 and Sturniolo DRB1*03:01 on `MSNRDFLEGVSGATWVDLVLEG`, window 15) and the two `doctest` rows | core equal; score equal after the CLI's rounding to 2 decimals; percentile and adjusted exact; doctest values (`1806.3413388580746`, 1000000, -1.2999999999999998, -2.1 ...) within 1e-12 relative (the Sturniolo doctest allele DRB1*01:02 only if present in the pack) | S1 pt 8 (tool's own tests) |

### 4.2 SHOULD Tests

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Invariants on the corpus | INV-1..INV-4, INV-8 on every synthetic row | hold | |
| S2 | Determinism | two packs from the same bytes, two calls | identical results (INV-7) | |
| S3 | All-same peptide | `L` x 13, `A` x 25 on the synthetic models | core start per tie rule (0 Sturniolo, L-9 comblib), finite results | |
| S4 | Planted core | seeded (fixed seed) peptides in which a strongly favoured 9-mer (matrix maximum per position) is inserted at random offsets; 500 peptides | exact core recovered in > 1/7 of cases by a large margin (expected 100 % when the planted core is the unique register optimum); statistical sanity vs S4 random baseline 0.143 | S4 pt 2 |
| S5 | Method difference | same peptide, Sturniolo vs comblib models | independent cores allowed to differ; both pass INV-1 | |
| S6 | `FindBindingCore` | equals the core of `PredictMhcIIBinding`; works with a pack that has no percentile tables | equal | |
| S7 | Pack file I/O | `LoadFile` of plain and `.gz` temp files with the same content | identical pack | repo temp-dir pattern |
| S8 | `TryPredict...` | false for unknown allele / invalid peptide, never throws | false | |

### 4.3 COULD Tests

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Throughput | 2,000 random 15-mers on a synthetic model | < 1 s | loose bound |
| C2 | Parallel use | the same pack from 8 threads | identical results | read-only pack |
| C3 | `Ic50Nm` | null for Sturniolo, equals `Score` for comblib | holds | IEDB help: comblib in IC50 nM |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No class II prediction code or test exists (grep `ClassII` in `tests/`: only `ClassifyBindingRank` / `IsValidPeptideLength` constants of B26 in `OncologyAnalyzer_ClassifyBinding*_Tests`).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| everything in 4.1-4.3 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_MhcClassII_Tests.cs` (M1-M11, M13-M15, S, C) and `OncologyAnalyzer_MhcClassII_Pack_Tests.cs` (M12, S7).
- **Remove:** nothing.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `OncologyAnalyzer_MhcClassII_Tests.cs` | canonical | to be filled in U4 |
| `OncologyAnalyzer_MhcClassII_Pack_Tests.cs` | pack format | to be filled in U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1-26 | M1-M15, S1-S8, C1-C3 | ❌ | written in U4 | pending |

**Total items:** 26 (15 MUST incl. 2 external, 8 SHOULD, 3 COULD)
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 26 (spec phase)

### 5.6 Post-Implementation Coverage

To be re-audited after U5.

---

## 6. Assumption Register

**Total assumptions:** 7 (Evidence A1-A7)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Comblib calibration and best-register rule only from the IEDB reference code (rank 3) | M2, M3, M5, M6 |
| A2 | 2 % / 10 % %Rank cut-offs (NetMHCIIpan) applied to PSSM percentiles | M10, M13 |
| A3 | Length-adjustment table provenance undocumented; value only reported, never used for classification | M8 |
| A4 | Invalid residues / lowercase rejected (reference raises; no normalisation) | M9 |
| A5 | Length range 13-25 (repository constant) narrower than the tool (11-30) | M9, M11 |
| A6 | `SEQERON-MHCII-PSSM` v1 pack format and SHA-256 footer are this unit's own design | M12, INV-10 |
| A7 | No real matrix committed (licence decision D1 of the owner) | M14, M15 |

---

## 7. Open Questions / Decisions

1. **D1 (owner).** May a small excerpt of the real IEDB matrices (Non-Profit OSL 3.0 package, no per-file notice) be committed to this MIT repository? Default decided here: NO; real-allele tests are external.
2. **D2 (lead).** The `<EmbeddedResource>` entry for `TestData\IedbMhcII\*.jsonl.gz` in the test csproj, and `docs/mcp` tools: `predict_mhc_ii_binding` / `scan_mhc_ii_binding` take the pack as a workspace handle (MCP-WORKSPACE-001, B34); until then the handle variant is WAITING ON MCP-WORKSPACE-001.
3. **D3.** Consensus of the two methods (median rank, Wang 2008) is deliberately not implemented (only two PSSM methods are available; the IEDB consensus needs NN-align and SMM-align, which are not redistributable). NetMHCIIpan results enter the pipeline through NEO-EXTERNAL-001, which can reuse `MhcIIBindingResult`-compatible fields (`Core`, `PercentRank`, `Strength`).
4. **D4.** MHCnuggets class II (LSTM, JHU academic licence) is a candidate for a caller-supplied weight pack in a later unit; it needs an LSTM runtime and a licence decision, not part of this unit.
5. **D5.** Percentile rounding: the reference uses Python `'%.2f' % x` of values such as `1.0 + 41 * 0.1`; the C# implementation must reproduce the identical double arithmetic before rounding (M7 lists the values that were checked).
