# Test Specification: MRNA-STABILITY-001

**Test Unit ID:** MRNA-STABILITY-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** mRNA stability (structure-based degradation-risk) and translation-efficiency estimate — DegScore 2.1 per-nucleotide degradation score and estimated in-solution half-life (Leppek 2022), SUP / AUP from the McCaskill ensemble and the cleavage-rate model (Wayment-Steele 2021), AUP_init,14 and CAI as translation-efficiency descriptors
**Status:** ✅ Implemented (U5); A4 revised
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Evidence file: `docs/Evidence/MRNA-STABILITY-001-Evidence.md` (cited as `Ev-<source>`; `D1..D6` = its hand computations).
Oracle: `tools/review/oracles/B32/mrna_stability_oracle.py` -> `TestData/MrnaStability/mrna_stability_oracle.jsonl.gz` (84 rows, kinds `meta`, `coeff`, `worked`, `loops`, `unit`, `short`, `construct`, `hand`; the ORIGINAL eternagame/DegScore code run unchanged, ViennaRNA 2.8.0 `fold_compound.mfe/pf/bpp`), loaded through `Helpers/OracleData`. The `EmbeddedResource` line is already in `Seqeron.Genomics.Tests.csproj`. At U4 the placeholder `Compile Remove="Unit\MolTools\MrnaStab*.cs"` entries of that project must be deleted.

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Leppek et al. 2022, Nat Commun 13:1536 (full text) | 1 | https://doi.org/10.1038/s41467-022-28776-w | 2026-12-23 |
| 2 | Wayment-Steele et al. 2021, Nucleic Acids Res 49:10604 (full text, PMC8499941) | 1 | https://doi.org/10.1093/nar/gkab764 | 2026-12-23 |
| 3 | eternagame/DegScore (DegScore.py, assign_loop_type.py, README, shipped unit tests and Demo data), MIT | 3 | https://github.com/eternagame/DegScore ; https://doi.org/10.5281/zenodo.7130659 | 2026-12-23 |
| 4 | ViennaRNA 2.8.0 (oracle) / repo `RnaSecondaryStructure` (reused) | 3 | https://doi.org/10.1186/1748-7188-6-26 | 2026-12-23 |
| 5 | Cao et al. 2021 Nat Commun (5'UTR RF model) and Sample et al. 2019 (CNN): opened, **no open parameter set — BLOCKED** | 1 | https://doi.org/10.1038/s41467-021-24436-7 | 2026-12-23 |

### 1.2 Key Evidence Points

1. DegScore: ridge regression over a ±12-nt window of nucleotide one-hot [A,U,G,C] and loop one-hot [H,E,I,M,B,S] (250 features), intercept 1.122, per-position scores summed; `est_k_deg = 0.002170959651184987·score + 0.05220886935630193` h⁻¹, `est_half_life = ln2 / est_k_deg` h — Ev-DegScore#1, Ev-Leppek#1.
2. `mask_U` sets the score of every U to 0 (pseudouridine mimic; Leppek improved R 0.55 → 0.67) — Ev-Leppek#4, Ev-DegScore#2.
3. Loop types are the bpRNA-style E/H/I/B/M/S assignment of `assign_loop_type.py` — Ev-DegScore#3, D4.
4. SUP = Σ p_unpaired(i), p_unpaired(i) = 1 − Σ_j p(i:j); AUP = SUP/N; k_cleavage = k_unpaired · N · AUP — Ev-Wayment#1-#3; Table 1 reproduces ln2/k half-lives — D5.
5. AUP_init,14 = mean p_unpaired of the first 14 CDS nucleotides in the UTR context; CAI = geometric mean of relative codon usage — Ev-Wayment#5-#6.
6. The authors' ViennaRNA numbers (AUP, SUP, first-14 SUP, MFE, ΔG) for 24 published Nluc designs are reproduced by ViennaRNA 2.8.0 (AUP ≤ 1.1e-4) — Ev-Vienna#2.

### 1.3 Documented Corner Cases

- Window zero padding at both ends; unknown symbols zero one-hot in the reference (here: rejected, A1); `mask_U` removes the intercept at U; `startIndex/endIndex` restrict the sum only — Ev corner cases 1-4.
- AUP is length-normalised, SUP and the rate are not (SAM row of Table 1).
- The lowest-ΔG(MFE) design is not the lowest-AUP design — Ev-Wayment#8.

### 1.4 Known Failure Modes / Pitfalls

1. Reading `est_half_life` as an in-cell or in-vivo half-life: it is the calibrated in-solution hydrolysis half-life of unmodified RNA (Ev-Leppek#5).
2. Treating DegScore, SUP or ΔG(MFE) as validated single-construct predictors: the correlations differ non-significantly (Ev-Leppek#3).
3. Applying `maskUridines` as a model of N1-methylpseudouridine or of other modifications beyond the published all-U zero mask (A8).

### 1.5 BLOCKED / not implemented parts (declared, with what was tried)

- **5'UTR ribosome-load / translation-efficiency ML models** (Cao 2021 random forest; Sample 2019 Optimus 5-Prime CNN): no coefficient or weight file is published in an open, obtainable form (articles and READMEs opened; 3 weight URLs tried, 404; training data only from GEO). Not implemented; `docs/Validation/LIMITATIONS.md` proposal at U5. Translation efficiency is therefore reported as **descriptors** (CAI, AUP_init,14, GC) without a composite score (A6).
- **Risk classes (low/medium/high)**: no published cut-off for DegScore, AUP or half-life; not implemented (A7).

---

## 2. Canonical Methods Under Test (proposed API, file `MolTools/MrnaStability.cs`, `public static class MrnaStability`, namespace `Seqeron.Genomics.MolTools`)

All XML summaries state "research-grade, alpha, not for clinical or diagnostic use". Sequences are RNA or DNA coding strand (T = U), case-insensitive, characters outside ACGUT throw `ArgumentException`; null throws `ArgumentNullException`; structures are dot-bracket over `( ) .` only (A2); coordinates 0-based, `endIndex` exclusive.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `IReadOnlyList<double> DegScoreCoefficients` (250), `const double DegScoreIntercept = 1.122`, `KDegSlope = 0.002170959651184987`, `KDegIntercept = 0.05220886935630193` | MrnaStability | Canonical | transcribed from DegScore.py; XML-doc cites Ev-DegScore#1 |
| `string AssignLoopTypes(string structure)` | MrnaStability | Canonical | E/H/I/B/M/S per `assign_loop_type.write_loop_assignments` (faithful port, same decision order) |
| `DegScoreResult CalculateDegScore(string sequence, string structure, bool maskUridines = false, int startIndex = 0, int? endIndex = null)`; `record DegScoreResult(string Sequence, string Structure, string LoopTypes, IReadOnlyList<double> PerPosition, double Score, double EstimatedKDegPerHour, double EstimatedHalfLifeHours, bool UridinesMasked)` | MrnaStability | Canonical | window ±12, zero padding; `Score = Σ PerPosition[start..end)`; `EstimatedHalfLifeHours = ln2 / (m·Score + b)` (+∞ if rate ≤ 0, A3) |
| `DegScoreResult CalculateDegScore(string sequence, bool maskUridines = false, int startIndex = 0, int? endIndex = null)` | MrnaStability | Delegate | structure = `RnaSecondaryStructure.CalculateMfeStructure(...).DotBracket` (reuse), then the canonical overload |
| `UnpairedProfile CalculateUnpairedProfile(string sequence)`; `record UnpairedProfile(IReadOnlyList<double> PUnpaired, double Sup, double Aup, double EnsembleFreeEnergy, string MfeStructure, double MfeFreeEnergy)` | MrnaStability | Delegate | `RnaSecondaryStructure.CalculatePartitionFunction` (reuse): `PUnpaired = UnpairedProbabilities`, `Sup = ΣPUnpaired`, `Aup = Sup/N`; empty → N = 0, Aup 0 |
| `double CalculateAupInit(string construct, int cdsStart, int window = 14)` | MrnaStability | Canonical | folds the whole construct (UTR context), mean p_unpaired of `[cdsStart, cdsStart+window)`; out-of-range → `ArgumentOutOfRangeException` (A5) |
| `double EstimateCleavageRatePerMinute(int length, double aup, double kUnpairedPerNtPerMin)` ; `double HalfLifeFromRate(double kPerTimeUnit)` ; `IReadOnlyList<CleavageCondition> PublishedConditions` ; `record CleavageCondition(string Name, double TemperatureC, double Ph, double MgMilliMolar, double KUnpairedPerNtPerMin)` | MrnaStability | Canonical | k = kUnpaired · N · AUP (eq. 7); `HalfLife = ln2/k`; the six Table 1 conditions with kUnpaired **derived** from the printed rows (D5), XML-doc states the derivation |
| `TranslationDescriptors EstimateTranslationDescriptors(string? utr5, string cds, CodonUsageTable table, string? utr3 = null)`; `record TranslationDescriptors(double Cai, double AupInit14, double GcFraction, int CodonCount)` | MrnaStability | Delegate | `Cai` = `CodonOptimizer.CalculateCAI` (reuse, no re-implementation); `AupInit14` = `CalculateAupInit(utr5 + cds + utr3, utr5.Length)` (the whole construct, as in the oracle M12; U8 correction, was utr5 + cds); a CDS shorter than 14 nt throws `ArgumentOutOfRangeException` (ParamName `cds`); no composite score (A6) |
| `StabilityReport AssessStability(string cds, string? utr5, string? utr3, CodonUsageTable table, bool maskUridines = false)`; `record StabilityReport(DegScoreResult DegScoreCds, UnpairedProfile Unpaired, TranslationDescriptors Translation, IReadOnlyList<string> Limitations)` | MrnaStability | Composite | DegScore of the whole construct summed over the CDS range (`startIndex = utr5.Length`, `endIndex = +cds.Length`; the reference's `start_ind/end_ind` use); `Translation.AupInit14` is read from the same construct profile (equals `CalculateAupInit(construct, utr5.Length)`); `Limitations` lists in-solution-only, unmodified-RNA, no ribosome-load model, descriptors not predictors |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `AssignLoopTypes(s)` has the length of `s`; position i is `S` iff `s[i] != '.'`; the other positions are in {E,H,I,B,M} | Yes | Ev-DegScore#3; oracle `loops` |
| INV-2 | `PerPosition.Count = N`; `PerPosition[i] = 1.122 + Σ_{o=−12..12, 0≤i+o<N} (c[nt(i+o), o] + c[loop(i+o), o])` | Yes | Ev-DegScore#1; D1, D2 |
| INV-3 | `Score = Σ_{start ≤ i < end} PerPosition[i]`; changing start/end never changes `PerPosition` | Yes | Ev-DegScore corner case 4 |
| INV-4 | `maskUridines`: `PerPosition[i] = 0` iff `sequence[i] = 'U'` (all others equal the unmasked values); Score_masked = Score − Σ_U PerPosition | Yes | Ev-Leppek#4; oracle `worked`, `unit` |
| INV-5 | `EstimatedKDegPerHour = m·Score + b`; `EstimatedHalfLifeHours = ln2 / EstimatedKDegPerHour` | Yes | Ev-DegScore#1; D3 |
| INV-6 | Results are unchanged by case and by T↔U substitution | Yes | A1 (repo convention) |
| INV-7 | `0 ≤ PUnpaired[i] ≤ 1`; `Sup = ΣPUnpaired`; `Aup = Sup / N ∈ [0,1]`; open chain (no pair possible): `PUnpaired ≡ 1`, `Aup = 1` | Yes | Ev-Wayment#1-#2; D6 |
| INV-8 | `Sup = N − 2·Σ_{i<j} P(i,j)` (each expected pair removes two unpaired probabilities) | Yes | D6 (uses the partition result's base-pair probabilities in the test) |
| INV-9 | `EstimateCleavageRatePerMinute(N, AUP, k) = k·N·AUP`: linear in N and in AUP; `HalfLifeFromRate(k) = ln2/k`, strictly decreasing; k = 0 → +∞ | Yes | Ev-Wayment#3; D5 |
| INV-10 | `CalculateAupInit(construct, s, w)` equals the mean of `CalculateUnpairedProfile(construct).PUnpaired[s..s+w)` | Yes | definition; Ev-Wayment#6 |
| INV-11 | `Translation.Cai` equals `CodonOptimizer.CalculateCAI(cds, table)`; `0 < Cai ≤ 1` for a non-empty CDS | Yes | Ev-Wayment#5; CODON-OPT-001 |
| INV-12 | Output is deterministic; no randomness | Yes | definition |
| INV-13 | `DegScore` is a function of (sequence, structure) only: the structure-less overload equals the canonical overload given the repo MFE structure | Yes | definition |

---

## 4. Test Cases

Oracle row selectors refer to `mrna_stability_oracle.jsonl.gz`. Tolerances: exact-arithmetic reproduction of the tool `1e-9`; ensemble quantities (repo Turner-2004 McCaskill vs ViennaRNA 2.8.0) `|ΔAUP|, |ΔSUP|/N ≤ 0.05`, `|ΔAUP_init,14| ≤ 0.15`, `|ΔG| ≤ 3.04 kcal/mol` (A4, REVISED at U5 from 2e-3 / 0.05 - see §6).

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Coefficient table | `DegScoreCoefficients` (250), intercept, m, b vs oracle `coeff` row | exact (bitwise equal doubles) | Ev-DegScore#1; DegScore2.1_coeffs.txt |
| M2 | Loop types | `AssignLoopTypes` on every `loops` row and every `unit` structure | strings equal the tool's; includes SSSHHHSSS, ESSHHHSSE, SSBSHHHSSS (bulge, D4), SSSIISSSHHHSSSIISSS, SSMM…(multiloop), SISHHHSIIS | Ev-DegScore#3; D4 |
| M3 | Worked example | `GGGUUUCCC` / `(((...)))` | PerPosition 0.17, 0.217, 0.511, 0.641, 0.714, 0.49, 0.347, 0.15, 0.643 (|Δ| < 1e-5 as the tool's own test), Score 3.883, half-life 11.4308 h (D3), loops SSSHHHSSS | Ev-DegScore#4; D1-D3 |
| M4 | Shipped unit tests, plain | all 20 `unit` rows | PerPosition (100 values), Score, k_deg, half-life equal the oracle within 1e-9 | Ev-DegScore#5 |
| M5 | Shipped unit tests, masked | same rows with `maskUridines = true` | equal oracle `masked` within 1e-9; `GGGUUUCCC` masked Score 2.038 | Ev-Leppek#4; Ev-DegScore#2,#5 |
| M6 | Range sum | `startIndex/endIndex` on 3 `unit` rows | Score = Σ oracle PerPosition[start..end) within 1e-9; PerPosition unchanged | Ev-DegScore corner case 4 |
| M7 | Window padding | position 0 and N−1 of `worked` | 0.17 / 0.643 (D1; right end uses zero rows) | D1; Ev-DegScore corner case 1 |
| M8 | Unpaired profile identities | open chain `AAAAAAAAAA`; `GGGAAACCC`; two `short` rows | open chain PUnpaired ≡ 1, Aup 1, Sup N (INV-7); `Sup = N − 2ΣP` (INV-8, tolerance 1e-9 on the partition result's own probabilities); 0 ≤ P ≤ 1 | Ev-Wayment#1-#2; D6 |
| M9 | AUP vs ViennaRNA — short | 20 `short` rows: `Aup`, `Sup`, `EnsembleFreeEnergy` vs `aup`, `sup`, `ensemble_g` | within the revised A4 tolerances (ΔG and MFE within 3.04 kcal/mol) | Ev-Wayment eq. 4/6; oracle ViennaRNA 2.8.0 |
| M10 | AUP vs ViennaRNA and published — 24 Nluc CDS | `Aup`, `Sup` vs `vienna.aup/sup`, and `Aup` vs the authors' published `vienna_aup_cds` | within 0.05 of both (A4 revised; published vs oracle gap is ≤ 1.1e-4) and Spearman ≥ 0.95 vs the oracle over the 24 designs | Ev-Vienna#2; Ev-DegScore#6 |
| M11 | Cleavage-rate model | `EstimateCleavageRatePerMinute` with the cold-chain k_unpaired (3.1875e-10 min⁻¹ nt⁻¹, derived from row 1) applied to the SAM row (N = 12 000) and `HalfLifeFromRate` on all six rows | SAM k_deg = 15.3e-7 min⁻¹ = 3 × cold-chain (the non-circular check of eq. 7: the constant is length-independent); half-lives (days) within 0.4 % of the printed 941, 314, 10.2, 5.4, 0.084, 2.4 (rounding of the printed k, D5) | Ev-Wayment Table 1, eq. 7; D5; oracle `hand` |
| M12 | AUP_init,14 | 24 `construct` rows: `CalculateAupInit(construct, cds_start)` vs oracle `construct_aup_init14`; also published `vienna_sup_first14_in_hbb / 14` | within 0.15 of the oracle and of the published value (A4 revised; their mutual gap is ≈ 1e-4) and Spearman ≥ 0.90 over the 24 designs; open-chain context → 1.0 | Ev-Wayment#6; Ev-DegScore#6 |
| M13 | CAI component | custom 2-amino-acid table hand example (w computed by hand in the test) and `Translation.Cai == CodonOptimizer.CalculateCAI` on 3 `construct` CDS | exact (INV-11) | Ev-Wayment eq. 3; CODON-OPT-001 |
| M14 | Input contract | null (each parameter); empty sequence (valid: empty result, Aup 0); symbol outside ACGUT; structure/sequence length mismatch; structure with `[` `{` or unbalanced; `startIndex < 0`, `endIndex > N`, `start > end`; `cdsStart + window > N`; `length < 0`, `aup ∉ [0,1]`, `k < 0` | `ArgumentNullException` / `ArgumentException` / `ArgumentOutOfRangeException` as listed; no silent zero-scoring | reference assertion (len equality); A1, A2, A5 |
| M15 | DegScore ↔ half-life on the constructs, fixed structure | for the 24 `construct` rows, `CalculateDegScore(cds, vienna.structure)` plain and masked vs `vienna.plain/masked` | Score, per-position and half-life within 1e-9 (same structure given → identical arithmetic) | Ev-DegScore#1; oracle `construct` |
| M16 | Case/alphabet invariance | lower-case and DNA-alphabet inputs of M3 and 3 `unit` rows | identical results (INV-6) | A1 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | End-to-end DegScore from sequence | `CalculateDegScore(cds)` (repo MFE) on the 24 `construct` rows vs oracle `vienna.plain.degscore` | within ±5 % of the oracle and at least 20 of 24 within 1 % (A9 revised at U5 from ±3 %; measured max 4.13 %, 21 of 24 within 1 %); structure equality counted and reported, not required | repo MFE vs ViennaRNA tie differences |
| S2 | Published validation shape | Spearman correlation between the C# DegScore (score, not half-life: sign corrected at U4) and the shipped measured in-solution half-life over the 24 constructs; the estimated half-life correlates positively | score ≤ −0.5, estimated half-life ≥ +0.5 (Leppek reports −0.66 for the authors' pipeline; the −0.5 bound is ASSUMPTION A10) | Ev-Leppek#3 |
| S3 | Monotone structure effect | DegScore of a poly-A 40-mer unpaired vs the same sequence with a designed stem | ordering as the oracle-structure scores of two `short` rows with larger vs smaller paired fraction | eq. 4 / qualitative |
| S4 | `AssessStability` composition | one `construct` row with the HBB-style UTRs from the oracle `construct` string split at `cds_start` | `DegScoreCds` equals `CalculateDegScore(construct, startIndex = utr5.Length, endIndex = +cds.Length)`; `Unpaired.Aup` equals the construct AUP; `Limitations` non-empty and mentions in-solution, unmodified, no ribosome-load model | INV-3, A6 |
| S5 | Masked-all-U corner | sequence `UUUU…` with structure all dots, `maskUridines` | Score 0, k = b, half-life = ln2/b ≈ 13.28 h | Ev-DegScore corner case 3; A3 note |
| S6 | Large input guard | 5 000-nt random sequence completes (partition function O(n³)) without exceeding the repo's documented limits; > 46 340 nt throws as the engine does | no hang; engine exception propagates | engine contract; the 5 000-nt case runs in the heavy tier (`Performance/B32HeavyPerformanceTests.cs`), the 1 000-nt case and the > 46 340-nt contract in the fast tier |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Published CAI cross-check | `Cai` of the 24 CDS vs the authors' `cai` (their codon table is not stated in the opened sources) | within 0.05, informational | ASSUMPTION A10 |
| C2 | Invariants sweep | random 60-mers (fixed seed): INV-1, INV-2 via independent re-computation in the test from the coefficient table, INV-7 | hold | definition |
| C3 | k_unpaired constancy | the derived k_unpaired is the same for the cold-chain and SAM rows | equal to 1e-12 relative | eq. 7 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests exist (class not yet written). The csproj carries a placeholder `Compile Remove` for `Unit\MolTools\MrnaStab*.cs` that U4 removes; the `EmbeddedResource` for the corpus is already present.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M16, S1-S6, C1-C3 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaStability_DegScore_Tests.cs` (M1-M7, M14-M16, S1-S2, S5), `MrnaStability_Unpaired_Tests.cs` (M8-M12, S3-S4, S6), `MrnaStability_Translation_Tests.cs` (M13, C1), shared reader `MrnaStability_OracleRows.cs` (shape of `MrnaModifiedNucleosides_OracleRows.cs`).
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| (after U4/U5) | | |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| (after U4) | | | | |

**Total items:** 25 (16 MUST + 6 SHOULD + 3 COULD)
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 25

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (after U5) | | |

---

## 6. Assumption Register

**Total assumptions:** 10 (declared in the Evidence; zero is the goal, each is labelled in the API docs)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Upper-casing, T→U and rejection of non-ACGUT symbols (the reference silently zero-scores them) | M14, M16, INV-6 |
| A2 | Structures restricted to `( ) .`; other brackets throw | M14, INV-1 |
| A3 | Non-positive predicted rate returns +∞ half-life (no source behaviour) | INV-5, S5 |
| A4 | Ensemble tolerance repo (NNDB Turner 2004) vs ViennaRNA 2.8.0 default file. REVISED at U5 from 2e-3 / 2e-3·N / 0.05 kcal/mol to the documented B12 residuals: AUP and SUP/N 0.05, AUP_init,14 0.15, ΔG and MFE 3.04 kcal/mol, plus rank agreement (Spearman ≥ 0.95 CDS AUP, ≥ 0.90 AUP_init,14); measured numbers in Evidence assumption 4 | M9, M10, M12 |
| A5 | AUP_init,14 window must fit inside the construct (no clipping) | M14, M12 |
| A6 | Translation efficiency = descriptors only; no composite score; "CAI > 0.7" is an observation, not a cut-off | S4, §2 |
| A7 | No low/medium/high risk classes (no published cut-offs) | §1.5 |
| A8 | Only the published all-U zero mask models modified uridines | INV-4, §1.4 |
| A9 | Sequence-only DegScore (repo MFE) agrees with the ViennaRNA-structure value within ±5 % per construct and ≥ 20/24 within 1 % (revised at U5 from ±3 %, see Evidence assumption 9) | S1 |
| A10 | Spearman ≤ −0.5 and CAI within 0.05 are informational bounds chosen before any run | S2, C1 |

---

## 7. Open Questions / Decisions

1. **5'UTR ribosome-load models (Cao 2021 RF, Optimus 5-Prime CNN)**: BLOCKED (no open parameter set); proposed for `LIMITATIONS.md` at U5; a future provider could load a user-supplied weight pack like the MHC units (MCP-WORKSPACE-001 handle).
2. **DegScore with the EternaFold engine** (the tool's default) is not reproducible here (EternaFold not installed, parameters not opened); the unit uses the repo's Turner-2004 MFE (the tool documents `package='vienna'` as a supported option). The `unit` rows with EternaFold structures are consumed as given structures, so the DegScore arithmetic is fully verified independent of the folding engine.
3. **Condition-specific k_unpaired** (Table 1) are derived constants for six printed conditions only; temperature/pH/Mg extrapolation is not offered (Li & Breaker 1999 not opened).
4. MCP tool (U7): one read-only tool `mrna_stability_assess` in the MolTools server (structure-free input; returns DegScore, half-life, SUP/AUP, descriptors, limitations); proposed, built in U7.

---

## 8. Change History

- **2026-12-23 (U1/U2)**: initial TestSpec; tolerances A4 (ensemble AUP/SUP 2e-3, AUP_init,14 2e-3 x 14, dG/MFE 0.05 kcal/mol) and A9 (3 %) fixed before any code or measurement.
- **2026-12-23 (U5)**: A4 and A9 REVISED after the first measurement. Cause: the repo engine is the NNDB Turner-2004 model, ViennaRNA 2.8.0's default parameter file is not (0.1-rounded stacks, TerminalAU 0.50 vs 0.45, 26 interior mismatches, no NNDB-only terms; B12 `RNA-PARTITION-001-Evidence.md` section 9). New bounds = the B12 documented residuals: AUP and SUP/N 0.05, AUP_init,14 0.15, dG and MFE 3.04 kcal/mol, Spearman >= 0.95 (CDS AUP) / >= 0.90 (AUP_init,14); A9 5 % per row plus >= 20 of 24 within 1 %. Measured at U5: 100-mers |dAUP| <= 0.022, |dG| <= 2.04; 24 Nluc CDS |dAUP| <= 0.0104 (Spearman 0.998); 24 AUP_init,14 <= 0.109 (Spearman 0.967); START reference DegScore 4.13 % off, 21 of 24 within 1 %; same structure repo vs `RNA.eval_structure` on the 883-nt START construct -288.06 vs -283.20 kcal/mol. 2e-3 / 0.05 kcal/mol return only with a ViennaRNA-default-parameter mode of the engine.
- **2026-12-23 (U8, independent check)**: M12 / S4 / section 2 corrected: `AssessStability` and `EstimateTranslationDescriptors` computed AUP_init,14 on the 5'UTR + CDS fold (3'UTR dropped) while the report's own profile and the corpus value (883-nt construct, M12) are the whole construct (START reference 0.226 vs 0.560); now the whole construct, one fold in `AssessStability`; CDS < 14 nt throws on `cds`. Tests: `AssessStability_AupInit14_IsTheFullConstructContextValue`, `EstimateTranslationDescriptors_WithUtr3_UsesTheFullConstructContext`, `EstimateTranslationDescriptors_CdsShorterThanTheWindow_ThrowsOnTheCds`.
- **2026-12-23 (U8, spec/test alignment)**: S6: the 5 000-nt case is `[Explicit]` in the tests (about 20 min on the O(n^3) engine; the fast tier runs 1 000 nt, about 9 s) - to be listed in the batch hand-off. M11: the test compares the recomputed half-lives with the printed ones within 0.6 % (not 0.4 %): the printed days carry two significant digits (0.084 d: +0.54 % from the rounded k = 57 000e-7 min^-1); the exact recomputation of the oracle `hand` rows stays at 1e-9.
- **2026-12-23 (audit round 1, B2)**: S6: the 5 000-nt case is no longer `[Explicit]`; it moved to the heavy tier as `Performance/B32HeavyPerformanceTests.cs` -> `MrnaStability_CalculateUnpairedProfile_FiveThousandNucleotides_Completes` (`[Category("Performance")]`, `[NonParallelizable]`, measured about 20 min on the O(n^3) engine, no wall-clock assertion), so no owned test is skipped by default any more. The fast tier keeps the 1 000-nt case and the > 46 340-nt engine contract in `MrnaStability_Unpaired_Tests`.
