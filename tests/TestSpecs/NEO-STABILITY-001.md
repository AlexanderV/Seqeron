# Test Specification: NEO-STABILITY-001

**Test Unit ID:** NEO-STABILITY-001
**Area:** Oncology
**Algorithm:** pMHC-I complex stability (half-life) - published NetMHCstabpan conventions, executable adapter, training-table reader
**Status:** ☐ In Progress (U3 - TestSpec written from the Evidence before any code)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

> Research-grade, alpha, not for clinical or diagnostic use. Gap item 49 (docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md). Batch B31, tier 3.
> **Scope decision (Evidence section 0):** the proprietary NetMHCstab / NetMHCstabpan networks are never embedded or re-derived; the library provides (a) the published, verified arithmetic of the method, (b) an adapter for a caller-installed `netMHCstabpan`, (c) a reader of the published training table. BIMAS half-time stays in ONCO-MHC-001 (not wrapped, not duplicated).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | Rasmussen et al. 2016, J Immunol 197:1517 (NetMHCstabpan paper) | 1 | https://doi.org/10.4049/jimmunol.1600582 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC4976001 | 2026-12-23 |
| S2 | DTU NetMHCstabpan 1.0 service documentation, counts.xls, data.tar.gz | 2 | https://services.healthtech.dtu.dk/services/NetMHCstabpan-1.0/ | 2026-12-23 |
| S3 | Stability.txt (the paper's published training set, 28 166 rows / 75 alleles) | 1 | https://services.healthtech.dtu.dk/suppl/immunology/NetMHCstabpan-1.0/Stability.txt | 2026-12-23 |
| S4 | openvax/mhctools 4.38.1 `parse_netmhcstabpan`, `NetMHCstabpan` wrapper + tests (Apache-2.0) | 3 | https://github.com/openvax/mhctools ; https://pypi.org/project/mhctools/4.38.1/ | 2026-12-23 |
| S5 | DTU academic licence of netMHCstabpan (form not submitted) | 2 | https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCstabpan&version=1.0&packageversion=1.0b&platform=Linux | 2026-12-23 |
| S6 | pVACtools `netmhc_stab.py` (BSD-3-Clause-Clear) | 3 | https://github.com/griffithlab/pVACtools | 2026-12-23 |
| S7 | Jorgensen et al. 2014, Immunology 141:18 (NetMHCstab; abstract level; service discontinued) | 1 (abstract only) | https://doi.org/10.1111/imm.12160 | 2026-12-23 |

### 1.2 Key Evidence Points

1. Target transform `s = 2^(-t0/th)`, th in hours, global `t0 = 1 h` selected (PCC 0.676) - S1; the real tool's printed (Prediction, Thalf) pairs obey it within rounding (D2, five pairs).
2. Zero half-life is a legitimate value (decoys = 0 h; 5 679 of 28 166 training rows = 0.00) - S1, S3.
3. %Rank is "to a set of 200.000 random natural peptides", lower = more stable (`.thr` structure) - S2.
4. Strong/weak rank thresholds 0.5 / 2 (%) - S4 header, S6 form parameters.
5. Stable half-life threshold 2 h (ligand/epitope analyses) and 1 h (balanced sets) - S1.
6. Affinity/stability integration: weighted average 0.8:0.2 default; combined rank = harmonic mean of ranks - S1.
7. Output format and 0-based `pos` of netMHCstabpan 1.0; error texts - S4, S6.
8. Command-line flags `-p -a -l -f`, `-listMHC`; one length per run - S4.
9. Training table format `HLA Pep Thalf` - S3.
10. Proprietary licence: only a caller-installed executable may be used - S5.

### 1.3 Documented Corner Cases

Zero half-life; 0.1 h assay floor; non-9-mer approximation; nearest-training-allele substitution with a reported distance; non-standard residues become X; unknown allele error; queue/run failures (Evidence "Documented Corner Cases").

### 1.4 Known Failure Modes / Pitfalls

1. Storing Thalf(h) in an IC50 field (mhctools regression) - S4: the C# record keeps hours in `HalfLifeHours` only.
2. Treating 0.00 as missing - S4.
3. Assuming 1-based `pos` as in NetMHCpan 3+/4 - S4 (netMHCstabpan is 0-based and 0 in peptide mode).
4. Mixing lengths in one run - S4.3 (grouped per length).

---

## 2. Canonical Methods Under Test

New file: `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PmhcStability.cs` (partial `OncologyAnalyzer`, namespace `Seqeron.Genomics.Oncology`; nested public types exactly like `PmhcScoringMatrix`). The README B31 row names no file for this unit; the lead may rename (e.g. into `AntigenProcessing.cs`) without changing the API.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `double HalfLifeToStabilityScore(double halfLifeHours, double rescalingThresholdHours = StabilityRescalingThresholdHours)` | OncologyAnalyzer | Canonical | `2^(-t0/th)`; th = 0 -> 0; th = +inf -> 1 |
| `double StabilityScoreToHalfLife(double score, double rescalingThresholdHours = StabilityRescalingThresholdHours)` | OncologyAnalyzer | Canonical | inverse `-t0/log2(s)`; 0 -> 0; 1 -> +inf |
| `double CalculateStabilityPercentRank(double halfLifeHours, IReadOnlyList<double> backgroundHalfLivesHours)` | OncologyAnalyzer | Canonical | `100 * #{b >= q} / N` (ASSUMPTION A4) |
| `StabilityRankLevel ClassifyStabilityRank(double percentRank, double strongThreshold = 0.5, double weakThreshold = 2.0)` | OncologyAnalyzer | Canonical | `<= strong` Strong, `<= weak` Weak, else None |
| `StabilityClass ClassifyStability(double halfLifeHours, double thresholdHours)` | OncologyAnalyzer | Canonical | `>= threshold` Stable (ASSUMPTION A9); constants `StableHalfLifeThresholdHours = 2.0`, `BinderHalfLifeThresholdHours = 1.0` |
| `string ToNetMhcStabPanAlleleName(string allele)` | OncologyAnalyzer | Canonical | `HLA-A*02:01 -> HLA-A02:01` |
| `IReadOnlyList<string> BuildNetMhcStabPanArguments(string allele, int peptideLength, string inputFilePath)` | OncologyAnalyzer | Canonical | `["-p","-a",<allele>,"-l",<len>,"-f",<path>]` |
| `IReadOnlyList<PmhcStabilityPrediction> ParseNetMhcStabPanOutput(string stdout)` | OncologyAnalyzer | Canonical | pure parser; thresholds and distance read from the header |
| `IReadOnlyList<PmhcStabilityPrediction> PredictStabilityWithNetMhcStabPan(IReadOnlyList<string> peptides, string allele, Func<NetMhcStabPanRequest, string> runner)` | OncologyAnalyzer | Canonical | adapter; `runner` executes the caller-installed tool and returns its stdout (the process runner itself is NEO-EXTERNAL-001's) |
| `IReadOnlyList<StabilityMeasurement> ParseStabilityTrainingTable(IEnumerable<string> lines)` | OncologyAnalyzer | Canonical | reads `HLA Pep Thalf` |
| `double CombineAffinityAndStabilityScores(double affinityScore, double stabilityScore, double affinityWeight = DefaultAffinityWeight)` | OncologyAnalyzer | Canonical (COULD) | weighted average (A5) |
| `double CombineRanksHarmonic(double affinityRank, double stabilityRank)` | OncologyAnalyzer | Canonical (COULD) | harmonic mean (A6) |
| `PredictBindingHalfLifeBimas` | OncologyAnalyzer (ONCO-MHC-001) | Delegate / not part of this unit | referenced in docs only |

**Proposed public types and constants (all in `OncologyAnalyzer`, XML docs cite S1-S6; every summary states "research-grade, alpha, not for clinical or diagnostic use"; the NetMHCstabpan licence is the caller's):**

```csharp
public const double StabilityRescalingThresholdHours = 1.0;     // t0, Rasmussen 2016
public const double StableHalfLifeThresholdHours = 2.0;         // Rasmussen 2016, ligand/epitope analyses
public const double BinderHalfLifeThresholdHours = 1.0;         // Rasmussen 2016, balanced sets
public const double StrongStabilityRankThresholdPercent = 0.5;  // netMHCstabpan default
public const double WeakStabilityRankThresholdPercent = 2.0;    // netMHCstabpan default
public const double DefaultAffinityWeight = 0.8;                // server default 0.8:0.2
public const int MinStabilityPeptideLength = 8;                 // 8-14-mers
public const int MaxStabilityPeptideLength = 14;

public enum StabilityClass { Unstable, Stable }
public enum StabilityRankLevel { None, Weak, Strong }

public readonly record struct PmhcStabilityPrediction(
    string Peptide, string Allele, int Offset, string Identity,
    double StabilityScore, double HalfLifeHours, double PercentRank, StabilityRankLevel RankLevel,
    string? NearestTrainingAllele, double? DistanceToTrainingData);

public readonly record struct StabilityMeasurement(string Allele, string Peptide, double HalfLifeHours);

public readonly record struct NetMhcStabPanRequest(
    string Allele, int PeptideLength, IReadOnlyList<string> Peptides, Func<string, IReadOnlyList<string>> ArgumentsForInputFile);
```
`PmhcStabilityPrediction.StabilityScore` is computed from `HalfLifeHours` with the verified transform (the tool prints Prediction with 3 decimals; the parser reads the printed Prediction, the record keeps the printed value, and tests assert it equals the transform of the printed half-life within the rounding interval).

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `HalfLifeToStabilityScore` is in [0,1], strictly increasing in half-life, `score(t0 h; t0) = 0.5` | Yes | S1.2 (closed form) |
| INV-2 | `StabilityScoreToHalfLife(HalfLifeToStabilityScore(h)) = h` (relative 1e-12) for h in (0, 1e3] | Yes | S1.2 |
| INV-3 | The transform reproduces every (Prediction, Thalf(h)) pair printed by NetMHCstabpan 1.0 within the rounding interval | Yes | D2 (real tool output, S4) |
| INV-4 | `CalculateStabilityPercentRank` is in [0,100], non-increasing in half-life, equals 100 at or below the background minimum | Yes | S2.3 / S2.6 (+A4 for ties) |
| INV-5 | `ClassifyStabilityRank` is monotone: lower rank never gives a weaker level | Yes | S4.1 |
| INV-6 | Parser output order = row order; `Offset` is the tool's 0-based `pos` | Yes | S4.2 |
| INV-7 | Parsed values equal the reference parser (mhctools 4.38.1) on the fixtures | Yes | D4a |
| INV-8 | The adapter returns one prediction per input peptide, in input order, for each allele | Yes | S4.3 (+A10) |
| INV-9 | Peptide-length grouping: one runner call per distinct length | Yes | S4.3 |
| INV-10 | No half-life is ever written into an affinity/IC50 field (no such field exists) | Yes | S4 pitfall |
| INV-11 | The library embeds no NetMHCstabpan weights/thresholds and starts no process itself | Yes (architecture test) | S5 |
| INV-12 | Combined affinity/stability score lies between its two inputs for weight in [0,1] | Yes | S1.7 (A5) |

---

## 4. Test Cases

Test file: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_PmhcStability_Tests.cs` (+ `OncologyAnalyzer_NetMhcStabPan_Tests.cs` for the adapter/parser, one file per canonical feature). Corpora: `TestData/NetMHCstabpan/*.jsonl.gz` via `OracleData` (generator `tools/review/oracles/B31/neo_stability_oracle.py`).

### 4.1 MUST Tests (Required - every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Transform hand values | `HalfLifeToStabilityScore(1)`, `(2)`, `(0.5)`, `(0)`, `(+inf)` with t0 = 1 | 0.5, 0.70710678118 (Within 1e-12), 0.25, 0, 1 | S1.2; hand computations |
| M2 | Transform grid (oracle) | all 33 rows of `stability_transform` (t0 in {0.5,1,2}) | equal to oracle (Within 1e-12 relative) | S1.2, D1 |
| M3 | Inverse hand values + round trip | `StabilityScoreToHalfLife(0.5)=1`, `(0.25)=0.5`, `(0)=0`, `(1)=+inf`; round trip on the grid | exact / Within 1e-12 | S1.2, D1 |
| M4 | Transform vs the real tool's printed output | for each of the 5 rows of `stability_tool_consistency`: `StabilityScoreToHalfLife(printed Prediction)` rounds (2 dp) to the printed Thalf, and printed Thalf lies inside `[thalfLow-0.005, thalfHigh+0.005]` | all 5 consistent (t0 = 1 h confirmed) | S4.1/S4.5 via D2 |
| M5 | %Rank on the seeded background | all 9 rows of `stability_rank_cases` | equal to `percentRank` (Within 1e-12) | S2.3, S2.6, D3 (A4) |
| M6 | %Rank toy hand values | background {0,0,1,2,4}: q=1 -> 60, q=0 -> 100, q=5 -> 0 | exact | hand computation (A4) |
| M7 | Rank level thresholds | 0.5 -> Strong (inclusive), 0.51 -> Weak, 2.0 -> Weak (inclusive), 2.01 -> None; custom thresholds honoured | as listed | S4.1, S6.3 |
| M8 | Parse peptide-mode full output | fixture `peptide_mode_full` | 1 record: HLA-A*02:01, AAAAAAAAAA, Offset 0, Identity PEPLIST, Thalf 0.27, rank 19.00, level None, nearest allele HLA-A02:01, distance 0.000 | S4.1, D4a |
| M9 | Parse FASTA-mode rows | fixture `fasta_mode_three_rows` | offsets 0,1,2; Thalf 0.47/0.44/0.39; ranks 10/11/12; identity p1 | S4.2, D4a |
| M10 | Zero half-life kept | fixture `zero_half_life` | HalfLifeHours = 0.0 (not NaN, not dropped), StabilityScore 0, rank 99 | S4.4, S1.2 |
| M11 | Error output | fixture `error_unknown_allele` | `InvalidOperationException` whose message contains `hla_pseudo` | S4.2, S6.4 |
| M12 | Parser equals the reference parser | every non-error row of `netmhcstabpan_output_parse` | field-by-field equal to the stored mhctools records | D4a (INV-7) |
| M13 | Command line | `BuildNetMhcStabPanArguments("HLA-A*02:01", 9, "/tmp/p.txt")` | `["-p","-a","HLA-A02:01","-l","9","-f","/tmp/p.txt"]`; `ToNetMhcStabPanAlleleName("HLA-A*02:01") = "HLA-A02:01"` and is idempotent on `"HLA-A02:01"` | S4.3, S6.2 (A7) |
| M14 | Adapter with an injected runner | peptides {SIINFEKLL (9), ALDKNLHQL (9), SIINFEKL (8)} -> 2 runner calls (one per length, groups in order of first appearance: 9 then 8); runner receives the peptides of its group; results returned in input order with the values the (fake) stdout gave | counts and order exact | S4.3 (INV-8, INV-9, A8, A10) |
| M15 | Adapter surfaces distance | fake stdout with `Distance to traning data 0.123 (using nearest neighbor HLA-A02:03)` | `DistanceToTrainingData = 0.123`, `NearestTrainingAllele = "HLA-A02:03"` | S6.4 |
| M16 | Training-table reader | the three published rows `HLA-A*02:01 VTTEVAFGL 1.80`, `FVRQCFNPM 0.10`, `FVRTLFQQM 0.10` with and without the header | 3 records with exact allele/peptide/half-life | S3 |
| M17 | Dataset facts | `stability_dataset_stats`: rows 28 166 = paper's "28,166", alleles 75, all 9-mers, counts.xls mismatches empty, first row VTTEVAFGL 1.80 | as stored | S1.3, S2.5, S3 |
| M18 | No embedded model, no process start | architecture test: `OncologyAnalyzer.PmhcStability.cs` contains no `System.Diagnostics.Process`, no embedded resource named like `netmhcstab*`/`*.thr` | passes | S5 (INV-11) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Score argument validation | negative half-life, NaN, t0 <= 0 / NaN / inf; score < 0, > 1, NaN | `ArgumentOutOfRangeException` naming the parameter | contract |
| S2 | Rank validation | null/empty background, NaN in background, negative or NaN half-life | `ArgumentNullException` / `ArgumentException` / `ArgumentOutOfRangeException` | contract |
| S3 | Rank level validation | NaN rank, negative rank, weak < strong thresholds | `ArgumentOutOfRangeException` | contract |
| S4 | Stability class boundary | `ClassifyStability(2.0, 2.0)` Stable (A9), `(1.999,2.0)` Unstable, `(0,..)` Unstable; constants 2.0 and 1.0 | as listed | S1.6, A9 |
| S5 | Adapter input validation | null/empty list, null peptide, length < 8 or > 14, lowercase accepted (upper-cased), residue outside `ACDEFGHIKLMNPQRSTVWYX` rejected, null allele/runner | named exceptions | S2.2, S2.4, S4.3 |
| S6 | Missing/extra rows | runner stdout lacks a requested peptide -> `InvalidOperationException` naming the peptide; stdout with no rows -> same | error | adapter contract |
| S7 | Duplicate peptides | the same peptide twice in the input -> two results, both with the tool's value | order preserved | A10 |
| S8 | Parser tolerance | CRLF line endings, extra blank lines, `#` comments, a trailing BindLevel token after the rank, two allele blocks with two `Distance` lines | parsed rows unchanged, each row carries its own allele block's distance | S4.2 (A2) |
| S9 | Header thresholds drive the level | fixture with `Rank Threshold for Strong 1.000` / `Weak 3.000` and a row at rank 2.5 | Weak (thresholds read from the header, default 0.5/2 when absent) | S4.1, S6.3 |
| S10 | Training-table reader errors | non-numeric half-life, negative half-life, missing column, blank lines | `FormatException` with line number / skipped blanks | S3 |
| S11 | Determinism / invariants | INV-1, INV-4, INV-5 as property checks on seeded values (fixed seed 31) | hold | INV |
| S12 | Large-input rank | background of 200 000 values ranks 1 000 queries | completes, correct against brute force | scale of S2.3 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Weighted average | `CombineAffinityAndStabilityScores(0.6, 0.2) = 0.52`; weights 0, 1, 0.5; weight outside [0,1] or NaN -> exception; INV-12 | exact / Within 1e-12 | S1.7, A5 |
| C2 | Harmonic rank mean | `CombineRanksHarmonic(2, 8) = 3.2`; equal ranks -> same; either 0 -> 0; negative -> exception | exact | S1.7, A6 |
| C3 | Hand-off: real tool | with `netMHCstabpan` installed: ALDKNLHQL / ALHEEVVCV / ALPPTVYEV / AVLGSFSYV / EMASVLFKA on HLA-A*02:01 -> 4.6393 / 10.6011 / 11.8201 / 4.6722 / 1.8404 h (+/-0.01) | Inconclusive (with reason) when the executable is absent | S4.5; academic licence needed |
| C4 | Hand-off: training-table full file | caller-fetched Stability.txt (sha256 5f2c6e82...) parsed: 28 166 rows, 75 alleles, 5 633 peptides, 5 679 zeros | counts equal the stored statistics | S3; file not committed (no licence) |
| C5 | Transform stays consistent with the training floor | `HalfLifeToStabilityScore(0.1) = 2^-10 = 0.0009765625` (the assay floor value) | exact | S3.2, S1.2 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary
- `grep -ri "stabpan\|NetMHCstab\|PmhcStability"` over `tests/` and `src/`: no hits. The unit is new.
- Neighbour tests to mirror: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_*` (BIMAS/SMM in ONCO-MHC-001's file).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M18, S1-S12, C1-C5 | ❌ Missing | to be written at U4 (red) |

### 5.3 Consolidation Plan
- **Canonical files:** `Unit/Oncology/OncologyAnalyzer_PmhcStability_Tests.cs` (transform, rank, classes, combination, training table), `Unit/Oncology/OncologyAnalyzer_NetMhcStabPan_Tests.cs` (arguments, parser, adapter).
- **Remove:** nothing.

### 5.4 Final State After Consolidation
(filled at U5): two files, expected ~18 MUST + 12 SHOULD + 5 COULD tests.

### 5.5 Phase 7 Work Queue
(filled at U4/U5.) **Total items:** 35 | **Done:** 0 | **Blocked:** 0 (C3/C4 are hand-off, reported Inconclusive) | **Remaining:** 35

### 5.6 Post-Implementation Coverage
(filled after U5.)

---

## 6. Assumption Register

**Total assumptions:** 10 (A1-A10, identical to the Evidence register)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Stable/unstable cut-off is a caller argument; 2 h and 1 h only as named constants | S4, `ClassifyStability` |
| A2 | Literal of the `BindLevel` marker unknown; ignored, level derived from %Rank and the header thresholds | M7, M8, S8, S9 |
| A3 | BIMAS half-time is not converted to hours and not wrapped | scope, docs |
| A4 | %Rank tie convention `#{b >= q}/N`; DTU interpolates stored percentile thresholds, so values are the published concept, not bit-identical to DTU ranks for the same background | M5, M6, INV-4 |
| A5 | The 0.8:0.2 weighted average is applied to the two [0,1] network scores | C1 |
| A6 | Unweighted two-term harmonic mean of ranks | C2 |
| A7 | Standalone `-a` allele spelling `HLA-A02:01` | M13 |
| A8 | Mixed lengths are split by the adapter (the tool takes one `-l`) | M14 |
| A9 | The 2 h / 1 h thresholds are inclusive (`>=`), as for the TMB-high cut-off; the paper does not state the boundary | S4 |
| A10 | In peptide mode the tool returns one row per input peptide in input order (`pos` = 0); the adapter matches by peptide string and consumes duplicates in order | M14, S6, S7 |

---

## 7. Open Questions / Decisions

1. **File placement:** README B31 lists no file for this unit; proposed `Oncology/OncologyAnalyzer.PmhcStability.cs`. Lead to confirm or move to `AntigenProcessing.cs`.
2. **Process runner:** `PredictStabilityWithNetMhcStabPan` takes a `Func<NetMhcStabPanRequest,string>` so the unit has no process code. If NEO-EXTERNAL-001 defines a shared runner/executable-locator abstraction, adapt the parameter type (single place) and keep M13-M15 unchanged.
3. **Guard:** no `LimitationPolicy` guard proposed (the tool's output is returned exactly). If NEO-EXTERNAL-001 adds a common guard id for caller-installed executables, apply it here too.
4. **Registry:** NEO-RANK-001 should consume `HalfLifeHours` / `RankLevel` only; BIMAS (ONCO-MHC-001) remains the caller-matrix HLA-A2 route and must not be merged into `PmhcStabilityPrediction` (A3).
5. **MCP (U7):** one tool `neo_stability_parse`/`neo_stability_transform` style over the pure functions; the executable adapter is not an MCP tool without the MCP-WORKSPACE-001 handle model (caller-installed binary) - decision at U7.
6. **LIMITATIONS.md proposal** (text in Evidence section 6) to be added by the lead.
