# Test Specification: ASSEMBLY-REPEAT-001

**Test Unit ID:** ASSEMBLY-REPEAT-001
**Area:** Assembly
**Algorithm:** Assembly repeat analysis (k-mer-count repeat regions, tandem repeats, repeat content, window complexity)
**Algorithm doc:** [docs/algorithms/Assembly/Assembly_Repeat_Analysis.md](../../docs/algorithms/Assembly/Assembly_Repeat_Analysis.md)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect (B10 sweep U3)
**Last Updated:** 2026-11-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | URL | Accessed |
|---|--------|---------------|-----|----------|
| 1 | NCBI WindowMasker (Morgulis et al. 2006): `seq_masker.cpp` (`DoMask`), `seq_masker_window.cpp`, `seq_masker_score_mean.cpp`, `win_mask_gen_counts.cpp` | 3 (reference implementation) | https://raw.githubusercontent.com/ncbi/ncbi-cxx-toolkit-public/master/src/algo/winmask/ | 2026-11-25 |
| 2 | RepeatMasker `ProcessRepeats` (`generateTableOutput`, aggregate statistics) | 3 | https://raw.githubusercontent.com/rmhubley/RepeatMasker/master/ProcessRepeats | 2026-11-25 |
| 3 | Tandem Repeats Finder (Benson 1999, NAR 27:573; TRF 4.10.0 README) via REP-APPROX-001 | 1 / 3 | docs/Evidence/REP-APPROX-001-Evidence.md | (earlier, project) |
| 4 | Linguistic complexity (Troyanskaya 2002; Orlov & Potapov 2004; Rosalind LING) via the canonical `SequenceComplexity` | 1 | doi:10.1093/bioinformatics/18.5.679 | – |

### 1.2 Key Evidence Points

1. WindowMasker: counts are pooled over the genome, both strands (canonical unit; self-complementary unit counted twice); only all-ACGT windows are scored; window score = integer mean of its unit counts; `DoMask` branches on T_extend / T_threshold build inclusive intervals (source 1).
2. RepeatMasker "bases masked" counts each base once; overlapping annotations contribute only the uncovered bases to their class; class lengths add up to the total (source 2).
3. TRF reports an array by alignment score (match 2, mismatch −7, indel −7, Minscore 50), with consensus pattern, fractional copy number and percent matches between adjacent copies (source 3).
4. Window complexity = canonical linguistic complexity, m = 10, N a fifth symbol (source 4).

### 1.3 Documented Corner Cases

- A window that contains a non-ACGT symbol (N, IUPAC, `-`) is skipped; units containing one are not counted (Jellyfish / WindowMasker rule).
- Palindromic even-k unit: both-strand count is 2 × forward count (`win_mask_gen_counts.cpp`).
- TRF: N never matches; a short N-run inside an array is bridged when the array's score outweighs the −7 per N column.
- Repeat content: contained annotations add 0 bases; the same coordinates on different sequences are different bases.

### 1.4 Known Failure Modes / Pitfalls

1. Old window heuristic (step `windowSize/10`) never advanced for `windowSize` < 10 (infinite loop).
2. 80 %-identity-to-first-copy tandem rule: no indels, integer copies, short arrays accepted that TRF rejects.
3. Summing overlapping annotations gave repeat content > 100 %.
4. Private k-mer complexity ≠ published linguistic complexity.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `FindRepetitiveRegions(seqs, k=15, minCopies=3, windowSize=100, bothStrands=true, extendCopies=null)` | GenomeAssemblyAnalyzer | Canonical (WindowMasker model) | counting via `KmerAnalyzer.CountKmers` (`AcgtOnly`) |
| `FindTandemRepeats(seqs, minUnit=2, maxUnit=50, minCopies=3, minScore=50)` | GenomeAssemblyAnalyzer | Delegating | `RepeatFinder.FindApproximateTandemRepeats` (TRF) |
| `CalculateRepeatContent(repeats, genomeLength)` | GenomeAssemblyAnalyzer | Canonical (RepeatMasker accounting) | |
| `CalculateLocalQuality(...).Complexity` | GenomeAssemblyAnalyzer | Delegating | `SequenceComplexity.CalculateLinguisticComplexity` |
| MCP `find_repetitive_regions`, `find_tandem_repeats`, `repeat_content` | ChromosomeTools | Wrapper | delegate |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Regions are inclusive [Start, End] of triggering windows, never overlap, ordered per sequence | Yes | Source 1 |
| INV-2 | Region ⇒ at least one window with mean unit count ≥ T_threshold | Yes | Source 1 |
| INV-3 | Total = distinct annotated bases; Σ class lengths = Total | Yes | Source 2 |
| INV-4 | FindTandemRepeats rows = TRF rows filtered by period / copies | Yes | Source 3 |
| INV-5 | Complexity = canonical LC of the window | Yes | Source 4 |

---

## 4. Test Cases

### 4.1 MUST Tests (`GenomeAssemblyAnalyzer_RepeatAnalysis_Tests`)

| ID | Test Case | Expected Outcome | Test |
|----|-----------|------------------|------|
| M1 | WindowMasker oracle (14 fixtures of 3000/3000) | intervals + copies identical | `FindRepetitiveRegions_MatchesWindowMaskerOracle` |
| M2 | (CAG)×200 | [0,599], copies 199 | `FindRepetitiveRegions_TandemArray_OneRegionWithMaxUnitCount`, `GenomeAssemblyAnalyzer_MutationKillers5_Tests.FindRepetitiveRegions_TandemSpansWholeSequence` |
| M3 | Both strands, pooled over sequences | forward-only none; both strands 3 regions | `FindRepetitiveRegions_CountsArePooledOverSequencesAndBothStrands` |
| M4 | IUPAC R excludes a unit | no region | `FindRepetitiveRegions_KmersWithAnyNonAcgtSymbolAreNotCounted` |
| M5 | TRF perfect / substituted / flanked arrays | (AT)×30 score 120; (ATG)×7·ATC·(ATG)×7 15 copies, 40/42; flanked → [9,36] GCA 28/3 | `FindTandemRepeats_PerfectArray_TrfValues`, `…_SubstitutedCopy_IsAlignedByTrf`, `…_SingleSubstitution_ExactTrfPurity`, `…_FlankedArray_FractionalCopyNumberAndPhase`, `…_PerfectDinucleotideRepeat` |
| M6 | Equals RepeatFinder TRF rows | identical | `FindTandemRepeats_MatchesRepeatFinderTrfRows` |
| M7 | Repeat content once-per-base | overlap/contained → 150, LINE 100 / SINE 50 | `CalculateRepeatContent_OverlappingAnnotations_AreCountedOnce`, per-base oracle `…_RandomAnnotations_MatchPerBaseOracle` (2000) |
| M8 | Window complexity canonical | = `SequenceComplexity`; "ACGTACGT" 26/32; polyA 10/3301; "ACNGT" 1 | `CalculateLocalQuality_Complexity_*`, `CalculateLocalQuality_ExactWindowMetrics`, `FindSuspiciousRegions_PolyA_ExactLowComplexityScore` |
| M9 | Validation | eager exceptions | `FindRepetitiveRegions_InvalidArguments_ThrowEagerly`, `FindTandemRepeats_InvalidArguments_ThrowEagerly`, `CalculateRepeatContent_InvalidInput_Throws` |

### 4.2 SHOULD Tests

| ID | Test Case | Expected Outcome | Test |
|----|-----------|------------------|------|
| S1 | minScore / minCopies / period filters | filtered | `FindTandemRepeats_BelowMinScore_NotReported`, `…_MinCopiesAndPeriodRange_Filter` |
| S2 | N never matches (bridged vs split) | 1 repeat vs [0,44],[85,129] | `FindTandemRepeats_NNeverMatches` |
| S3 | Case-insensitive; short/empty input; unique sequence | same / none | `FindRepetitiveRegions_IsCaseInsensitive`, `…_ShortOrEmptySequences_YieldNothing`, `…_UniqueSequence_NoRegion` |
| S4 | Separate sequences / adjacency / order | counted separately | `CalculateRepeatContent_SameCoordinatesOnDifferentSequences_AreSeparate`, `…_AdjacentAnnotations_AddUp_…` |

### 4.3 MCP (`Seqeron.Mcp.Chromosome.Tests`)

`FindRepetitiveRegions_Binding_InvokesSuccessfully` (ACGTACGT×100 → [0,799], 398), `FindRepetitiveRegions_StrandAndExtendOptions_AreForwarded`, `FindTandemRepeats_SubstitutedArray_ReportsTrfFractionalPurityAndMinScore`, `FindTandemRepeats_Schema_ValidatesCorrectly` (minScore), `RepeatContent_OverlappingAnnotations_CountEachBaseOnce`.

---

## 5. Audit of Existing Tests

| Test | Status | Action |
|------|--------|--------|
| MK2 `FindTandemRepeats_PerfectDinucleotideRepeat` | locked an 8-bp (AT)×4 repeat and int copies | now (AT)×30 (TRF) |
| MK3 `FindTandemRepeats_ImperfectCopyStillCountedAt80Percent` | locked the 80 % rule | replaced by TRF values (renamed `…_SubstitutedCopy_IsAlignedByTrf`) |
| MK4 `FindTandemRepeats_ImperfectCopy_ExactPurity` | locked 14/15 of the 80 % model | TRF 93/95 (renamed `…_SingleSubstitution_ExactTrfPurity`) |
| MK5 `FindRepetitiveRegions_TandemSpansWholeSequence` | locked End 593 ("truncated final windows") | [0,599], 199 |
| MK2 `CalculateLocalQuality_ExactWindowMetrics`, MK4 `FindSuspiciousRegions_PolyA_ExactLowComplexityScore` | locked the private complexity | canonical LC values |
| MCP `FindRepetitiveRegions_Binding_InvokesSuccessfully` | End 789 / 199 | 799 / 398 |

---

## 6. Deviations and Assumptions

| # | Item | Source behaviour | Seqeron behaviour |
|---|------|------------------|-------------------|
| 1 | T_threshold / T_extend | percentiles of the count distribution | counts by default (minCopies / extendCopies); percentiles opt-in via `WindowMaskerOptions` (R1-WP9) |
| 2 | WindowMasker merge pass, discontiguous units | optional | merge pass implemented opt-in (R1-WP10, defaults of win_mask_config.cpp); discontiguous units opt-in via `WindowMaskerOptions.Pattern` (R1-WP11) |
| 3 | `minCopies` of FindTandemRepeats | TRF reports ≥ 1.9 copies | extra library filter (default 3; 0 or 1 = TRF's own output) |
| 4 | Overlap between classes | `ProcessRepeats` order: start asc, end desc, score desc | start asc, end desc, then input order (no score on `RepeatAnnotation`) — verified identical otherwise (R1-WP9) |

## R1-WP1 addendum (2026-11-25): ASCII fold, span unit lookup, `IsValidDna` (A15-7, A11-6)

`GenomeAssemblyAnalyzer`: five `ToUpperInvariant` folds -> `SequenceCase.ToUpperAscii`; `FindRepetitiveRegions` unit counts via `KmerEnumerator` + span lookup (new private `UnitCounts`); private `IsAcgt` deleted -> `IsValidDna` (identical on the upper-cased input). New tests in `Unit/Chromosome/GenomeAssemblyAnalyzer_AsciiFold_Tests.cs`: `FindRepetitiveRegions_NonAsciiLetter_ActsAsNonAcgtSymbol` (U+017F, U+0130 vs N), `FindRepetitiveRegions_LowerCase_EqualsUpperCase`, `EstimateCompletenessFromKmers_LongSAndS_AreDistinctKmers`, `EstimateCompletenessFromKmers_Canonical_NonAsciiKmer_RejectedAsNotAcgt`, `FindMarkerHits_NonAsciiMarkerBase_FullLengthHitFound`, `FindMarkerHits_LowerCaseMarkerAndAssembly_FullIdentity`, `FindSyntenicBlocks_NonAsciiQueryLetter_ActsAsNonAcgt`, `CalculateLocalQuality_NonAsciiLetter_ExcludedFromGc`.


## R1-WP9 addendum (2026-12-02): WindowMasker percentiles + T_low/T_high (A12-1), RepeatMasker overlap rule (A12-5)

Sources/oracles/numbers: docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md (R1-WP9 addendum); oracles `repeat_windowmasker_pct_oracle.py` (15000/15000), `repeat_content_oracle.py` (9000/9000).

| ID | Test Case | Expected Outcome | Test (`GenomeAssemblyAnalyzer_WindowMaskerPercentiles_Tests`) |
|----|-----------|------------------|------|
| W1 | 8 oracle fixtures: percentile thresholds + T_low/T_high clamp + masked regions | identical to the Python transcription | `PercentileThresholds_AndScoreClamping_MatchWindowMaskerOracle` |
| W2 | gen_counts percentile rule on a histogram; 500-bin pooling; strand weights (palindrome 1, other 2) | (1,5,5,5), (1,2,5,5); (500)x4; (1,1,1,2) | `Thresholds_FromHistogram_FollowGenCountsPercentileRule`, `Thresholds_CountsFrom500Upwards_ShareTheLastBin`, `Thresholds_FromSequences_WeighStrandsLikeEcodes` |
| W3 | percentile T_threshold/T_extend replace counts; T_high / T_low clamps; options without values = old behaviour; NCBI defaults | region [0,599]; Copies 5; no region; identical | `ThresholdsFromPercentiles_ReplaceMinCopiesAndExtend`, `THigh_ClampsUnitScore_ToUseMaxCount`, `TLow_RareUnits_ScoreUseMinCount`, `NoOptions_IsIdenticalToCountThresholds`, `NcbiDefaults_AreTheWindowMaskerThPercentiles` |
| W4 | validation (range, exclusivity, order, derived extend > threshold, empty input) | exceptions / empty | `InvalidOptions_Throw` |
| R1 | equal starts: longer annotation credited; earlier start keeps overlap; full tie input order; `X?` grouping | SINE 100 / LINE 0; LINE 100 / SINE 50; X 50 / Y 0; LINE 15 | `CalculateRepeatContent_EqualStarts_LongerAnnotationIsCredited`, `…_EarlierStartKeepsTheOverlap_AndFullTiesFollowInputOrder`, `…_UncertainClassSuffix_IsGroupedOnRequest` |
| R2 | per-base oracle uses RepeatMasker order (start, end desc, input) | 2000 random sets | `GenomeAssemblyAnalyzer_RepeatAnalysis_Tests.CalculateRepeatContent_RandomAnnotations_MatchPerBaseOracle` (updated) |
| M | MCP forwards percentile / clamp / `groupUncertainClasses` options | as W3 / R1 | `FindRepetitiveRegions_PercentileAndClampOptions_AreForwarded`, `RepeatContent_EqualStart_LongerAnnotationCredited_AndUncertainClassGrouping` |

## R1-WP10 addendum (2026-12-03): merge pass, TRF parameters

New tests (`Unit/Chromosome/GenomeAssemblyAnalyzer_RepeatAnalysis_Tests`): `FindRepetitiveRegions_MergePass_MatchesWindowMaskerOracle` (6 oracle rows; merged and unmerged output), `FindRepetitiveRegions_MergePassDefaults_AreWinMaskConfigValues`, `FindRepetitiveRegions_MergePass_InvalidOptions_Throw`, `FindTandemRepeats_TrfParameters_MatchRepeatFinderWithSameParameters`, `FindTandemRepeats_TrfParameters_ChangeTheResult`, `FindTandemRepeats_MinCopiesZeroOrOne_IsTrfOwnOutput`, `FindTandemRepeats_InvalidTrfParameters_Throw`. Updated: `FindTandemRepeats_InvalidArguments_ThrowEagerly` (minCopies 0 now valid, -1 throws). MCP (`Seqeron.Mcp.Chromosome.Tests`): `FindRepetitiveRegions_MergePassOptions_AreForwarded`, `FindTandemRepeats_TrfParameters_AreForwarded`, `FindTandemRepeats_InvalidTrfParameters_Throw`; `FindTandemRepeats` schema test: minCopies 0 valid, -1 invalid.
Signature: `FindTandemRepeats(seqs, minUnit=2, maxUnit=50, minCopies=3, minScore=50, TandemRepeatsFinderParameters? trfParameters=null)`.

## R1-WP11 addendum (2026-12-03): WindowMasker discontiguous units (A12-3)

Sources/oracle/numbers: docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md (R1-WP11 addendum); oracle `repeat_windowmasker_pattern_oracle.py` (5200/5200 random cases, `selfcheck` all-ones = contiguous). Tests in `Unit/Chromosome/GenomeAssemblyAnalyzer_WindowMaskerPattern_Tests`.

| ID | Test Case | Expected Outcome | Test |
|----|-----------|------------------|------|
| P1 | 4 oracle rows: pattern units, counts, masked regions (both strands on/off) | identical to the Python transcription | `FindRepetitiveRegions_DiscontiguousUnits_MatchWindowMaskerOracle` |
| P2 | 4 oracle rows: percentile thresholds + T_low/T_high clamp with a pattern | thresholds and regions identical | `DiscontiguousUnits_PercentileThresholds_MatchWindowMaskerOracle` |
| P3 | 5 oracle rows: merge pass with a pattern (unit step 1 and 3; merge changes the result) | identical | `DiscontiguousUnits_MergePass_MatchesWindowMaskerOracle` |
| P4 | merge unit step > 1 where the toolkit window never terminates | InvalidOperationException (step 1: fine) | `DiscontiguousUnits_MergeStepAbove1_ThatNeverTerminatesInTheToolkit_Throws` |
| P5 | hand values: 1101 on ACGTACTTACAT; 101 on ACT with/without strand pooling | [0,11] copies 3 (contiguous: none); [0,2] copies 2 / none | `SpacedUnit_IgnoresSubstitutionsAtSkippedPositions_HandComputed`, `SpacedUnit_CountsBothStrands_HandComputed` |
| P6 | all-ones mask = contiguous unit (regions with merge, thresholds) | identical | `AllOnesPattern_IsTheContiguousUnit_ForRegionsAndThresholds` |
| P7 | NCBI bit pattern -> mask; invalid masks; window shorter than span; kmerSize ignored | "1101", "11111", "0110"; ArgumentException / OutOfRange | `FromNcbiPattern_MapsSkipBitsToTheMask`, `Pattern_ReplacesKmerSize_AndIsValidated` |
| M | MCP forwards `pattern` and validates it | [0,11] copies 3; ArgumentException | `Seqeron.Mcp.Chromosome.Tests.FindRepetitiveRegionsTests.FindRepetitiveRegions_DiscontiguousPattern_IsForwarded` |

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP: `AssemblyUtilityToolsTests.WindowMaskerThresholds_Binding_MatchesWinMaskGenCountsOracle` (3 rows), `WindowMaskerThresholds_Schema_ValidatesCorrectly`; `FindRepetitiveRegionsTests.FindRepetitiveRegions_DiscontiguousPattern_IsForwarded` (kmerSize ignored with a pattern). Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`GenomeAssemblyAnalyzer_AsciiFold_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_AsciiFold_Tests.cs`, 8 test methods): `FindRepetitiveRegions_NonAsciiLetter_ActsAsNonAcgtSymbol`, `FindRepetitiveRegions_LowerCase_EqualsUpperCase`, `EstimateCompletenessFromKmers_LongSAndS_AreDistinctKmers`, `EstimateCompletenessFromKmers_Canonical_NonAsciiKmer_RejectedAsNotAcgt`, `FindMarkerHits_NonAsciiMarkerBase_FullLengthHitFound`, `FindMarkerHits_LowerCaseMarkerAndAssembly_FullIdentity`, `FindSyntenicBlocks_NonAsciiQueryLetter_ActsAsNonAcgt`, `CalculateLocalQuality_NonAsciiLetter_ExcludedFromGc`

**`GenomeAssemblyAnalyzer_MutationKillers5_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_MutationKillers5_Tests.cs`, 3 test methods): `FindSuspiciousRegions_HighNContent_IsFlagged`, `FindSuspiciousRegions_GcDeviation_IsFlagged`, `FindRepetitiveRegions_TandemSpansWholeSequence`

**`GenomeAssemblyAnalyzer_RepeatAnalysis_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_RepeatAnalysis_Tests.cs`, 30 test methods): `FindRepetitiveRegions_MatchesWindowMaskerOracle`, `FindRepetitiveRegions_TandemArray_OneRegionWithMaxUnitCount`, `FindRepetitiveRegions_UniqueSequence_NoRegion`, `FindRepetitiveRegions_CountsArePooledOverSequencesAndBothStrands`, `FindRepetitiveRegions_KmersWithAnyNonAcgtSymbolAreNotCounted`, `FindRepetitiveRegions_IsCaseInsensitive`, `FindRepetitiveRegions_InvalidArguments_ThrowEagerly`, `FindRepetitiveRegions_ShortOrEmptySequences_YieldNothing`, `FindRepetitiveRegions_MergePass_MatchesWindowMaskerOracle`, `FindRepetitiveRegions_MergePassDefaults_AreWinMaskConfigValues`, `FindRepetitiveRegions_MergePass_InvalidOptions_Throw`, `FindTandemRepeats_TrfParameters_MatchRepeatFinderWithSameParameters`, `FindTandemRepeats_TrfParameters_ChangeTheResult`, `FindTandemRepeats_MinCopiesZeroOrOne_IsTrfOwnOutput`, `FindTandemRepeats_InvalidTrfParameters_Throw`, `FindTandemRepeats_PerfectArray_TrfValues`, `FindTandemRepeats_FlankedArray_FractionalCopyNumberAndPhase`, `FindTandemRepeats_MatchesRepeatFinderTrfRows`, `FindTandemRepeats_BelowMinScore_NotReported`, `FindTandemRepeats_MinCopiesAndPeriodRange_Filter`, `FindTandemRepeats_NNeverMatches`, `FindTandemRepeats_NoRepeat_Empty`, `FindTandemRepeats_InvalidArguments_ThrowEagerly`, `CalculateRepeatContent_OverlappingAnnotations_AreCountedOnce`, `CalculateRepeatContent_SameCoordinatesOnDifferentSequences_AreSeparate`, `CalculateRepeatContent_AdjacentAnnotations_AddUp_AndInputOrderIsIrrelevantForTotal`, `CalculateRepeatContent_RandomAnnotations_MatchPerBaseOracle`, `CalculateRepeatContent_InvalidInput_Throws`, `CalculateLocalQuality_Complexity_IsCanonicalLinguisticComplexity`, `CalculateLocalQuality_Complexity_CountsWordsContainingN`

**`GenomeAssemblyAnalyzer_WindowMaskerPattern_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_WindowMaskerPattern_Tests.cs`, 9 test methods): `FindRepetitiveRegions_DiscontiguousUnits_MatchWindowMaskerOracle`, `DiscontiguousUnits_PercentileThresholds_MatchWindowMaskerOracle`, `DiscontiguousUnits_MergePass_MatchesWindowMaskerOracle`, `DiscontiguousUnits_MergeStepAbove1_ThatNeverTerminatesInTheToolkit_Throws`, `SpacedUnit_IgnoresSubstitutionsAtSkippedPositions_HandComputed`, `SpacedUnit_CountsBothStrands_HandComputed`, `AllOnesPattern_IsTheContiguousUnit_ForRegionsAndThresholds`, `FromNcbiPattern_MapsSkipBitsToTheMask`, `Pattern_ReplacesKmerSize_AndIsValidated`

**`GenomeAssemblyAnalyzer_WindowMaskerPercentiles_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_WindowMaskerPercentiles_Tests.cs`, 13 test methods): `PercentileThresholds_AndScoreClamping_MatchWindowMaskerOracle`, `Thresholds_FromHistogram_FollowGenCountsPercentileRule`, `Thresholds_CountsFrom500Upwards_ShareTheLastBin`, `Thresholds_FromSequences_WeighStrandsLikeEcodes`, `ThresholdsFromPercentiles_ReplaceMinCopiesAndExtend`, `THigh_ClampsUnitScore_ToUseMaxCount`, `TLow_RareUnits_ScoreUseMinCount`, `NoOptions_IsIdenticalToCountThresholds`, `NcbiDefaults_AreTheWindowMaskerThPercentiles`, `InvalidOptions_Throw`, `CalculateRepeatContent_EqualStarts_LongerAnnotationIsCredited`, `CalculateRepeatContent_EarlierStartKeepsTheOverlap_AndFullTiesFollowInputOrder`, `CalculateRepeatContent_UncertainClassSuffix_IsGroupedOnRequest`

## R3-WP3 tests (2026-12-04)

New: `GenomeAssemblyAnalyzer_RepeatAnalysis_Tests`: `FindTandemRepeats_DefaultsAreTrf_Period1To500_NoCopyFilter`, `FindTandemRepeats_DefaultMaxPeriod500_ReportsLongUnit`, `FindRepetitiveRegions_DefaultWindow_IsUnitSpanPlus4`. `FindTandemRepeats_MatchesRepeatFinderTrfRows` passes the explicit narrower mode (2, 50, 3). A20-20: `GenomeAssemblyAnalyzer_QualityScreen_Tests` (region `FindSuspiciousRegions (caller-parameter tests)`, helper `Screen`) and MCP `FindSuspiciousRegionsTests` pass 0.15 / 2.0 / 0.1 / 500 explicitly (caller parameters, defaults documented as unsourced).

## R4-WP2 addendum (2026-12-05): flipped defaults (F480-F483)

- F480 `FindRepetitiveRegions` default thresholds = `WindowMaskerOptions.NcbiDefaults`: `FindRepetitiveRegions_DefaultThresholds_AreWindowMaskerPercentileSet` (Unit/Chromosome `GenomeAssemblyAnalyzer_RepeatAnalysis_Tests`), MCP `FindRepetitiveRegions_DefaultThresholds_AreWindowMaskerPercentileSet`; `FindRepetitiveRegions_DefaultWindow_IsUnitSpanPlus4` now passes `minCopies: 3` explicitly.
- F481 `ExtractContigs` default `minContigLength` 500 (QUAST `--min-contig`): `ExtractContigs_DefaultMinContigLength_IsQuastMinContig500`; MCP `ExtractContigs_DefaultMinContigLength_IsQuast500`.
- F482 per-assembler `AssemblyParameters` defaults: class `SequenceAssembler_ReferenceDefaults_Tests` (`ResolveOlc_KeepsDocumentedConveniences_AndExplicitValuesWin`, `ResolveStringGraph_IsSgaOverlapDefaults_45_Exact_NoContigFilter`, `ResolveDeBruijn_MinContigLength_IsVelvetTwoKMinusOne` x3, `AssembleDeBruijn_DefaultMinContigLength_FollowsK`, `AssembleStringGraph_Defaults_AreSgaOverlap45Exact_NoContigFilter`, `AssembleOlc_Defaults_Unchanged_NoReferenceValueExists`, `AssembleDeBruijnMultiK_DefaultMinContigLength_IsIdba200`); MCP `AssemblyReferenceDefaultsTests`; `AssembleOLC_NoParameters_UsesDocumentedDefaults` and `AssembleDeBruijn_NullParameters_UseDocumentedDefaults` updated.
- F483 MCP QUAST thresholds: `QuastThresholdForwardingTests` (`UnalignedPartSize_Forwarded_AndDefaultIs500`, `UnalignedMisassemblyThreshold_Forwarded_AndDefaultIsHalf`, `NsBreakThreshold_Forwarded_AndDefaultIs10`).
Evidence: see each unit's Evidence file (R4-WP2 addendum).

## R4-WP4 addendum (2026-12-05): WindowMasker counts files, `-ustat` import, pattern/`-checkdup` (F500-F505)

Test class `GenomeAssemblyAnalyzer_WindowMaskerCounts_Tests` (`Unit/Chromosome/GenomeAssemblyAnalyzer_WindowMaskerCounts_Tests.cs`; data `TestData/Assembly/windowmasker_counts_oracle.jsonl.gz` = 14 counts records + 140 mask records produced from the BLAST+ 2.12.0 `windowmasker`):
- `GenerateWindowMaskerCounts_FilesAreByteIdenticalToWindowMasker` (x14 corpora: sha-256 of the ascii / binary / oascii / obinary files and the four header values equal the binary's), `ParseWindowMaskerCounts_EveryFormatReadsBackTheSameTable` (x14), `ConvertWindowMaskerCounts_RewritesEveryFormatWithTheSameUnits` (x14), `FindRepetitiveRegions_WithCountsTable_MatchesWindowMaskerUstat` (x140 option sets x 4 formats; obinary compared with the binary's own obinary intervals = cache-bit-array behaviour), `FindRepetitiveRegions_WithCountsTable_AtLeastOneHundredCasesAndRealIntervals`.
- `GenerateWindowMaskerCounts_TinyGenome_AsciiMatchesBinaryOutput` (hand case AACGTTAACGTTGGCC, unit 3: units 1 (AAC) and 6 (ACG) count 4), `GenerateWindowMaskerCounts_BadInput_Throws`, `ParseWindowMaskerCounts_Malformed_Throws`, `FindRepetitiveRegions_WithCountsTable_RejectsPercentilesAndMismatchedPattern`, `FindRepetitiveRegions_WithCountsTable_AllOnesPatternEqualsContiguous`, `FindRepetitiveRegions_WithCountsTable_UsesTheTableNotTheQuery`.
- MCP (`Seqeron.Mcp.Chromosome.Tests/WindowMaskerCountsToolsTests.cs`): `WindowMaskerCounts_Ascii_IsWindowMaskerFile`, `WindowMaskerCounts_BinaryFormats_AreBase64_AndConvertRoundTrips`, `WindowMaskerCounts_Schema_ValidatesCorrectly`, `FindRepetitiveRegions_CountsText_MasksWithTheGenomeTable`; `ToolRegistrationContractTests` lists `windowmasker_counts` and `convert_windowmasker_counts`.
Evidence: `docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md` (R4-WP4 addendum).


## R10-WP11 tests (2026-12-15): real trf 4.09.1 (F900)

`GenomeAssemblyAnalyzer_TrfRealBinary_R10WP11_Tests.DatRows_AreIdenticalToRealTrf` (240 sequences, 263 real rows; oracle `tools/review/oracles/B10/trf_real_oracle.py`, frozen `trf_real_oracle.jsonl.gz`). Evidence: `docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md` (R10-WP11).

## R33a addendum (2026-12-25): unit 13-16 counts files

`GenomeAssemblyAnalyzer_WindowMaskerLargeUnits_Tests`: `LargeUnit_MkCounts_Convert_AndUstat_MatchWindowMasker` (unit 13 and 14, real-binary SHA-256 of 4 formats, convert from oascii and obinary, `-ustat` intervals), `ReadWindowMaskerCounts_Stream_ReadsEveryFormat_AndWriteToEqualsToBytes`, `Smem_WrapsAtSixteenBits_AsTheToolkit`, `TruncatedOptimisedFiles_Throw`. Evidence: `docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md` (R33a).

## F4150 (2026-12-30): unit 16, offset + key = 32 bits

`GenomeAssemblyAnalyzer_WindowMaskerLargeUnits_Tests`: `OffsetPlusKeyOf32Bits_SmallSmem_MatchesWindowMasker` (`-smem 129`, 128 MiB table: real-binary SHA-256 of the oascii file, unit counts, `-ustat` interval), `OffsetPlusKeyOf32Bits_DefaultSmem_MatchesWindowMasker` ([Explicit], `-smem 512`). Keys of 30-31 bits: `windowmasker_large_units.py --huge` only. Evidence: `docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md` (F4150).

## F4710 - WindowMasker `-dust` / `-dust_level` (B10 R39)

| ID | Test | Expectation |
|----|------|-------------|
| F471-01 | `GenomeAssemblyAnalyzer_WindowMaskerDust_F4710_Tests.FindRepetitiveRegions_WithDust_EqualsRealWindowmasker` | 400 rows of apt `windowmasker` 2.12.0, with and without `-dust`: identical intervals |
| F471-02 | `Dust_ShortSequenceAndInvalidLevel` | a sequence shorter than the window is dusted (copies 0); level 1 / 65 refused |
| F471-03 | `FindRepetitiveRegions_Dust_MasksLowComplexityBeyondWindowMasker` (MCP) | the `dust` parameter |

## F5702 - `-t_extend 0` and tables without a countable unit

| ID | Test | Expectation |
|----|------|-------------|
| F5702-01 | `GenomeAssemblyAnalyzer_WindowMaskerZero_F5702_Tests.CountsFilesAndMasks_EqualWindowMasker` (38 real rows) | counts file SHA-256 and mask (or error) of `windowmasker` 2.12.0 |
| F5702-02 | `ExtendCopiesZero_IsOmitted_WithoutATable` | 0 = not given; negative throws |
| F5702-03 | `FindRepetitiveRegions_ExtendZeroAndEmptyCountsTable_BehaveAsWindowMasker` (MCP) | the same through the tools |
