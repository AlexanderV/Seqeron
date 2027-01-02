# Test Specification: ASSEMBLY-TRIM-001

**Test Unit ID:** ASSEMBLY-TRIM-001
**Area:** Assembly
**Algorithm:** Quality Trimming (BWA / cutadapt running-sum)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Cutadapt — Algorithm details (quality trimming) | 3 | https://cutadapt.readthedocs.io/en/stable/algorithms.html | 2026-06-13 |
| 2 | BWA `bwa_trim_read` (bwaseqio.c) | 3 | https://github.com/lh3/bwa/blob/master/bwaseqio.c | 2026-06-13 |
| 3 | BWA `BWA_MIN_RDLEN` (bwtaln.h) | 3 | https://github.com/lh3/bwa/blob/master/bwtaln.h | 2026-06-13 |
| 4 | Cock et al. (2010), Sanger FASTQ format | 1 | https://doi.org/10.1093/nar/gkp1137 | 2026-06-13 |
| 5 | cutadapt 5.2 `qualtrim.pyx` `quality_trim_index`, `cli.py` `parse_cutoffs` (source + installed package as oracle) | 3 | https://raw.githubusercontent.com/marcelm/cutadapt/v5.2/src/cutadapt/qualtrim.pyx | 2026-11-25 |

### 1.2 Key Evidence Points

1. Algorithm: subtract cutoff from every quality, compute partial sums from each index to the 3' end, cut at the index of minimal partial sum — Cutadapt algorithm docs (#1).
2. Both ends trimmed "in turn" by repeating the procedure for the other end — Cutadapt algorithm docs (#1).
3. BWA decodes quality as `qual - 33` (Phred+33) and disables trimming when `trim_qual < 1` — BWA `bwa_trim_read` (#2).
4. Worked example: qualities 42,40,26,27,8,7,11,4,2,3 at threshold 10 → trimmed to first 4 bases (min partial sum -25 at index 4) — Cutadapt docs (#1).
5. Sanger FASTQ uses ASCII offset 33, encoding Phred 0–93 as ASCII 33–126 — Cock et al. 2010 (#4).

### 1.3 Documented Corner Cases

- Threshold < 1 (or = 0) disables trimming (BWA guard; subtracting 0 keeps all partial sums non-negative).
- All-high-quality read → unchanged (minimum partial sum at the last index).
- All-low-quality read → fully removed by the two end passes.
- A high-quality base inside a low-quality tail is retained only when the running sum has not already reached a new minimum (cutadapt refinement).

### 1.4 Known Failure Modes / Pitfalls

1. Using a naive per-base hard cutoff instead of the running sum — produces different boundaries than BWA/cutadapt (Cutadapt docs #1, refinement note).
2. Wrong ASCII offset (Phred+64 vs Phred+33) — mis-decodes qualities (Cock et al. 2010 #4).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `QualityTrimReads(reads, minQuality, minLength)` | SequenceAssembler | Canonical | Running-sum trim of the 3' end only (cutadapt `-q C` = `-q 0,C`; BWA `aln -q C`) + min-length filter; = `QualityTrimReads(reads, 0, minQuality, minLength)` |
| `QualityTrimReads(reads, cutoffFront, cutoffBack, minLength, phredOffset)` | SequenceAssembler | Canonical | cutadapt `-q 5',3' --quality-base N -m`; decodes via Core `QualitySequence` |
| `QualityTrimIndex(phredScores, cutoffFront, cutoffBack)` | SequenceAssembler | Canonical | port of cutadapt `quality_trim_index` |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Trimmed sequence is a contiguous substring of the input read | Yes | Cutadapt/BWA cut at a single index per end (#1, #2) |
| INV-2 | Trimmed length ≤ original length | Yes | Trimming only removes bases (#1, #2) |
| INV-3 | threshold ≤ 0 ⇒ read returned unchanged (only min-length filter may drop it) | Yes | BWA `trim_qual < 1` guard (#2) |
| INV-4 | Every output read has length ≥ minLength | Yes | Min-length filter (Evidence Assumption 2) |
| INV-5 | Quality is decoded as Phred = ASCII − offset (33 default; 64 opt-in); length mismatch / out-of-range characters rejected | Yes | BWA `qual - 33` (#2); Cock et al. (#4); cutadapt `--quality-base` (#5) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Cutadapt worked example | seq len 10, quality `KI;<)(,%#$` (Phred 42,40,26,27,8,7,11,4,2,3), threshold 10, minLength 1 | trimmed to first 4 bases | Cutadapt docs (#1) |
| M2 | All-high-quality unchanged | quality all `I` (Phred 40), threshold 20, minLength 1 | sequence unchanged | partial-sum min at end (#1) |
| M3 | All-low-quality dropped | quality all `!` (Phred 0), threshold 20, minLength 1 | read removed (length 0) | running-sum both ends (#1) |
| M4 | Threshold ≤ 0 disables trim | mixed quality, threshold 0, minLength 1 | sequence unchanged | BWA `trim_qual < 1` (#2) |
| M5 | Min-length filter drops short | M1 read but minLength 5 | read removed (4 < 5) | min-length filter (Assumption 2) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | 5'-end trimming | low-quality prefix, high-quality suffix | leading low-quality bases removed | cutadapt "repeat for other end" |
| S2 | Min-length keeps survivor | trimmed length == minLength | read kept | boundary of INV-4 |
| S3 | Multiple reads | list with one trimmable, one droppable, one clean | per-read independent result | batch semantics |

### 4.2b Review 2026-11 additions (B10)

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| R1 | Quality length ≠ sequence length (short / long), character `\u001f` or `\u007f` | `ArgumentException` (was IndexOutOfRange / silently ignored / negative Phred) | Cock et al. (#4); Core `QualitySequence` |
| R2 | null sequence / quality element | `ArgumentNullException` | defensive contract |
| R3 | 12 `quality_trim_index` cases (separate cutoffs, Phred+64, empty) | (start, stop) = cutadapt 5.2 | #5 (installed cutadapt 5.2 values) |
| R4 | single-cutoff overload = (C, C); `cutoffFront 0` = cutadapt `-q C` 3'-only | equal / untrimmed prefix | #5 `parse_cutoffs` |
| R5 | Phred+64 cutadapt example `jhZ[GFJCAB` → `acgt` (case kept); `5` invalid in Phred+64 | as stated | #5, #4 |

Tests: `QualityTrimReads_MalformedQuality_ThrowsArgumentException` (4), `QualityTrimReads_NullSequenceOrQuality_ThrowsArgumentNullException`, `QualityTrimIndex_MatchesCutadaptQualityTrimIndex` (12), `QualityTrimReads_SeparateCutoffs_ThreePrimeOnlyKeepsLowQualityPrefix`, `QualityTrimReads_Phred64_DecodesWithOffset64`; MCP `QualityTrimReads_CutadaptOptions_DelegateToCore`. One-off oracle: 5000 random reads (seed 2026) vs installed cutadapt 5.2 → 5000/5000.

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Empty reads list | no reads | empty result | defensive contract |
| C2 | Empty sequence read | sequence "" / quality "" | dropped (length 0 < minLength≥1) | defensive contract |
| C3 | Null reads argument | null | ArgumentNullException | defensive contract |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssemblerTests.cs` — region `QualityTrimReads Tests`: `QualityTrimReads_TrimsLowQualityEnds`, `QualityTrimReads_RemovesTooShort`, `QualityTrimReads_KeepsHighQuality`. These test the prior naive per-base hard-cutoff implementation and do not encode the BWA/cutadapt running-sum.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 worked example | ❌ Missing | not tested previously |
| M2 all-high unchanged | ⚠ Weak | `KeepsHighQuality` exists but tests naive cutoff, no exact running-sum semantics |
| M3 all-low dropped | ❌ Missing | not tested |
| M4 threshold ≤ 0 | ❌ Missing | not tested |
| M5 min-length drop | ⚠ Weak | `RemovesTooShort` exists but built on naive cutoff |
| S1 5' trimming | ⚠ Weak | `TrimsLowQualityEnds` exists but naive cutoff, not running-sum |
| S2 min-length keep boundary | ❌ Missing | not tested |
| S3 multiple reads | ❌ Missing | not tested |
| C1 empty list | ❌ Missing | not tested |
| C2 empty sequence | ❌ Missing | not tested |
| C3 null arg | ❌ Missing | not tested |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssembler_QualityTrimReads_Tests.cs` — all evidence-based cases for this unit.
- **Remove:** the three `QualityTrimReads_*` tests in `SequenceAssemblerTests.cs` (built on the superseded naive cutoff; superseded by the canonical file).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `SequenceAssembler_QualityTrimReads_Tests.cs` | Canonical, this unit | 11 |
| `SequenceAssemblerTests.cs` | Other assembler methods (QualityTrimReads region removed) | unchanged |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented worked-example test | ✅ Done |
| 2 | M2 | ⚠ Weak | Rewrote as exact unchanged-output test | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented all-low drop test | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented threshold≤0 test | ✅ Done |
| 5 | M5 | ⚠ Weak | Rewrote as exact min-length drop test | ✅ Done |
| 6 | S1 | ⚠ Weak | Rewrote as exact 5'-trim test | ✅ Done |
| 7 | S2 | ❌ Missing | Implemented min-length keep boundary | ✅ Done |
| 8 | S3 | ❌ Missing | Implemented multiple-reads test | ✅ Done |
| 9 | C1 | ❌ Missing | Implemented empty-list test | ✅ Done |
| 10 | C2 | ❌ Missing | Implemented empty-sequence test | ✅ Done |
| 11 | C3 | ❌ Missing | Implemented null-arg test | ✅ Done |

**Total items:** 11
**✅ Done:** 11 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `QualityTrimReads_CutadaptWorkedExample_TrimsToFirstFourBases` |
| M2 | ✅ Covered | `QualityTrimReads_AllHighQuality_ReturnsUnchanged` |
| M3 | ✅ Covered | `QualityTrimReads_AllLowQuality_DropsRead` |
| M4 | ✅ Covered | `QualityTrimReads_ThresholdZero_ReturnsUnchanged` |
| M5 | ✅ Covered | `QualityTrimReads_TrimmedShorterThanMinLength_DropsRead` |
| S1 | ✅ Covered | `QualityTrimReads_LowQualityPrefix_TrimsFivePrimeEnd` |
| S2 | ✅ Covered | `QualityTrimReads_TrimmedEqualsMinLength_KeepsRead` |
| S3 | ✅ Covered | `QualityTrimReads_MultipleReads_TrimsEachIndependently` |
| C1 | ✅ Covered | `QualityTrimReads_EmptyList_ReturnsEmpty` |
| C2 | ✅ Covered | `QualityTrimReads_EmptySequence_DropsRead` |
| C3 | ✅ Covered | `QualityTrimReads_NullReads_Throws` |

Total in-scope cases: 11. ✅ = 11.

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Both-end pass order (3' then 5'); numerically independent on disjoint ends | S1, implementation |
| 2 | `minLength` post-trim filter drops survivors with length < minLength | M5, S2, INV-4 |

---

## 7. Open Questions / Decisions

1. The prior implementation used a naive per-base hard cutoff (non-conforming to BWA/cutadapt). Decision: replaced with the running-sum algorithm; checklist behavioural intent ("quality trimming") is satisfied by the authoritative algorithm. No open correctness questions remain.
2. (2026-11 review, resolved by round-1 audit A8-1) The 3-argument overload used to trim both ends with one cutoff; it is now 3'-only like cutadapt `-q C` / BWA `aln -q C`. Both ends: `cutoffFront: C, cutoffBack: C` (cutadapt `-q C,C`). New tests: `QualityTrimReads_SingleCutoff_TrimsThreePrimeEndOnly`, `QualityTrimReads_SingleCutoff_TrimsLowQualityThreePrimeTail`, `QualityTrimReads_SingleCutoffOverload_MatchesThreePrimeOnlyOracle` (fuzz), MCP `QualityTrimReads_CutadaptOptions_DelegateToCore` (default 3'-only); tests of 5'-end behaviour now pass both cutoffs explicitly.

## R1-WP4 addendum (2026-11-25): BWA 35-base floor (A8-2)

Opt-in `bwaMinLength` (`SequenceAssembler.BwaMinReadLength` = 35 = BWA `BWA_MIN_RDLEN`, `bwtaln.h`) on the five-argument `QualityTrimReads` and on `QualityTrimIndex`; default 0 = cutadapt. Oracle: verbatim `bwa_trim_read` (bwaseqio.c) in `wp4_oracle.py`, 1500 random reads x 7 seeds identical. Tests: `QualityTrimReads_BwaMinLength_KeepsAtLeast35Bases`, `QualityTrimReads_BwaMinLength_ReadOfAtMost35BasesIsLeftWhole`, `QualityTrimReads_BwaMinLength_MatchesBwaTrimReadOracle` (4 rows), `QualityTrimIndex_BwaMinLength_FloorsTheThreePrimeScanAndRejectsNegative`, MCP `QualityTrimReads_BwaMinLength_KeepsAtLeast35Bases`.

## R1-WP7 addendum (2026-12-02): nextseq / poly-A / qualities / encoding detection

New in-scope cases (cutadapt 5.2 oracle, see Evidence addendum), class `SequenceAssembler_ReadTrim_NextSeqPolyA_Tests`: `NextSeqTrimIndex_MatchesCutadapt` (5 rows), `NextSeqTrimIndex_GQualityCountedAsCutoffMinusOne_NotItsReportedQuality`, `NextSeqTrimIndex_LengthMismatch_Throws`, `PolyATrimIndex_MatchesCutadapt` (10 rows, tail and head), `TrimReads_ReturnsQualitiesTrimmedIdenticallyToSequences`, `TrimReads_FivePrimeTrim_KeepsQualityAligned`, `TrimReads_Phred64Qualities_AreDecodedWithOffset`, `TrimReads_MinLengthDropsShortReads`, `TrimReads_NextSeqThenQualityThenPolyA_FollowsCutadaptOrder`, `QualityTrimReads_OptionsOverload_EqualsSequencesOfTrimReads`, `TrimReads_ExistingOverloadsUnaffected_DefaultOptionsIsThreePrimeCutadapt`, `TrimReads_MatchesCutadaptPipelineOracle_600Reads`; MCP `QualityTrimReads_OffsetOmitted_DetectsPhred33And64`, `QualityTrimReads_OffsetOmitted_DetectionIsAcrossAllReads`, `QualityTrimReads_ReturnsTrimmedQualities_AndNextSeqPolyA` (offset null -> IO `DetectEncoding`: 33 vs 64; ambiguous -> `SeqeronLimitationException` in Strict, 33 in Permissive).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP `AssemblyHelperToolsTests` (Alignment): `QualityTrimIndex_Binding_MatchesCutadaptWorkedExample`, `QualityTrimIndex_BwaMinLength_IsAppliedAndValidated`, `NextSeqAndPolyATrimIndex_Binding_MatchCutadapt`, `TrimIndexTools_Schema_ValidatesCorrectly`. Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`AssemblyTrimFuzzTests`** (`Fuzzing/AssemblyTrimFuzzTests.cs`, 18 test methods): `QualityTrimReads_HighQualityCore_TrimmedToDocumentedSpan`, `QualityTrimReads_LowQualityBothEnds_TrimmedToCore`, `QualityTrimReads_AllHighQuality_ReturnsUnchanged`, `QualityTrimReads_QualityExactlyAtCutoff_NotTrimmed`, `QualityTrimReads_AllHighQuality_AlwaysUnchanged`, `QualityTrimReads_AllLowQuality_DroppedNoNegativeSubstring`, `QualityTrimReads_AllLowQuality_AlwaysDropped_NeverThrows`, `QualityTrimReads_CutoffZero_DisablesTrimming_ReturnsUnchanged`, `QualityTrimReads_NegativeCutoff_DisablesTrimming`, `QualityTrimReads_CutoffOne_EnablesTrimming_AllZeroDropped`, `QualityTrimReads_EmptyList_ReturnsEmpty`, `QualityTrimReads_SingleEmptyRead_DroppedNoCrash`, `QualityTrimReads_EmptyReadWithMinLengthZero_EmittedEmptyNoCrash`, `QualityTrimReads_MixedEmptyLowHigh_NoCrash_OrderPreserved`, `QualityTrimReads_NullReads_Throws`, `QualityTrimReads_RandomInputs_MatchOracle_NeverThrows_Deterministic`, `QualityTrimReads_SingleCutoffOverload_MatchesThreePrimeOnlyOracle`, `QualityTrimReads_RandomBatches_PerReadIndependent_OrderPreserved`

**`SequenceAssembler_QualityTrimReads_Tests`** (`Unit/Alignment/SequenceAssembler_QualityTrimReads_Tests.cs`, 25 test methods): `QualityTrimReads_CutadaptWorkedExample_TrimsToFirstFourBases`, `QualityTrimReads_AllHighQuality_ReturnsUnchanged`, `QualityTrimReads_AllLowQuality_DropsRead`, `QualityTrimReads_ThresholdZero_ReturnsUnchanged`, `QualityTrimReads_TrimmedShorterThanMinLength_DropsRead`, `QualityTrimReads_LowQualityPrefix_TrimsFivePrimeEnd`, `QualityTrimReads_SingleCutoff_TrimsThreePrimeEndOnly`, `QualityTrimReads_SingleCutoff_TrimsLowQualityThreePrimeTail`, `QualityTrimReads_TrimmedEqualsMinLength_KeepsRead`, `QualityTrimReads_MultipleReads_TrimsEachIndependently`, `QualityTrimReads_GoodBaseAt3PrimeEnd_KeepsLowQualityInterior`, `QualityTrimReads_IsolatedGoodBaseInBadRead_KeepsOnlyGoodBase`, `QualityTrimReads_WindowsCross_DropsRead`, `QualityTrimReads_MalformedQuality_ThrowsArgumentException`, `QualityTrimReads_NullSequenceOrQuality_ThrowsArgumentNullException`, `QualityTrimIndex_MatchesCutadaptQualityTrimIndex`, `QualityTrimReads_SeparateCutoffs_ThreePrimeOnlyKeepsLowQualityPrefix`, `QualityTrimReads_Phred64_DecodesWithOffset64`, `QualityTrimReads_EmptyList_ReturnsEmpty`, `QualityTrimReads_EmptySequence_DropsRead`, `QualityTrimReads_NullReads_Throws`, `QualityTrimReads_BwaMinLength_KeepsAtLeast35Bases`, `QualityTrimReads_BwaMinLength_ReadOfAtMost35BasesIsLeftWhole`, `QualityTrimReads_BwaMinLength_MatchesBwaTrimReadOracle`, `QualityTrimIndex_BwaMinLength_FloorsTheThreePrimeScanAndRejectsNegative`

**`SequenceAssembler_ReadTrim_NextSeqPolyA_Tests`** (`Unit/Alignment/SequenceAssembler_ReadTrim_NextSeqPolyA_Tests.cs`, 12 test methods): `NextSeqTrimIndex_MatchesCutadapt`, `NextSeqTrimIndex_GQualityCountedAsCutoffMinusOne_NotItsReportedQuality`, `NextSeqTrimIndex_LengthMismatch_Throws`, `PolyATrimIndex_MatchesCutadapt`, `TrimReads_ReturnsQualitiesTrimmedIdenticallyToSequences`, `TrimReads_FivePrimeTrim_KeepsQualityAligned`, `TrimReads_Phred64Qualities_AreDecodedWithOffset`, `TrimReads_MinLengthDropsShortReads`, `TrimReads_NextSeqThenQualityThenPolyA_FollowsCutadaptOrder`, `QualityTrimReads_OptionsOverload_EqualsSequencesOfTrimReads`, `TrimReads_ExistingOverloadsUnaffected_DefaultOptionsIsThreePrimeCutadapt`, `TrimReads_MatchesCutadaptPipelineOracle_600Reads`


## R3-WP2 addendum — F345 (A20-9) — `QualityTrimReads(reads, minQuality, minLength)` defaults 20/50 -> 0/0

Tests: SequenceAssembler_QualityTrimReads_Tests.QualityTrimReads_Defaults_AreCutadaptsOff_NoCutoffAndNoMinimumLength; MCP QualityTrimReads_Defaults_AreCutadaptsOff.


## R3-WP5 addendum (2026-12-04): cutadapt adapter trimming (F420)

Class `SequenceAssembler_AdapterTrimming_Tests` (Unit/Alignment): `TrimAdapters_MatchesCutadaptOracle_On600GeneratedCases`, `Guide_RegularThreePrimeAdapter` (6 rows), `Guide_RegularFivePrimeAdapter` (6), `Guide_AnchoredFivePrime_FullAdapterAtStart_AndShortReadIsNotFound`, `Guide_AnchoredFivePrime_IndelsRelaxTheFullMatchRequirement`, `Guide_AnchoredThreePrime_OnlyTheFullSuffixIsTrimmed` (3), `Guide_NonInternalThreePrime_ADAPTERX` (3), `Guide_NonInternalFivePrime_XADAPTER` (3), `Guide_FiveOrThreePrimeAdapter_B` (7), `Guide_Times_RepeatedAnchoredFivePrimeAdapter_IsRemovedFiveTimes`, `Guide_Errors_SubstitutionDeletionInsertionAreFound_AndErrorRateIsErrorsOverMatchedAdapterLength`, `Guide_NWildcards_AreSkippedWhenComputingTheErrorRate`, `Guide_MinimumOverlap_ShorterPartialAdapterIsNotTrimmed`, `Guide_Anywhere_PartialAtTheNormallyForbiddenEndGivesEmptyRead_ForRegularBackAdapterItIsNotFound`, `Guide_MultipleAdapters_BestScoreWins_TieGoesToTheFirstAdapter`, `Rightmost_PicksTheLastOccurrence`, `ErrorCount_AboveOne_IsConvertedPerAdapterToARate`, `DefaultsAreCutadapts_E01_O3_Times1_IndelsOn_AdapterWildcardsOn_ReadWildcardsOff`, `ActionNone_ReportsTheMatchAndKeepsTheRead`, `FindAdapterMatch_ReturnsIntervalsScoreAndErrors`, `Parse_FollowsCutadaptPlacementNotation`, `Validation_RejectsTheInputsCutadaptRejects`. MCP `TrimAdaptersToolTests`: `TrimAdapters_GuideExamples_ThreePrimeFivePrimeAnchoredNonInternal`, `TrimAdapters_Times_AndMatchDetails`, `TrimAdapters_Validation`; the tool name is in the registration contract list.


## R3-WP9 addendum (2026-12-04): linked adapters, `--revcomp`, `--action`, adapter notation / FASTA lists (F441-F443)

Class `SequenceAssembler_AdapterTrimmingLinked_Tests` (Unit/Alignment): `TrimAdapters_MatchesCutadaptOracle_On520NotationActionRevcompCases` (520 oracle rows end to end), `LinkedAdapter_GuideExample_AnchoredFiveRequired_ThreePrimeOptional` (locked guide values), `LinkedAdapter_RequiredFlags_DashA_DashG_AndOverrides`, `LinkedAdapter_HalfAndNoMatchRules`, `Actions_RetainMaskLowercaseCropNone_OnThreePrimeAdapter`, `Actions_LinkedAdapter_RetainKeepsBothAdapters_MaskMarksOutside`, `Actions_RetainAndCrop_RejectTimesAboveOne_NoneReportsAllRounds` (regression: `none` searches all rounds), `Revcomp_ChoosesBetterOrientation_IupacAwareCaseKept`, `Parser_NameParametersBracesAndEllipsis`, `FastaList_NamesParametersAndAnchoring`, `FindAdapterMatch_Linked_ReturnsLinkedMatchWithRetainedInterval`. MCP (`TrimAdaptersToolTests`): `TrimAdapters_LinkedAdapter_GuideExample_ViaCutadaptNotation`, `TrimAdapters_ActionsRevcompAndFastaFile`, extended `TrimAdapters_Validation`.


## R4-WP3 addendum (F492, F493)
`SequenceAssembler_NonAsciiFold_R4WP3_Tests`: `SequenceCase_ToLowerAsciiString_FoldsAsciiOnly`, `AdapterSequence_LongS_IsNotIupacS`, `LowercaseAction_AsciiOnly`. MCP (`AssemblyR4Wp3ToolsTests`, Alignment): `FindAdapterMatch_Binding_FullOccurrence`, `FindAdapterMatch_Binding_NoAdapter_IsNull_AndCutadaptNotation`.

## R10-WP12 addendum (F911): `ReadAdaptersFasta` vs cutadapt 5.2
`SequenceAssembler_ReadAdaptersFasta_Oracle_Tests`: `ReadAdaptersFasta_EqualsCutadaptReadAdaptersFasta_OnGeneratedTexts` (300 texts of `adapters_fasta_oracle.py`: multi-line records, CRLF / lone CR, blank lines, `#` comment lines, empty and multi-word headers, indented lines, no trailing newline, text not starting with `>`), `ReadAdaptersFasta_NullText_Throws_AndEmptyTextYieldsNoRecords`.


## R10-WP11 tests (2026-12-15): real bwa aln -q (F902)

`SequenceAssembler_AssemblersRealBinary_R10WP8_Tests.BwaTrim_TrimmedLengths_EqualRealBwaAln` (300 reads x Q 10 / 20 / 30 = 900 trimmed lengths; oracle `tools/review/oracles/B10/bwa_trim_real_oracle.py`, frozen `bwa_trim_real_oracle.jsonl.gz`). Evidence: `docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md` (R10-WP11).

## R17-WP6 tests (2026-12-21): real cutadapt 4.4 (F1362-F1365)

`SequenceAssembler_Cutadapt44Real_Tests.TrimAdapters_MatchesRealCutadapt44_On400GeneratedOptionSets` (400 option sets x 12 reads = 4800 reads, sequence + reverse-complement flag + per-round errors / start / stop / adapter number against the real `--info-file`; corpus `cutadapt44_real_adapters.jsonl.gz`) and `TrimReads_MatchesRealCutadapt44_QualityNextSeqPolyAMinLength` (150 x 25 reads; `cutadapt44_real_quality.jsonl.gz`; the only tolerated difference is the documented v4.5 short poly-A tail rule). The k-mer pre-filter is covered by the two reads quoted in the Evidence (`-b` read inside the adapter, `-g X...` 5' insertion) inside the first corpus. Oracle: `tools/review/oracles/B10/cutadapt44_real_oracle.py`. Evidence: `docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md` (R17-WP6 addendum). MCP: `trim_adapters` / `find_adapter_match` option `kmerHeuristic`.


## R19d tests (2026-12-21): paired-end cutadapt pipeline and seqtk trimfq vs the real tools (F1365, F1700-F1729)

`SequenceAssembler_CutadaptPairedReal_R19d_Tests`: `RunCutadaptPipeline_EqualsRealCutadapt44_OnAllFeatures` (201 real cutadapt 4.4 runs, >= 500 pairs per feature: -A, -G, -B, --pair-filter, --pair-adapters, --interleaved (via `DeinterleaveReads` / `InterleaveReads`), -M, --max-n, --discard-trimmed / --discard-untrimmed, combined pipeline; output records and `--json` read counts; corpus `cutadapt44_paired_real.jsonl.gz`, oracle `cutadapt44_paired_oracle.py`), `Interleaving_RoundTrips_AndRejectsUnpairedReads`, `Options_AreValidatedLikeCutadapt` (pair-adapters needs pairs / equal adapter counts / times = 1, read 2 options need paired input, mismatched counts, cutting the same end twice).
`SequenceAssembler_SeqtkTrimfqReal_R19d_Tests`: `TrimFastqPhred_EqualsRealSeqtkTrimfq_OnAllOptionSets` (45 option sets x 100 reads vs `seqtk trimfq` 1.4: `-q`, `-l`, `-b`, `-e`, `-L`, combinations, FASTA; corpus `seqtk_trimfq_real.jsonl.gz`, oracle `seqtk_trimfq_oracle.py`), `PhredTrimIndex_MaximumScoringSegment_WithQ3Floor`, `TrimFastqPhred_FixedTrimming_AndErrors`, `TrimFastqPhred_RandomReads_KeepSegmentsOfAtLeastMinLength` (fuzz).
MCP (`Seqeron.Mcp.Alignment.Tests`): `TrimReadPairsToolTests` (`TrimReadPairs_Paired_EqualsRealCutadapt44`, `_Filters_CountEachReason`, `_Interleaved_ReturnsInterleavedOutput`, `_SingleEnd_LeavesReads2Null`, `_InvalidInput_IsRejected`, `QualityTrimReads_SeqtkTrimfq_EqualsRealSeqtk`); tool-surface contract list extended by `trim_read_pairs`.

## R16-WP19 addendum (C3): MCP value test for `nextseq_trim_index`

`Seqeron.Mcp.Alignment.Tests.McpValueTestsR22a.NextSeqTrimIndex_MixedQualityReads_MatchCutadapt52`: 6 hand reads (terminal low-quality run, internal and terminal G runs, graded qualities, a lone low-quality G) with cutoffs 20 / 10; the expected indices (6, 12, 10, 4, 10, 8) are the output of cutadapt 5.2 `qualtrim.nextseq_trim_index` run by oracle `tools/review/oracles/B10/mcp_value_oracle_r22a.py` (reuses the independent oracles; sequences from a 31-bit LCG that the C# test re-implements).

## R25b: demultiplexing, side outputs, adapter index (F2340-F2343)

| Test | Checks |
|------|--------|
| `SequenceAssembler_CutadaptDemuxReal_R25b_Tests.RunCutadaptPipeline_DemultiplexAndSideOutputs_EqualRealCutadapt` | 330 real cutadapt 4.4 runs: every file, info / rest / wildcard text, counts, refusals |
| `...AdapterIndex_IsOnByDefault_AndCutadapt44IndexKeepsTheFirstAdapter` | index on by default (5.2: more matches wins); 4.4: first adapter; `AdapterIndex = false` |
| `...AdapterNames_NumberUnnamedAdaptersAcrossBothReads` | cutadapt's adapter numbering |
| `R25bToolsTests.TrimReadPairs_Demultiplexes_AndReturnsFilesAndInfoText`, `...TrimAdapters_AdapterIndex_IsOnByDefault`, `...TrimReadPairs_RenamePolyAAndReport_AsCutadapt52` | MCP wrappers |

## R26b: default adapter index, report, rename, prefix/suffix, poly-A, revcomp (F2450-F2454)

| Test (`SequenceAssembler_CutadaptReportReal_R26b_Tests`) | Checks |
|------|--------|
| `RunCutadaptPipeline_ReportRenamePolyA_EqualRealCutadapt` | 600 real cutadapt 4.4 runs (4.4 options): output files, info file, full / minimal report, `--json` statistics, `--rename`, `-x/-y`, `--poly-a`, `--revcomp`, refusals |
| `RunCutadaptPipeline_DefaultIndex_EqualsCutadapt52IndexRules` | 400 runs of cutadapt 4.4 with the 5.2 index rules patched in: default index |
| `PolyA_AsCutadapt52_KeepsShortTails_TrimsPolyTHeadsOfRead2_AndReportsHistograms` | 5.2 minimum tail 3, poly-T heads on read 2, poly-A histogram; 4.4 option |
| `ReverseComplement_SingleAndPaired_KeepsTheBetterOrientation` | `--revcomp` single and paired (swap), `rc` suffix, info rc column, report |
| `Rename_PairNames_AndTrimN_FollowTheSources` | `{comment}` alone, paired name check, `--trim-n` case-sensitive, refusals |
| `DefaultIndex_AppliesToTrimAdaptersAndFindAdapterMatch` | ambiguous affix not trimmed by default; `adapterIndex: false` / `cutadapt44Index: true` |

## R27b: remaining cutadapt read-processing options (F2550-F2557)

| Test (`SequenceAssembler_CutadaptOptionsReal_R27b_Tests`) | Checks |
|------|--------|
| `RunCutadaptPipeline_NewOptions_EqualRealCutadapt` (direct / len2 / info2 / aer) | 600 rows from real cutadapt 4.4: `--length-tag`, `--strip-suffix`, `-z` (also `--quality-base 64` with negative qualities), `--discard-casava`, `-L`, `--info-file-paired`, `--max-aer`, filter counts |
| `LengthTag_StripSuffix_CasavaFilter_FollowModifiersAndPredicates` | word boundary of the tag, suffix order, empty suffix, CASAVA header positions |
| `ZeroCapAndQualityTrimming_AcceptNegativeQualities` | characters below the quality base in `-q` and `-z`; FASTA refused by `-z` |
| `MaxAverageErrorRate_UsesFourAccumulatorSum_AndIsNotListedInTheReport` | `expected_errors.h` summation order, empty reads, FASTA, range (0, 1), report omission |
| `Length2AndPairedInfo_NeedPairs_AndSideOutputsNeedTheirFilter` | `-L`, `--info-file-paired` without `--info-file`, refusals |
| `R27bToolsTests` (MCP) | the new `trim_read_pairs` parameters; `action = crop` |

## R32b: one cutadapt kernel (F2840-F2842)

| Test (`SequenceAssembler_CutadaptKernel_R32b_Tests`) | Checks |
|------|--------|
| `TrimAdapters_HugeErrorCount_IsFastAndMatchesTheAdapterLength` | `-e` 7, 1e9, 1e18, infinity; bounded time |
| `TrimAdapters_ErrorCountAboveTheLength_StillWidensTheQueryWindow` | no cap on the aligner's error count (anchored 5') |
| `RunCutadaptPipeline_UnreportableErrorCount_Throws` | report list bound |
| `TrimAdapters_EmptyKmers_FollowTheSelectedCutadaptVersion` | `GTN`, `T`, `A`: 5.x keeps, 4.4 empties |
| `KmerFilter_MatchesBothCutadaptVersions` | 3,000 rows, both finders |
| `TrimAdapters_RightmostFront_PartialAtTheStart`, `_RightmostBack_IsTheMirrorOfTheFrontAdapter` | rightmost k-mer roles |
| `TrimAdapters_Cutadapt44Mode_MatchesRealCutadapt44` | 1,500 real cutadapt 4.4 option sets, refusals included (F2843) |
| `PhredToErrorProbability_EqualsCutadaptsTable` | expected-errors constants |

## Round 16 (p4): pattern dialect (F4053), paired `--revcomp` info files (F2556, F4054)

`SequenceAssembler_CutadaptLengthTag_R33b_Tests`: `LengthTag_PythonPatternDialect_EqualsCPythonRe` (3436 rows from CPython `re`), `LengthTag_ReadsTheTagAsPython` (3 cases), `LengthTag_WhatPythonRejects_IsRejected` (5 cases). `SequenceAssembler_CutadaptPairedRevcompInfo_Tests`: `RecordsAndBothInfoFiles_EqualCutadapt52` (400 rows), `Lowercase_MateWithoutAdaptersOfItsOwn_IsUpperCased`.

## R33b: `--length-tag` group references

`SequenceAssembler_CutadaptLengthTag_R33b_Tests`: `LengthTag_GroupsAndTemplateEscapes_EqualRealCutadapt` (1800 real cutadapt 4.4 runs, 31 tags; new names and failures equal), `LengthTag_BackreferenceBeforeTheLength_TakesItsFirstDigit_AsInPython`.

## B10 p12: `\N{name}` (F4371)

`PythonUnicodeNames_Tests`: listed names and aliases and all algorithmic names equal CPython 3.12 (count and digest), lookup probes, `re.compile` acceptance and matches (`python_unicode_names_oracle.jsonl.gz`). `LengthTag_WhatPythonRejects_IsRejected(\N{DIGIT ONE})` stays: the name holds the tag, and the template refuses `\N`.

## P41: index depth and quality length

- The cutadapt indel index is built on an explicit stack (depth = adapter length + k).
- A quality string whose length differs from the sequence is refused (dnaio's behaviour); it crashed with "Index and length must refer to a location within the string".
