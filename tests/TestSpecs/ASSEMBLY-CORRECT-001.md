# Test Specification: ASSEMBLY-CORRECT-001

**Test Unit ID:** ASSEMBLY-CORRECT-001
**Area:** Assembly
**Algorithm:** K-mer spectrum (two-sided) read error correction
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Liu, Schmidt & Maskell (2013), Musket, *Bioinformatics* 29(3):308-315 | 1 / 3 | https://doi.org/10.1093/bioinformatics/bts690 | 2026-06-13 |
| 2 | Kelley, Schatz & Salzberg (2010), Quake, *Genome Biology* 11:R116 | 1 | https://doi.org/10.1186/gb-2010-11-11-r116 | 2026-06-13 |
| 3 | Song & Florea (2018), Mining statistically-solid k-mers, PMC6311904 | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC6311904/ | 2026-06-13 |
| 4 | Musket 1.1 source code (paracorrect.cpp, voting.cpp, kmer.cpp, main.cpp) | 1 | https://sourceforge.net/projects/musket/files/latest/download | 2026-11-25 |

### 1.2 Key Evidence Points

1. A k-mer is *trusted/solid* when its multiplicity ≥ a coverage cut-off; *untrusted/weak* otherwise — Musket [1]; Quake [2]; [3].
2. A base is *trusted* if it is covered by any trusted k-mer; trusted bases are not modified — Musket [1]; Quake [2].
3. Two-sided correction finds a *unique* alternative base making the leftmost and rightmost k-mers covering position *i* trusted, one correction per iteration; corrections are single-base substitutions (≤1 error per k-mer) — Musket [1][4].
5. Musket counts canonical k-mers and adds an aggressive one-sided stage (-maxerr) and a voting stage (min vote 3) — [4].
4. If more than one alternative makes the covering k-mers trusted, the base is left unchanged (ambiguity) — Musket [1]; [3].

### 1.3 Documented Corner Cases

- Ambiguous position (>1 valid alternative) → base unchanged [1].
- No valid correcting base → base unchanged / read uncorrected [2].
- ≤1-error-per-k-mer assumption limits multi-error k-mers [1].

### 1.4 Known Failure Modes / Pitfalls

1. A solid k-mer may still contain an error, and a weak k-mer may be error-free — the cut-off cannot perfectly separate them [2][3].
2. Multiple substitution errors inside a single k-mer may not be correctable under the two-sided rule [1].

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `ErrorCorrectReads(reads, kmerSize, minKmerFrequency)` | SequenceAssembler | Canonical | Musket stage 1 to convergence over a canonical (both-strand) spectrum (`ErrorCorrectionOptions.TwoSided`); defaults k = 21, cut-off 3 |
| `ErrorCorrectReads(reads, kmerSize, minKmerFrequency, ErrorCorrectionOptions)` | SequenceAssembler | Canonical | Musket 1.1 corrector (`ErrorCorrectionOptions.Musket`) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Output read count equals input read count | Yes | Substitution-only model [1][2] |
| INV-2 | Each output read has the same length as its input (no indels) | Yes | Single-base substitution edits [1][2] |
| INV-3 | A position covered by any trusted k-mer is never modified | Yes | Trusted-base rule [1][2] |
| INV-4 | (two-sided stage) A base is changed only to a base that makes its leftmost and rightmost covering k-mers trusted, and only when that base is unique | Yes | Two-sided unique-alternative rule [1][4] |
| INV-5 | Determinism: same inputs → same output | Yes | Musket candidate/heap order; spectrum built once |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Single-substitution correction | k=3, cut-off=2; 3×`ACGTACGT` + 1×`ACGTTCGT` | Error read → `ACGTACGT`; all four outputs `ACGTACGT` | [1] two-sided unique alternative; derived spectrum |
| M2 | Trusted base unchanged | All reads identical (`ACGTACGT` ×3), k=3, cut-off=2 | Every output equals input (no modification) | [1][2] trusted-base rule |
| M3 | Ambiguous position unchanged | k=1, cut-off=2; reads `A,A,C,C,G` + `T` | `T` stays `T` (A and C both valid) | [1] ambiguity rule |
| M4 | No valid correction | k=3, cut-off=2; reads where erroneous position has no trusted alternative | erroneous base unchanged | [2] no correcting set |
| M5 | Count and length preserved | Any inputs | output count = input count; per-read length unchanged | INV-1/INV-2 [1][2] |
| M6 | Null reads → exception | `ErrorCorrectReads(null)` | `ArgumentNullException` | Documented failure mode |
| M7 | kmerSize < 1 → exception | `ErrorCorrectReads(reads, 0)` | `ArgumentOutOfRangeException` | Documented failure mode |
| M8 | Leftmost/rightmost probe | k=3, cut-off 2; TCTCT, TCGCT | TCGCT → TCTCT | [1][4] |
| M9 | Canonical counting | 3×GAAGCCTGTAATC + GATTACGGGCTTC, k=3 | 3-arg default / canonical / Musket → GATTACAGGCTTC; explicit forward-only (`TwoSidedForwardStrand`) → AATTACGGGCTTC | [4] main.cpp |
| M10 | Aggressive stage error budget | 3×AAAAAAAA + AACCAAAA, k=4, Musket maxerr 0/1/2/4 | unchanged/unchanged/fixed/fixed | [4] paraCorrectCore |
| M11 | One correction per iteration | maxiter 1 vs 2 | first error only vs both | [4] ParaCorrect |
| M12 | Voting stage | ACAATCTTCA, ACAATTGTCA, ACTATTGTCA, k=3 | all ACAATTGTCA | [4] voting.cpp |
| M13 | Oracle table | 10 random cases (6 Musket, 2 default = canonical two-sided, 2 `Forward` = `TwoSidedForwardStrand`; `correct_default_oracle.py`) | transcription oracle output | [4] |
| M14 | Validation | cut-off < 1, null read, null options, maxiter 0, maxerr −1 | ArgumentOutOfRange / Argument / ArgumentNull | |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Correct reads pass through | No errors present | output equals input (upper-cased) | Trusted reads not altered |
| S2 | Case-insensitive | lowercase erroneous read | corrected and upper-cased | Matches analyzer convention |
| S3 | Determinism | run twice | identical outputs | INV-5 |

| P1 | Property (INV-2/INV-3) | fixed-seed random reads + injected substitutions | length preserved; trusted-in-input positions unchanged | INV-2, INV-3; O(n·r·k²) property test |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Read shorter than k | k=5, read `ACG` | returned unchanged (upper-cased) | No covering k-mers |
| C2 | Empty read list | `[]` | empty result | Boundary |
| C3 | Deviation (b) look-ahead | CGCGT, ACCGT, k=3, Musket | ACCGT kept | Evidence, deviation (b) |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No prior test file for `ErrorCorrectReads`. Searched `tests/Seqeron/Seqeron.Genomics.Tests/` — only sibling `SequenceAssembler_*` tests exist (MergeContigs, Scaffold, CalculateCoverage, ComputeConsensus, QualityTrimReads). No `ErrorCorrect`/`CORRECT` test present.
- Pre-existing production code existed but was non-conforming (single-window middle-base heuristic, first-match accepted, no ambiguity rule, no validation).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | New unit |
| M2 | ❌ Missing | New unit |
| M3 | ❌ Missing | New unit |
| M4 | ❌ Missing | New unit |
| M5 | ❌ Missing | New unit |
| M6 | ❌ Missing | New unit |
| M7 | ❌ Missing | New unit |
| S1 | ❌ Missing | New unit |
| S2 | ❌ Missing | New unit |
| S3 | ❌ Missing | New unit |
| P1 | ❌ Missing | New unit (property test, O(n·r·k²) DoD) |
| C1 | ❌ Missing | New unit |
| C2 | ❌ Missing | New unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssembler_ErrorCorrectReads_Tests.cs` — all cases for this unit.
- **Remove:** none (no prior tests existed).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| SequenceAssembler_ErrorCorrectReads_Tests.cs | Canonical | 13 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented worked-example correction test | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented trusted-base-unchanged test | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented ambiguity test | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented no-valid-correction test | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented count/length preservation test | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented null-reads exception test | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented kmerSize<1 exception test | ✅ Done |
| 8 | S1 | ❌ Missing | Implemented correct-reads passthrough test | ✅ Done |
| 9 | S2 | ❌ Missing | Implemented case-insensitive test | ✅ Done |
| 10 | S3 | ❌ Missing | Implemented determinism test | ✅ Done |
| 11 | P1 | ❌ Missing | Implemented fixed-seed property test (INV-2/INV-3) | ✅ Done |
| 12 | C1 | ❌ Missing | Implemented read-shorter-than-k test | ✅ Done |
| 13 | C2 | ❌ Missing | Implemented empty-list test | ✅ Done |

**Total items:** 13
**✅ Done:** 13 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `ErrorCorrectReads_SingleSubstitution_CorrectsToTrustedSequence` |
| M2 | ✅ Covered | `ErrorCorrectReads_AllReadsTrusted_LeavesUnchanged` |
| M3 | ✅ Covered | `ErrorCorrectReads_AmbiguousAlternative_LeavesBaseUnchanged` |
| M4 | ✅ Covered | `ErrorCorrectReads_NoTrustedAlternative_LeavesBaseUnchanged` |
| M5 | ✅ Covered | `ErrorCorrectReads_Always_PreservesCountAndLength` |
| M6 | ✅ Covered | `ErrorCorrectReads_NullReads_Throws` |
| M7 | ✅ Covered | `ErrorCorrectReads_KmerSizeBelowOne_Throws` |
| S1 | ✅ Covered | `ErrorCorrectReads_ErrorFreeReads_PassThroughUnchanged` |
| S2 | ✅ Covered | `ErrorCorrectReads_LowercaseInput_CorrectsAndUpperCases` |
| S3 | ✅ Covered | `ErrorCorrectReads_RunTwice_IsDeterministic` |
| P1 | ✅ Covered | `ErrorCorrectReads_RandomReads_PreservesLengthAndTrustedPositions` |
| C1 | ✅ Covered | `ErrorCorrectReads_ReadShorterThanK_ReturnsUnchanged` |
| C2 | ✅ Covered | `ErrorCorrectReads_EmptyReadList_ReturnsEmpty` |
| M8 | ✅ Covered | `ErrorCorrectReads_TwoSidedRule_ProbesOnlyLeftmostAndRightmostKmers` |
| M9 | ✅ Covered | `ErrorCorrectReads_ReverseStrandReads_CanonicalSpectrumCorrects_ForwardSpectrumMiscorrects` |
| M10 | ✅ Covered | `ErrorCorrectReads_AggressiveStage_TwoErrorsInOneKmer_NeedMaxErrorsTwo` (4) |
| M11 | ✅ Covered | `ErrorCorrectReads_TwoSidedStage_OneCorrectionPerIteration` (2) |
| M12 | ✅ Covered | `ErrorCorrectReads_VotingStage_FixesWhatOneSidedStageLeaves` |
| M13 | ✅ Covered | `ErrorCorrectReads_MatchesMusketTranscriptionOracle` (8) |
| M14 | ✅ Covered | `ErrorCorrectReads_MinKmerFrequencyBelowOne_Throws` (2), `_NullReadElement_ThrowsArgumentException`, `_InvalidOptions_Throw`, `ErrorCorrectionOptions_Presets_MatchMusketDefaults` |
| C3 | ✅ Covered | `ErrorCorrectReads_AggressiveStage_LookAheadUsesTruePrecedingKmers` |

---

## 6. Assumption Register

**Total assumptions:** 1

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Default `kmerSize` = 21 (Musket `option.cpp`) / `minKmerFrequency` = automatic (`null`, Musket `-minmulti -1` → `main.cpp findWatershed`; R1-WP8 A9-3 flipped it from the constant 3) | Defaults sourced; library and MCP equal |

---

## 7. Open Questions / Decisions

1. Quake/Musket additionally trim or discard reads that cannot be corrected (Musket `-maxtrim`, default off; implemented R1-WP21) and Quake uses quality-weighted (q-mer) counting (implemented as the separate opt-in `ErrorCorrectReadsQuake`, R1-WP21b; `ErrorCorrectReads` itself keeps counts and lengths). Recorded in algorithm doc §5.3.
2. (2026-11-25, resolved by round-1 audit A9-1) The three-argument overload counts canonical k-mers as Musket; the forward-strand spectrum is the explicit opt-out `ErrorCorrectionOptions.TwoSidedForwardStrand` (test M9 shows its miscorrection). Test additions: `ErrorCorrectReads_MatchesMusketTranscriptionOracle` rows `Default` (canonical) and `Forward`; MCP `ErrorCorrectReads_MusketOptions_DelegateToCore` (default = canonical, `countReverseComplement: false` = forward-only).

## R1-WP4 addendum (2026-11-25): non-ACGT rule (A2-5)

Musket 2-bit encoding (`kmer.cpp` `Kmer::encode`): non-ACGT symbols are A in the spectrum and in every k-mer lookup; a base no correction assigns keeps its upper-cased input symbol. Oracle: `wp4_oracle.musket_fold_correct` (Musket stage 1-3 transcription + encoding) equals the C# output on 375 random cases x 7 seeds (N/IUPAC/U/lower case, k 5-9, cut-off 2-3, Musket options). Tests: `ErrorCorrectReads_NAtABaseThatIsA_IsSeenAsA_AndKeepsItsSymbol`, `ErrorCorrectReads_NAtABaseThatIsNotA_IsCorrectedToTheTrustedBase`, `ErrorCorrectReads_IupacCodeUracilAndLowerCase_AreFoldedUpperCasedAndCorrected`.

## R1-WP8 addendum: automatic cut-off (A9-3) and `MusketExact` (A9-5)

Class `SequenceAssembler_ErrorCorrectReads_AutoCutoff_Tests` (Genomics.Tests) + MCP `ErrorCorrectReadsTests`. Oracle: `tools/review/oracles/B10/musket_cutoff_oracle.py` (+ `musket_oracle.py` `exact=True`); every expected value is the oracle's output.

| ID | Test | What it locks |
|----|------|---------------|
| A1 | `EstimateKmerCutoff_Histogram_MatchesMusketFindWatershed` (10 rows) | valley = first rise after the error slope (scan from 2, +1), lowest bin ≥ 100 before the peak, bins < 100 ignored, no-rise/short histograms read 0 past the end (≥ 3) |
| A2 | `BuildKmerMultiplicityHistogram_CanonicalMergesStrands_ForwardDoesNot`, `_TopBinDropped_NonAcgtFoldedToA_PalindromeCountedOnce`, `_NoRepeatedKmer_HasLengthOne` | Musket histogram: singletons not tabulated, top bin dropped (`j < maxMulti`), canonical grouping, non-ACGT as A |
| A3 | `EstimateKmerCutoff_FromReads_IsTheEstimateOfTheirHistogram` | reads → histogram → estimate |
| A4 | `ErrorCorrectReads_NullCutoff_UsesTheHistogramValley_NotTheConstantThree`, `_NullCutoff_FollowsTheStrandOptionOfTheSpectrum`; changed `ErrorCorrectReads_DefaultParameters_AreMusketK21AndAutomaticCutoff` | null/omitted cut-off = estimate (default flip) |
| A5 | `MusketExact_PresetIsMusketPlusVerbatim`, `_StageTwoPredecessorSkipsABase`, `_StageOneLeftKmerIsSplicedForShortReads`, `_SingletonKmersAreDropped_CutoffOneActsAsTwo_CutoffZeroTrustsEverything`, `_CutoffValidation_ZeroOnlyWhenVerbatim`, `_ReadsOverTwoFiftyFiveBases_AreNeitherCountedNorCorrected`, `_LowerCaseInput_IsUpperCased_AsMuskets_Reader` | the verbatim musket-1.1 behaviours; upper-casing is Musket's own (`kseq.cpp`) |
| A6 | MCP `ErrorCorrectReads_OmittedCutoff_IsEstimatedFromTheHistogram_AndMusketExactIsExposed` | wrapper delegation of the optional cut-off and `musketExact` |

Fuzz/Properties/Metamorphic assembly tests were re-run (call sites pass explicit cut-offs; the default-cut-off ones assert well-formedness only).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP `AssemblyHelperToolsTests`: `KmerHistogramAndCutoff_Binding_MatchMusketOracle`, `KmerCutoffTools_Schema_ValidatesCorrectly`. Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`AssemblyErrorCorrectionFuzzTests`** (`Fuzzing/AssemblyErrorCorrectionFuzzTests.cs`, 17 test methods): `ErrorCorrectReads_WorkedExample_CorrectsSingleSubstitution`, `ErrorCorrectReads_ErrorFreeHighCoverage_LeavesReadsUnchanged`, `ErrorCorrectReads_LowerCaseError_UppercasedAndCorrected`, `ErrorCorrectReads_CutoffAboveAllMultiplicities_ReturnsReadsUnchanged`, `ErrorCorrectReads_AllDistinctSingletonReads_ReturnsReadsUnchanged`, `ErrorCorrectReads_ZeroCoverage_NeverCorrects_NeverThrows`, `ErrorCorrectReads_AllErrorReads_NoSolidSpectrum_NoOpTerminates`, `ErrorCorrectReads_PathologicalHomopolymers_NoCrash`, `ErrorCorrectReads_NoUniqueAlternative_LeavesBaseUnchanged`, `ErrorCorrectReads_EmptyReadList_ReturnsEmpty`, `ErrorCorrectReads_SingleEmptyRead_ReturnsEmptyReadUnchanged`, `ErrorCorrectReads_AllReadsShorterThanK_ReturnedUppercasedUnchanged`, `ErrorCorrectReads_MixedEmptyAndShortReads_NoCrash`, `ErrorCorrectReads_NullReadList_Throws`, `ErrorCorrectReads_NonPositiveKmerSize_Throws`, `ErrorCorrectReads_RandomInputs_NeverThrows_WellFormed_Deterministic`, `ErrorCorrectReads_MusketOptions_RandomInputs_NeverThrows_WellFormed_Deterministic`

**`SequenceAssembler_ErrorCorrectReads_AutoCutoff_Tests`** (`Unit/Alignment/SequenceAssembler_ErrorCorrectReads_AutoCutoff_Tests.cs`, 14 test methods): `EstimateKmerCutoff_Histogram_MatchesMusketFindWatershed`, `BuildKmerMultiplicityHistogram_CanonicalMergesStrands_ForwardDoesNot`, `BuildKmerMultiplicityHistogram_TopBinDropped_NonAcgtFoldedToA_PalindromeCountedOnce`, `BuildKmerMultiplicityHistogram_NoRepeatedKmer_HasLengthOne`, `EstimateKmerCutoff_FromReads_IsTheEstimateOfTheirHistogram`, `ErrorCorrectReads_NullCutoff_UsesTheHistogramValley_NotTheConstantThree`, `ErrorCorrectReads_NullCutoff_FollowsTheStrandOptionOfTheSpectrum`, `MusketExact_PresetIsMusketPlusVerbatim`, `MusketExact_StageTwoPredecessorSkipsABase`, `MusketExact_StageOneLeftKmerIsSplicedForShortReads`, `MusketExact_SingletonKmersAreDropped_CutoffOneActsAsTwo_CutoffZeroTrustsEverything`, `MusketExact_CutoffValidation_ZeroOnlyWhenVerbatim`, `MusketExact_ReadsOverTwoFiftyFiveBases_AreNeitherCountedNorCorrected`, `MusketExact_LowerCaseInput_IsUpperCased_AsMuskets_Reader`

**`SequenceAssembler_ErrorCorrectReads_Tests`** (`Unit/Alignment/SequenceAssembler_ErrorCorrectReads_Tests.cs`, 28 test methods): `ErrorCorrectReads_SingleSubstitution_CorrectsToTrustedSequence`, `ErrorCorrectReads_AllReadsTrusted_LeavesUnchanged`, `ErrorCorrectReads_AmbiguousAlternative_LeavesBaseUnchanged`, `ErrorCorrectReads_NoTrustedAlternative_LeavesBaseUnchanged`, `ErrorCorrectReads_Always_PreservesCountAndLength`, `ErrorCorrectReads_NullReads_Throws`, `ErrorCorrectReads_KmerSizeBelowOne_Throws`, `ErrorCorrectReads_ErrorFreeReads_PassThroughUnchanged`, `ErrorCorrectReads_LowercaseInput_CorrectsAndUpperCases`, `ErrorCorrectReads_RunTwice_IsDeterministic`, `ErrorCorrectReads_ReadShorterThanK_ReturnsUnchanged`, `ErrorCorrectReads_RandomReads_PreservesLengthAndTrustedPositions`, `ErrorCorrectReads_EmptyReadList_ReturnsEmpty`, `ErrorCorrectReads_TwoSidedRule_ProbesOnlyLeftmostAndRightmostKmers`, `ErrorCorrectReads_ReverseStrandReads_CanonicalSpectrumCorrects_ForwardSpectrumMiscorrects`, `ErrorCorrectReads_AggressiveStage_TwoErrorsInOneKmer_NeedMaxErrorsTwo`, `ErrorCorrectReads_TwoSidedStage_OneCorrectionPerIteration`, `ErrorCorrectReads_VotingStage_FixesWhatOneSidedStageLeaves`, `ErrorCorrectReads_AggressiveStage_LookAheadUsesTruePrecedingKmers`, `ErrorCorrectReads_MatchesMusketTranscriptionOracle`, `ErrorCorrectReads_MinKmerFrequencyBelowOne_Throws`, `ErrorCorrectReads_NullReadElement_ThrowsArgumentException`, `ErrorCorrectReads_InvalidOptions_Throw`, `ErrorCorrectionOptions_Presets_MatchMusketDefaults`, `ErrorCorrectReads_DefaultParameters_AreMusketK21AndAutomaticCutoff`, `ErrorCorrectReads_NAtABaseThatIsA_IsSeenAsA_AndKeepsItsSymbol`, `ErrorCorrectReads_NAtABaseThatIsNotA_IsCorrectedToTheTrustedBase`, `ErrorCorrectReads_IupacCodeUracilAndLowerCase_AreFoldedUpperCasedAndCorrected`

## R1-WP21 addendum (2026-12-03): `-maxtrim` / `-multik` (A9-4)

| ID | Test | What it locks |
|----|------|---------------|
| B1 | `MaxTrim_Zero_IsTheDefault_AndKeepsReadLength`, `DefaultOptions_AreUnchanged_ByTheNewOptions` | opt-in, backward compatible |
| B2 | `MaxTrim_CutsTheReadToItsLongestTrustedKmerRun`, `MaxTrim_BelowTheRequiredCut_KeepsTheReadWhole`, `MaxTrim_Threshold_IsInclusive` (2 rows), `MaxTrim_Negative_IsRejected` | isTrimmable: longest trusted run + k, `removed <= maxTrim` inclusive |
| B3 | `FullCorrector_StopsWhenNoUntrustedKmerHasATrustedAlternative` | ParaCorrect returns true for maximum vote 0 -> never trimmed |
| B4 | `MultiK_AppliesTheSizesInOrder_EachWithItsOwnEstimatedCutoff`, `MultiK_SingleSize_EqualsPlainCorrectionWithTheEstimatedCutoff`, `MultiK_InvalidSizes_AreRejected`, `MultiK_DuplicateSizes_AreIgnored` | sequential multik, per-k estimated cut-off |
| B5 | Fuzz `AssemblyErrorCorrectionTrimMultiKFuzzTests.TrimAndMultiK_RandomInputs_HoldInvariants` | no throw, count, slice-of-corrected, <= maxTrim removed, deterministic |
| B6 | MCP `ErrorCorrectReads_MaxTrimAndMultiK_DelegateToCore` | wrapper delegation (`maxTrim`, `multiKmerSizes`) |

Oracle `wp21_musket_trim_multik_oracle.py`, 3000/3000 random cases equal (Evidence). Expected values in the unit tests are the oracle's output.

## R1-WP21b addendum (2026-12-04): Quake q-mer corrector (A9-6)

New opt-in API `SequenceAssembler.ErrorCorrectReadsQuake(reads, qualities, k, QuakeOptions)`, `CountQmers`, `EstimateQuakeCutoff` (file `SequenceAssembler.Quake.cs`); MCP `error_correct_reads_quake`.

| ID | Test | What it locks |
|----|------|---------------|
| C1 | `CountQmers_WeightIsProductOfBaseProbabilities`, `CountQmers_SkipsNonAcgtAndLowWeightOccurrences`, `CountQmers_Phred64Offset` | q-mer weight `max(.25, 1-10^(-Q/10))` product, canonical key, N / 1e-4 rule, offset 64 (hand-derived) |
| C2 | `EstimateQuakeCutoff_MatchesOracleFits` (3 fits), `EstimateQuakeCutoff_NoErrorPeak_Throws` | cov_model_qmer.r fit (BFGS = R vmmin) and grid cut-off vs `quake_oracle.py`; est.cov "no reliable peak" stop |
| C3 | `ErrorCorrectReadsQuake_MatchesOracle_AllCases` (40 cases: k 8-11, explicit cut-off 2/3.5/5, learned or uniform error model, keep on/off; >1000 changed reads, >30 trimmed) | correct_cc / error regions / learning / trim / output tags equal the oracle, read by read, incl. qualities |
| C4 | `ErrorCorrectReadsQuake_FixesLowQualitySubstitution_AndMarksQuality`, `_ShortReadIsRemoved_UnlessKeepUncorrected`, `_UncorrectableTail_IsTrimmedToTheUntrustedKmer`, `_BwaTrimOfLowQualityTail`, `_ModelCutoff_IsUsedWhenNoExplicitCutoff`, `_Validation` | worked behaviours, `-u`, `-t`, `-l`, validation |
| C5 | Fuzz `AssemblyErrorCorrectionQuakeFuzzTests.Quake_RandomInputs_HoldInvariants` | no throw, deterministic, slices/substitutions only, Phred-2 marking, status tags, count bounds |
| C6 | MCP `ErrorCorrectReadsQuake_DelegatesToCore` | wrapper delegation |


## R2-WP2 addendum (2026-12-04)

Duplication sweep F270-F274: new tests are listed in the R2-WP2 addendum of `ASSEMBLY-DBG-001.md`; existing expectations unchanged.

## R2-WP6 tests (2026-12-04)

A19-26 MCP `count_qmers` / `estimate_quake_cutoff` (`QuakeQmerToolsTests`, Mcp.Alignment.Tests): `CountQmers_Binding_WeightsByQuality` (ACGT, k = 2, Q40: AC 1.9996, CG 0.9998), `CountQmers_InvalidArguments_SurfaceLibraryExceptions`, `EstimateQuakeCutoff_Binding_MatchesLibraryModel`, `EstimateQuakeCutoff_InvalidArguments_SurfaceLibraryExceptions`.


## R3-WP2 addendum — F342 (A20-3) — `ErrorCorrectReads(reads, k, cutoff)` default = Musket preset

Tests: SequenceAssembler_ErrorCorrectReads_Tests.ErrorCorrectReads_Default_IsTheMusketPreset_TwoSidedStaysExplicit; AutoCutoff / oracle "Default" rows now pass `TwoSided` explicitly.

## R4-WP11a addendum (2026-12-05): Quake `--gc` / `--int` (A21-38, F550-F551)

`SequenceAssembler_QuakeGcInt_Tests` (oracle `quake_gc_int_oracle.py`): `CountKmersQuake_MatchesOracle_24Cases`, `CountKmersQuake_HandWorked_CanonicalAndNSkipped`, `EstimateQuakeCutoffInteger_MatchesOracle_40Cases` (26 fits, 14 R failures; well-posed fits equal to 6 digits), `EstimateQuakeCutoffInteger_Validation`, `EstimateQuakeCutoffPerAt_MatchesOracle_14Spectra`, `EstimateQuakeCutoffPerAt_EmptyBinOrWrongLength_Throws`, `ErrorCorrectReadsQuake_PerAtCutoffs_MatchesOracle_60Cases`, `ErrorCorrectReadsQuake_IntegerCounts_MatchesOracle_40Cases`, `ErrorCorrectReadsQuake_PerAtResult_ReportsCutoffs_AndModelFailureThrows`, `ErrorCorrectReadsQuake_PerAtCutoffs_EqualScalarWhenAllEqual`. MCP (`QuakeGcIntToolsTests`): `CountQmers_IntegerCounts_DelegatesToCountKmersQuake`, `ErrorCorrectReadsQuake_AtCutoffsAndIntegerCounts_DelegateToCore`, `EstimateQuakeCutoff_IntegerCounts_MatchesLibrary_AndGcMode_ReturnsAtCutoffs`. The model cut-off of `ErrorCorrectReadsQuake` is rounded to 7 significant digits (R `cat`); the Quake fuzz tests are unchanged.

## R17-WP5 tests (2026-12-21): real jellyfish / KMC (F1360)

`KmerAnalyzer_RealCounters_Tests.CountKmers_AcgtOnly_EqualsRealJellyfishAndKmcTables` (150 inputs, both tools, canonical and forward, k 1..31, count bounds; corpus `kmer_counters_real_oracle.jsonl.gz`, oracle `tools/review/oracles/B10/kmer_counters_real_oracle.py`). Evidence: `docs/Evidence/ASSEMBLY-CORRECT-001-Evidence.md` (R17-WP5 addendum).

## R24c tests (F2276)

MCP `BayesHammerLibrariesToolTests`: `CorrectReadsBayesHammer_Libraries_MatchRealPairCountsAndCore_AndShareOneIndex`, `CorrectReadsBayesHammer_Libraries_InvalidArguments_Throw`.

## B10 P31: Quake input validation

- `SequenceAssembler_UnnamedReadSeed_Tests.EstimateQuakeCutoff_RejectsImpossibleInputs`, `EstimateQuakeCutoff_HugeOutlierCount_DoesNotChangeTheFit`.

## B10 audit p43

- `SequenceAssembler_ExtremeNumericArguments_P43_Tests`: huge k-mer size, empty per-AT sample with huge k, huge `TrimQuality`.
