# Test Specification: ASSEMBLY-OLC-001

**Test Unit ID:** ASSEMBLY-OLC-001
**Area:** Assembly
**Algorithm:** Overlap-Layout-Consensus (overlap detection + OLC assembly)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-09-28

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Compeau, Pevzner & Tesler (2011), "How to apply de Bruijn graphs to genome assembly", Nat Biotechnol 29:987–991 | 1 | https://doi.org/10.1038/nbt.2023 | 2026-06-13 |
| 2 | Langmead B., "Overlap Layout Consensus assembly" (JHU lecture notes) | 3 | https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_olc.pdf | 2026-06-13 |
| 3 | Langmead B., "Assembly & Shortest Common Superstring" (JHU lecture notes) | 3 | https://www.cs.jhu.edu/~langmea/resources/lecture_notes/16_assembly_scs_v2.pdf | 2026-06-13 |

### 1.2 Key Evidence Points

1. Overlap graph: one node per read; directed edge A→B when a suffix of A equals a prefix of B with overlap length above a minimum threshold — Source 1 (overlap graph); Source 2 p.5; Source 3 p.16, p.23.
2. Report only the longest suffix-prefix match for an ordered pair — Source 2 p.10.
3. Edge weight = overlap length; for `GTACGTACGAT` 6-mers with minOverlap 4 the graph has 12 directed edges with weights 4 and 5 — Source 3 p.24–25 (re-derived in §1 Evidence dataset).
4. Layout = find a Hamiltonian path; exact layout is NP-complete → heuristic layout in practice — Source 1.
5. Layout uses transitive-edge reduction then emits contigs along non-branching stretches; consensus = per-column majority vote — Source 2 p.21–25, p.28.
6. Greedy maximal-overlap merging is a heuristic and not necessarily optimal — Source 3 p.45, p.57.
7. All-pairs overlap detection is O(N²) (O(d²n²)); suffix-tree overlap is O(N + a) — Source 2 p.10, p.16.

### 1.3 Documented Corner Cases

- Reads with no above-threshold overlap → no edges → each read is its own singleton contig (Source 1 overlap-graph definition; Source 2 layout).
- Unresolvable repeats split the layout into multiple contigs (Source 2 p.25).
- Report only the longest overlap per ordered pair (Source 2 p.10).
- Empty read set: no source specifies behavior → treated as the trivial empty→empty identity case (see §6 ASSUMPTION-2).

### 1.4 Known Failure Modes / Pitfalls

1. Greedy layout can produce a longer-than-minimal superstring (suboptimal) — Source 3 p.57.
2. Repeats longer than the read/k-mer length collapse and foil reconstruction — Source 3 p.58–62.
3. Sequencing errors create spurious dead-end branches that must be pruned — Source 2 p.26.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `AssembleOLC(reads, parameters)` | SequenceAssembler | Canonical | Full OLC: overlap → greedy layout → chain consensus → stats |
| `FindAllOverlaps(reads, minOverlap, minIdentity)` | SequenceAssembler | Canonical | Builds the directed overlap graph (edges with overlap length) |
| `FindOverlap(s1, s2, minOverlap, minIdentity)` | SequenceAssembler | Internal | Longest suffix-prefix overlap for one ordered pair; tested via FindAllOverlaps + 1 direct case |
| `FindAllOverlaps(reads, minOverlap, minIdentity, CancellationToken, IProgress)` | SequenceAssembler | Delegate | Cancellable variant; smoke test proving same results + cancellation |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `FindAllOverlaps` never reports a self-overlap: `ReadIndex1 != ReadIndex2` for every edge | Yes | Source 1 (nodes are distinct reads); Source 2 p.5 |
| INV-2 | Every reported `OverlapLength` ≥ `minOverlap` and ≤ min(len(read1), len(read2)) | Yes | Source 2 p.5 (`l`), p.10 (longest match) |
| INV-3 | The reported overlap for an ordered pair is the **longest** suffix-prefix match (no longer valid overlap exists) | Yes | Source 2 p.10 |
| INV-4 | For an unambiguous tiling, the assembled contig is a superstring containing every input read as a substring; its length ≤ Σ read lengths and ≥ the longest single read | Yes | Source 1 (path merges reads in order); Source 3 p.26 (superstring) |
| INV-5 | Reads with no above-threshold overlap each appear as their own contig (count of contigs = count of reads when the overlap graph is edgeless) | Yes | Source 1 (no edge below threshold); Source 2 layout |
| INV-6 | `AssemblyResult.TotalLength` = Σ over emitted contigs of contig length; `LongestContig` = max contig length | Yes | Definitional (assembly statistics) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | FindAllOverlaps_6mers_ExactGraph | `FindAllOverlaps` on the 6 distinct 6-mers of `GTACGTACGAT`, minOverlap 4, identity 1.0 | Exactly the 12 directed edges (A→B,len) from the Evidence table; 12 edges total | Source 3 p.24–25 (re-derived) |
| M2 | FindAllOverlaps_NoSelfOverlap | Overlap graph contains no self edges | Every edge has `ReadIndex1 != ReadIndex2` (INV-1) | Source 1; Source 2 p.5 |
| M3 | FindOverlap_LongestSuffixPrefix | `FindOverlap("CTCTAGGCC","TAGGCCCTC",3,1.0)` | length 6, pos1 = 3, pos2 = 0 (longest suffix-prefix `TAGGCC`) | Source 2 p.5, p.10 |
| M4 | AssembleOLC_UnambiguousChain_SingleContig | `AssembleOLC(["AAAAACCCCC","CCCCCGGGGG","GGGGGTTTTT"], minOverlap 5, identity 1.0, minLen 10)` | One contig `AAAAACCCCCGGGGGTTTTT` (length 20); TotalReads 3 | Source 2 p.5 + consensus chain merge; INV-4 |
| M5 | AssembleOLC_NoOverlaps_Singletons | `AssembleOLC(["AAAAAAAAAA","CCCCCCCCCC","GGGGGGGGGG"], minOverlap 5, identity 1.0, minLen 5)` | 3 contigs, each equal to an input read; TotalLength 30 | Source 1 (edgeless graph); INV-5 |
| M6 | AssembleOLC_EmptyReads_EmptyResult | `AssembleOLC([])` | Empty contigs; TotalLength 0; TotalReads 0 | §6 ASSUMPTION-2 (trivial identity) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | FindOverlap_IdentityThreshold | overlap with 1 mismatch in 8 (7/8 = 0.875) | accepted at minIdentity 0.85, rejected at 0.95 | Source 2 p.11–15 (approximate overlap) |
| S2 | FindOverlap_MinOverlapBoundary | overlap exactly = minOverlap accepted; one below rejected | accept at L = minOverlap, null below | Source 2 p.5 (`l`) |
| S2a | A1-5 null handling | null read set → AssembleOLC empty; null read / null contig → ArgumentException; null collection/sequence in FindAllOverlaps/FindOverlap/CalculateIdentity → ArgumentNullException | eager, no NRE | `NullCollectionsAndElements_AreRejected` (SequenceAssemblerTests) |
| S3 | FindAllOverlaps_BelowThreshold_NoEdges | reads sharing only a 3-base overlap, minOverlap 4 | empty overlap list | INV-2 |
| S4 | AssembleOLC_ContigLengthBounds | contig length ≤ Σ read lengths and ≥ longest read, for the unambiguous chain | bounds hold (property) | INV-4 |
| S5 | FindAllOverlaps_Cancellable_SameResult | cancellable overload with `CancellationToken.None` yields same edge set as the basic overload | edge sets equal | Delegate smoke |
| S6 | FindAllOverlaps_Cancellable_Throws | cancellable overload with an already-cancelled token | throws `OperationCanceledException` | Delegate smoke |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | AssembleOLC_RepeatLimitation | reads with an internal repeat are not collapsed into a contig shorter than the longest read | result respects INV-4 lower bound | Source 3 p.58–62 (documents heuristic limitation, not exactness) |
| C2 | FindAllOverlaps_CaseInsensitive | lowercase reads produce the same overlaps as uppercase | identical edge set | `CalculateIdentity` is case-insensitive |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssemblerTests.cs` — a broad fixture covering many `SequenceAssembler` methods (FindOverlap, FindAllOverlaps, CalculateIdentity, AssembleOLC, AssembleDeBruijn, MergeContigs, CalculateStats, Scaffold, CalculateCoverage, ComputeConsensus, QualityTrimReads, ErrorCorrectReads). The OLC-relevant tests there are permissive.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 FindAllOverlaps exact 12-edge graph | ❌ Missing | existing `FindAllOverlaps_ReturnsAllValidOverlaps` only asserts `Count > 0` (Weak) |
| M2 FindAllOverlaps no self-overlap | ⚠ Weak | existing `FindAllOverlaps_NoSelfOverlaps` checks the predicate but on a 2-read input with no evidence anchor |
| M3 FindOverlap longest suffix-prefix exact | ⚠ Weak | existing `FindOverlap_PerfectOverlap_ReturnsCorrect` checks length but not pos1/pos2; not the evidence string |
| M4 AssembleOLC unambiguous chain → exact single contig | ❌ Missing | existing `AssembleOLC_PerfectOverlappingReads_MergesIntoOne` asserts only `TotalLength >= 15` (Weak) |
| M5 AssembleOLC no-overlap singletons | ⚠ Weak | existing `AssembleOLC_NoOverlaps_ReturnsSingletonContigs` checks count 3 but not contig contents/total length |
| M6 AssembleOLC empty → empty | ✅ Covered | existing `AssembleOLC_EmptyReads_ReturnsEmptyResult` adequate (will be re-expressed in canonical file) |
| S1 identity threshold | ⚠ Weak | existing `FindOverlap_WithMismatches_RespectsIdentityThreshold` ok but uses non-evidence strings; will be rewritten in canonical file |
| S2 minOverlap boundary | ❌ Missing | none |
| S3 below-threshold → no edges | ❌ Missing | none |
| S4 contig length-bound property | ❌ Missing | none |
| S5 cancellable same result | ❌ Missing | none |
| S6 cancellable throws | ❌ Missing | none |
| C1 repeat limitation | ❌ Missing | none |
| C2 case-insensitive overlaps | ❌ Missing | none |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssembler_AssembleOLC_Tests.cs` — all evidence-based OLC tests (M1–M6, S1–S6, C1–C2) for `AssembleOLC`, `FindAllOverlaps`, and the internal `FindOverlap` used by them.
- **Remove:** the OLC-scoped tests in `SequenceAssemblerTests.cs` that this unit supersedes (the `FindOverlap`, `FindAllOverlaps`, and `AssembleOLC` regions), to avoid duplicate/weak coverage. Non-OLC tests in that file (CalculateIdentity, AssembleDeBruijn, MergeContigs, CalculateStats, Scaffold, CalculateCoverage, ComputeConsensus, QualityTrimReads, ErrorCorrectReads) belong to other units and are left untouched.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `SequenceAssembler_AssembleOLC_Tests.cs` | Canonical ASSEMBLY-OLC-001 fixture | 14 |
| `SequenceAssemblerTests.cs` | Other-unit tests (OLC regions removed) | reduced (non-OLC only) |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented exact 12-edge assertion | ✅ Done |
| 2 | M2 | ⚠ Weak | Rewrote on evidence 6-mer input | ✅ Done |
| 3 | M3 | ⚠ Weak | Rewrote with evidence string + pos1/pos2 | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented exact single-contig assertion | ✅ Done |
| 5 | M5 | ⚠ Weak | Rewrote with contig contents + total length | ✅ Done |
| 6 | M6 | ✅ Covered | Re-expressed in canonical file | ✅ Done |
| 7 | S1 | ⚠ Weak | Rewrote in canonical file | ✅ Done |
| 8 | S2 | ❌ Missing | Implemented boundary test | ✅ Done |
| 9 | S3 | ❌ Missing | Implemented below-threshold test | ✅ Done |
| 10 | S4 | ❌ Missing | Implemented property test (INV-4) | ✅ Done |
| 11 | S5 | ❌ Missing | Implemented cancellable-equality smoke | ✅ Done |
| 12 | S6 | ❌ Missing | Implemented cancellation-throws smoke | ✅ Done |
| 13 | C1 | ❌ Missing | Implemented repeat-limitation property | ✅ Done |
| 14 | C2 | ❌ Missing | Implemented case-insensitive test | ✅ Done |

**Total items:** 14
**✅ Done:** 14 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | exact 12-edge overlap graph asserted |
| M2 | ✅ Covered | no self-overlap on evidence input |
| M3 | ✅ Covered | longest suffix-prefix length + positions |
| M4 | ✅ Covered | exact single contig `AAAAACCCCCGGGGGTTTTT` |
| M5 | ✅ Covered | 3 singleton contigs + total length 30 |
| M6 | ✅ Covered | empty → empty |
| S1 | ✅ Covered | identity threshold 0.85 vs 0.95 |
| S2 | ✅ Covered | minOverlap boundary accept/reject |
| S3 | ✅ Covered | below-threshold → no edges |
| S4 | ✅ Covered | contig-length bounds property |
| S5 | ✅ Covered | cancellable overload equality |
| S6 | ✅ Covered | cancellable throws on cancelled token |
| C1 | ✅ Covered | repeat limitation lower-bound property |
| C2 | ✅ Covered | case-insensitive overlaps |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Canonical numeric cases use exact-match reads (identity 1.0); approximate-overlap path is exercised separately via the identity threshold | M1, M3, M4, S1 |
| 2 | Empty read set → empty `AssemblyResult` (no source specifies; trivial identity) | M6 |

---

## 6a. 2026-09 review additions

| ID | Test | Expected (reference: Langmead greedy_scs / edge-GREEDY + dumb_consensus) |
|---|---|---|
| R1 | AssembleOLC_GtacgtacgatSixMers_GreedyRejectsCycle_ReconstructsGenome | `GTACGTACGAT` |
| R2 | AssembleOLC_TakenHead_TailUsesNextBestSuccessor | `TTTTCATGCAAAAA`, `GGGGGATGCACCCCCC` |
| R3 | AssembleOLC_DuplicateReads_AssembleIntoOneContig | `AAAAACCCCCGGGGG` |
| R4 | AssembleOLC_ContainedRead_DoesNotProduceExtraContig | `AAAAACCCCCGGGGGTTTTT` |
| R5 | AssembleOLC_MismatchInOverlap_ResolvedByMajorityVote | `ACGTTGCAACGGATT` |
| R6 | AssembleOLC_TwoReadTieInOverlap_EmitsAmbiguitySymbol | `ACGTTGCNACGGAT` |
| R7 | OverlapThresholds_OutOfRange_Throw (5 cases) | `ArgumentOutOfRangeException` |
| R8 | AssembleOLC_NoParameters_UsesDocumentedDefaults | defaults 20/0.9/31/100; 10-base overlap not merged |

Fuzz oracle `AssertWellFormed` (AssemblyOlcFuzzTests) now admits upper-cased read residues and
`N` (consensus output), per the majority-vote consensus.

## 7. Open Questions / Decisions

1. The GREEDY layout (`BuildContigsFromOverlaps`, 2026-09: degree + no-cycle constraints, contained reads removed, majority-vote consensus) is a heuristic; exact OLC layout is NP-complete (Source 1). Tests assert the **unambiguous-chain** contract (M4, INV-4) and the documented repeat limitation (C1) rather than exact reconstruction of repeat-containing genomes — consistent with the sources. No correctness-affecting constants exist in the OLC path (no scoring tables/penalties), so no values require source-backing beyond the threshold parameters, which are caller-supplied.

## R1-WP17 additions (2026-12)

Strand model (`SequenceAssembler_AssembleOLC_Tests`): `AssembleOLC_Default_IsSingleStrand_OppositeStrandReadsDoNotJoin`,
`AssembleOLC_ReverseComplementOption_JoinsOppositeStrandReads`, `_ReadOrientationDoesNotMatter`,
`_ContainedReadOnOppositeStrandIsPlaced`, `_SingleReadAndPalindrome_AreNotSelfJoined`, `_MismatchResolvedByMajorityOnReverseStrand`,
`_MatchesGreedyScsOracle` (5 oracle cases, `tools/review/oracles/B10/ASSEMBLY-OLC-001-strand.py`),
`_RandomTilingsOfBothStrands_ReconstructGenome` (300 trials); MCP `AssembleOlc_IncludeReverseComplement_JoinsOppositeStrandReads_DefaultIsSingleStrand`.
Seed prefilter (`SequenceAssembler_FindAllOverlaps_SeedFilter_Tests`): `FindAllOverlaps_SeedPrefilter_IdenticalToBruteForce_5000RandomReadSets`,
`_ZeroIdentityFallsBackToBruteForce`, `_CancellationStillObserved`, `_IsFasterThanBruteForce_N2000` (generous 3x ratio, numbers in Evidence).

## R1-WP18 additions (2026-12-04): gapped overlaps (A1-2)

`OverlapAlignment` (new file, Gotoh overlap alignment), `FindOverlapGapped`, `FindAllOverlapsGapped`, `GappedOverlap`, `AssembleOLC(reads, parameters, includeReverseComplement, allowIndels, scoring)`; MCP `find_overlap_gapped`, `find_all_overlaps_gapped`, `assemble_olc.allowIndels`. Algorithm: Overlap_Layout_Consensus.md §4.2.1; Evidence R1-WP18.
Tests (`SequenceAssembler_GappedOverlap_Tests`, 38 incl. the above): `SuffixPrefix_Abyss_MatchesAbyssPortAndBiopython` (2), `SuffixPrefix_TerminalGapMove_AbyssScore94_VersusBiopythonStrict85`, `AreCompatible_FollowsAbyssIsMatch` (5), `FindOverlapGapped_JoinsReadsAcrossADeletion_WhereHammingFails`, `_ThresholdsApply`, `_InvalidArguments_Throw`, `FindAllOverlapsGapped_EqualsPairwiseScan_InOrder`, `_Cancellation_Throws`, `AssembleOLC_Gapped_JoinsReadsWithIndels_DefaultStaysUngapped`, `_IndelsOutvotedByCoverage`, `_OppositeStrandReadWithDeletion`, `_RandomTilingsWithIndels_ReconstructGenomeWithinEditDistance` (40 trials); MCP `GappedOverlapTests` (6).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP `GappedOverlapTests`: `GappedOverlap_ScoringOptions_AreAppliedAndDefaultsAreAbyss`, `AssembleOlc_ScoringOptions_RequireAllowIndels_AndKeepTheDefaultAssembly`. Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`AssemblyCombinatorialTests`** (`Combinatorial/AssemblyCombinatorialTests.cs`, 19 test methods): `ComputeConsensus_ReadsThresholdErrorGrid_MatchesColumnMajorityRule`, `ComputeConsensus_ThresholdAxis_GatesMinorityVariantColumn`, `ComputeConsensus_TieAndGaps_EmitAmbiguousAndIgnoreGaps`, `ComputeConsensus_EmptyReads_IsEmpty`, `ErrorCorrectReads_KCoverageErrorGrid_PreservesStructureAndTrustedBases`, `ErrorCorrectReads_SingleErrorAmongCleanReads_IsCorrected`, `AssembleDeBruijn_KCoverageErrorGrid_PreservesKmersAndConsistentStats`, `AssembleDeBruijn_CleanReads_ReconstructSingleFullLengthContig`, `MergeContigs_ContigCountOverlapGrid_MatchesFoldRule`, `MergeContigs_OverlapValidity_ChopsOrConcatenates`, `AssembleOLC_ReadsOverlapErrorGrid_ConsistentStatistics`, `AssembleOLC_OverlapAboveReadLength_EachReadIsOwnContig`, `AssembleOLC_CleanOverlappingReads_ContigIsSuperstring`, `Scaffold_ContigsLinksGapGrid_MatchesChainRule`, `Scaffold_GapSizeAxis_KnownVsUnknown`, `Scaffold_NoLinks_EachContigOwnScaffold`, `QualityTrimReads_CutoffMinLengthReadLenGrid_MatchesUniformQualityRule`, `QualityTrimReads_LowQualityEnds_TrimmedToCore`, `QualityTrimReads_CutoffBelowOne_DisablesTrimming`

**`AssemblyOlcFuzzTests`** (`Fuzzing/AssemblyOlcFuzzTests.cs`, 17 test methods): `AssembleOLC_DocWorkedExample_UnambiguousChain_SingleSuperstringContig`, `AssembleOLC_NoSufficientOverlap_ReadsStaySeparate`, `AssembleOLC_TiledGenome_ReconstructsSourceAsSuperstring`, `AssembleOLC_MinOverlapExceedsEveryReadLength_EachReadOwnContig_NoCrash`, `AssembleOLC_MinOverlapAboveLength_IdenticalReadsStillNotMerged`, `AssembleOLC_MinOverlapIntMaxValue_EdgelessNoOverflow`, `AssembleOLC_RandomReadsBelowMinOverlap_AlwaysSingletons_NeverThrows`, `AssembleOLC_SingleRead_OneContigEqualToRead`, `AssembleOLC_SingleRepetitiveRead_NoSelfOverlap`, `AssembleOLC_SingleRandomRead_AlwaysReturnsItself`, `AssembleOLC_PairwiseDisjointReads_NoFalseMerge`, `AssembleOLC_OverlapOneBelowThreshold_NotMerged`, `AssembleOLC_RandomReadsHighThreshold_NoFalseMerge_NeverHangs`, `AssembleOLC_NullOrEmptyReads_EmptyResultNoThrow`, `AssembleOLC_EmptyStringReads_NoCrash`, `AssembleOLC_RepeatedRuns_DeterministicContigSet`, `AssembleOLC_BroadFuzz_NeverThrows_WellFormed`

**`SequenceAssembler_AssembleOLC_Tests`** (`Unit/Alignment/SequenceAssembler_AssembleOLC_Tests.cs`, 32 test methods): `FindAllOverlaps_GtacgtacgatSixMers_ReturnsExactTwelveEdgeGraph`, `FindAllOverlaps_SixMers_ContainsNoSelfOverlap`, `FindAllOverlaps_OverlapBelowThreshold_ReturnsNoEdges`, `FindAllOverlaps_LowercaseReads_SameEdgesAsUppercase`, `FindAllOverlaps_CancellableOverload_SameResultAsBasic`, `FindAllOverlaps_CancellableOverload_AlreadyCancelled_Throws`, `FindOverlap_LongestSuffixPrefix_ReturnsLengthAndPositions`, `FindOverlap_OneMismatchInEight_RespectsIdentityThreshold`, `FindOverlap_MinOverlapBoundary_AcceptsAtThresholdRejectsBelow`, `AssembleOLC_UnambiguousChain_ProducesSingleSuperstringContig`, `AssembleOLC_NoOverlaps_ReturnsSingletonContigs`, `AssembleOLC_MinContigLength_DiscardsShortContigs`, `AssembleOLC_EmptyReads_ReturnsEmptyResult`, `AssembleOLC_NullReads_ReturnsEmptyResult`, `AssembleOLC_UnambiguousChain_ContigLengthWithinBounds`, `AssembleOLC_RepeatContainingReads_DoesNotCollapseBelowLongestRead`, `AssembleOLC_GtacgtacgatSixMers_GreedyRejectsCycle_ReconstructsGenome`, `AssembleOLC_TakenHead_TailUsesNextBestSuccessor`, `AssembleOLC_DuplicateReads_AssembleIntoOneContig`, `AssembleOLC_ContainedRead_DoesNotProduceExtraContig`, `AssembleOLC_MismatchInOverlap_ResolvedByMajorityVote`, `AssembleOLC_TwoReadTieInOverlap_EmitsAmbiguitySymbol`, `OverlapThresholds_OutOfRange_Throw`, `AssembleOLC_NoParameters_UsesDocumentedDefaults`, `AssembleOLC_Default_IsSingleStrand_OppositeStrandReadsDoNotJoin`, `AssembleOLC_ReverseComplementOption_JoinsOppositeStrandReads`, `AssembleOLC_ReverseComplementOption_ReadOrientationDoesNotMatter`, `AssembleOLC_ReverseComplementOption_ContainedReadOnOppositeStrandIsPlaced`, `AssembleOLC_ReverseComplementOption_SingleReadAndPalindrome_AreNotSelfJoined`, `AssembleOLC_ReverseComplementOption_MismatchResolvedByMajorityOnReverseStrand`, `AssembleOLC_ReverseComplementOption_MatchesGreedyScsOracle`, `AssembleOLC_ReverseComplementOption_RandomTilingsOfBothStrands_ReconstructGenome`

**`SequenceAssembler_FindAllOverlaps_SeedFilter_Tests`** (`Unit/Alignment/SequenceAssembler_FindAllOverlaps_SeedFilter_Tests.cs`, 4 test methods): `FindAllOverlaps_SeedPrefilter_IdenticalToBruteForce_5000RandomReadSets`, `FindAllOverlaps_SeedPrefilter_ZeroIdentityFallsBackToBruteForce`, `FindAllOverlaps_SeedPrefilter_CancellationStillObserved`, `FindAllOverlaps_SeedPrefilter_IsFasterThanBruteForce_N2000`

## R3-WP4b addendum (A20-15d, F382): EMBOSS matrices in MergeSequences
`EmbossSubstitutionMatrices` (EDNAFULL, EDNAMAT, EDNASIMPLE, `Parse`), `MergeSequences(..., matrix)`, MCP `merge_sequences.matrix`. Tests (SequenceAssembler_EmbossMatrices_Tests): `Get_EveryCell_EqualsTheEmbossDataFile` (3 matrices, all 256+289+289 cells, upper/lower case, test-side parse of the data files), `Get_ForeignSymbol_ScoresTheMatrixMinimum_AndNamesAreCaseInsensitive`, `Parse_ReadsEmbossText_AndRejectsMalformedMatrices`, `AllEndsFreeScore_EqualsTheIndependentDp` (90 rows of `emboss_matrices_oracle.py`), `MergeSequences_ExactOverlap_IsMatrixIndependent`, `MergeSequences_DefaultMatrixIsEdnaFull_AndInvalidCombinationsThrow`.


## R3-WP5 addendum (2026-12-04): generalized suffix array (F421)

Class `SequenceAssembler_OverlapIndex_Tests` (Unit/Alignment): `FindAllOverlaps_ExactIdentity_EqualsAllPairsScan_On2500RandomReadSets`, `RemoveContainedReads_ExactIdentity_EqualsFindContainerScan_On2500RandomReadSets_BothStrandModels`, `FindAllOverlaps_ExactIdentity_HandCheckedExample_LongestSuffixPrefixPerPair`, `FindAllOverlaps_ExactIdentity_ReadContainedAsSuffix_IsReportedWithItsFullLength_AndCaseIsFolded`, `ExactPath_ScalesNearLinearly_AndAgreesWithTheScanOnAGenomeSample`.


## R3-WP9 addendum (2026-12-04): approximate containment on the suffix array (F440)

Class `SequenceAssembler_ApproximateContainment_Tests` (Unit/Alignment): `RemoveContainedReads_ApproximateIdentity_EqualsFindContainerScan_On2400RandomReadSets_BothStrandModels` (identities 0.8/0.9/0.95), `FindContainersApproximate_Directly_EqualsFindContainerScan_On1200RandomReadSets_MoreIdentities`, `MaxAllowedMismatches_IsTheLargestHWithIdentityAtLeastMinIdentity`, `ApproximateContainment_HandCheckedExample_SubstitutionWindowAndReverseStrand`, `DefaultIdentity_4000Reads_SeedFilterVersusWindowScan_Speed`.

## R3-WP10 addendum (2026-12-05): approximate-identity overlaps on the suffix array (F450)

Class `SequenceAssembler_ApproximateOverlap_Tests` (Unit/Alignment): `FindAllOverlaps_ApproximateIdentity_EqualsReferencePaths_On2700RandomReadSets` (identities 0.8/0.9/0.95, minOverlap 5-40; equal to the old global-seed prefilter and to the all-pairs scan), `FindAllOverlaps_BothStrandModels_ReverseComplementReadsAdded_EqualsReferencePaths` (200 sets x {reads, reads + reverse complements}), `FindAllOverlaps_PublicApi_ApproximateOverlap_FindsKnownEdgeWithMismatch`, `FindAllOverlaps_Approximate_4400Reads_Speed`.

## R4-WP2 addendum (2026-12-05): flipped defaults (F480-F483)

- F480 `FindRepetitiveRegions` default thresholds = `WindowMaskerOptions.NcbiDefaults`: `FindRepetitiveRegions_DefaultThresholds_AreWindowMaskerPercentileSet` (Unit/Chromosome `GenomeAssemblyAnalyzer_RepeatAnalysis_Tests`), MCP `FindRepetitiveRegions_DefaultThresholds_AreWindowMaskerPercentileSet`; `FindRepetitiveRegions_DefaultWindow_IsUnitSpanPlus4` now passes `minCopies: 3` explicitly.
- F481 `ExtractContigs` default `minContigLength` 500 (QUAST `--min-contig`): `ExtractContigs_DefaultMinContigLength_IsQuastMinContig500`; MCP `ExtractContigs_DefaultMinContigLength_IsQuast500`.
- F482 per-assembler `AssemblyParameters` defaults: class `SequenceAssembler_ReferenceDefaults_Tests` (`ResolveOlc_KeepsDocumentedConveniences_AndExplicitValuesWin`, `ResolveStringGraph_IsSgaOverlapDefaults_45_Exact_NoContigFilter`, `ResolveDeBruijn_MinContigLength_IsVelvetTwoKMinusOne` x3, `AssembleDeBruijn_DefaultMinContigLength_FollowsK`, `AssembleStringGraph_Defaults_AreSgaOverlap45Exact_NoContigFilter`, `AssembleOlc_Defaults_Unchanged_NoReferenceValueExists`, `AssembleDeBruijnMultiK_DefaultMinContigLength_IsIdba200`); MCP `AssemblyReferenceDefaultsTests`; `AssembleOLC_NoParameters_UsesDocumentedDefaults` and `AssembleDeBruijn_NullParameters_UseDocumentedDefaults` updated.
- F483 MCP QUAST thresholds: `QuastThresholdForwardingTests` (`UnalignedPartSize_Forwarded_AndDefaultIs500`, `UnalignedMisassemblyThreshold_Forwarded_AndDefaultIsHalf`, `NsBreakThreshold_Forwarded_AndDefaultIs10`).
Evidence: see each unit's Evidence file (R4-WP2 addendum).

## R4-WP11b addendum (A21-42, F592): opt-in OLC tip pruning
- `SequenceAssembler_OlcTipPruning_Tests`: `AssembleOLC_PruneTips_MatchesPythonOracle_160Cases` (oracle `olc_tip_oracle.py`; pruned contigs + assembled reads, default run = unpruned oracle), `AssembleOLC_PruneTips_OffByDefault_NoPruningOfShortDeadEnds`, `AssembleOLC_PruneTips_InvalidLength_Throws`, `AssembleOLC_PruneTips_DefaultsAreSgaValues` (300 / 10), `AssembleOLC_PruneTips_EmptyAndSingleRead`.
- Fuzz: `AssemblyR4Wp11bFuzzTests.AssembleOlcPruneTips_RandomReads_NeverThrows_Deterministic_AssembledReadsNotAboveInput` (400 random read sets, both strand models).
- MCP: `assemble_olc` options `pruneTips`, `minTipLength`, `tipRounds` (`AlignmentToolsTests` / assemble_olc tip tests, see the MCP test list).
Evidence: `docs/Evidence/ASSEMBLY-OLC-001-Evidence.md` (R4-WP11b).

## F6106 - `sga overlap -f`

| ID | Test | Expected |
|----|------|----------|
| F6106 | `SequenceAssembler_AssemblerOptions_F6104_Tests.SgaOverlapAsqg_TargetFile_EqualsRealSgaOverlap` (39 rows) | ASQG of `sga overlap -f`; abort rows throw |
| F6106 | `...SgaOverlapAsqg_EmptyTargetFile_Throws` | `sga index` cannot index an empty file |
| F6106 MCP | `AssemblyOptionsF6104ToolsTests.Binding_SgaOverlapTargetReads_ReachesTheCore` | `sga_overlap_asqg` `targetReads`; bad reads / ids without reads throw |

## P41: containment chains

- Contained reads are placed iteratively (chains as long as the read set; OLC layout and string graph).
