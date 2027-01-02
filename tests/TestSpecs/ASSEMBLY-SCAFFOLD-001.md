# Test Specification: ASSEMBLY-SCAFFOLD-001

**Test Unit ID:** ASSEMBLY-SCAFFOLD-001
**Area:** Assembly
**Algorithm:** Scaffolding (joining ordered contigs into scaffolds with N-gaps)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-25 (B10 review)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Jackman et al. (2017). ABySS 2.0. *Genome Research* 27:768–777 (scaffold construction text) | 1 | https://genome.cshlp.org/content/27/5/768 (text via http://sjackman.ca/abyss-scaffold-paper/) | 2026-06-13 |
| 2 | NCBI AGP Specification v2.1 | 2 | https://www.ncbi.nlm.nih.gov/assembly/agp/AGP_Specification/ | 2026-06-13 |
| 3 | Sahlin et al. (2012). Improved gap size estimation. *Bioinformatics* 28(17):2215–2222 | 1 | https://academic.oup.com/bioinformatics/article/28/17/2215/246308 | 2026-06-13 |
| 4 | Pop, Kosack & Salzberg (2004). Hierarchical Scaffolding With Bambus. *Genome Research* 14(1):149–159 | 4→primary | https://en.wikipedia.org/wiki/Scaffolding_(bioinformatics) | 2026-06-13 |
| 5 | Huson, Reinert & Myers (2002). The greedy path-merging algorithm for contig scaffolding. *J. ACM* 49(5):603–615 | 1 | https://publications.mpi-cbg.de/Huson_2002_6349.pdf | 2026-11-25 |
| 6 | ABySS `MergePaths/MergeContigs.cpp` (overlap merge for negative distances) | 1 (reference code) | https://github.com/bcgsc/abyss | 2026-11-25 |
| 7 | SSPACE-Basic (Boetzer et al. 2011) `SSPACE_Basic.pl`, `PairingAndScaffolding.pl` | 1 (reference code) | https://github.com/nsoranzo/sspace_basic | 2026-11-25 |

### 1.2 Key Evidence Points

1. Scaffold = ordered contigs along a path concatenated, "interspersed with gaps represented by a run of the character N, whose length corresponds to the estimate of the distance between those two contigs." — Jackman et al. (2017)
2. The number of `N` between two contigs equals the estimated distance. — Jackman et al. (2017)
3. Gap lengths must be positive; "Negative gaps and gap lines with zero length are not valid." — NCBI AGP Spec v2.1
4. For negative / unknown gaps, "use ... 100 as the gap size, since 100 is the GenBank/EMBL/DDBJ standard for gaps of unknown size." — NCBI AGP Spec v2.1
5. A negative estimate indicates contigs should overlap (frequently one k-mer length for de Bruijn assemblers). — Jackman et al. (2017); Sahlin et al. (2012)
6. Scaffolding orders/orients contigs into a path of distinct contigs (greedy linkage). — Pop et al. (2004) / Bambus
7. Greedy path merging: mate-edges in descending weight; an edge is selected only if its end nodes lie on different selected paths and every node keeps ≤ 2 selected edges (contig edge + one link). — Huson et al. (2002) Alg. 5.1
8. A negative distance whose −d bases agree (case-insensitive, N wildcard) is merged; otherwise ABySS emits a gap. — ABySS MergeContigs; Jackman et al. (2017)

### 1.3 Documented Corner Cases

- Zero-length gap line is invalid (AGP) → a zero estimate maps to the unknown-gap default, not "0 N".
- Negative estimate = overlap (AGP/Jackman/Sahlin) → collapsed when the −d bases agree; else unknown-gap default (100 N).
- Link into a lower-index contig, branching ends, cycles, reverse-strand links (Huson et al. 2002).

### 1.4 Known Failure Modes / Pitfalls

1. Emitting `Math.Max(1, gapSize)` for non-positive estimates (1 N) is non-conforming — the GenBank/EMBL/DDBJ unknown-gap standard is 100 N. — NCBI AGP Spec v2.1
2. Placing a contig into more than one scaffold breaks the path model. — Pop et al. (2004) / Jackman et al. (2017)

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `Scaffold(IReadOnlyList<string> contigs, IReadOnlyList<(int,int,int)> links, char gapCharacter='N')` | SequenceAssembler | Delegate | forward links, weight 1 |
| `Scaffold(IReadOnlyList<string> contigs, IReadOnlyList<ScaffoldLink> links, char gapCharacter='N')` | SequenceAssembler | Canonical | oriented, weighted links; deep evidence-based testing |
| MCP `scaffold_contigs` | AlignmentTools | Wrapper | delegates |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Between two linked contigs the scaffold contains a contiguous run of exactly `gapSize` gap characters when `gapSize > 0` | Yes | Jackman et al. (2017) — run length = distance estimate |
| INV-2 | `gapSize = 0`, or a negative estimate whose overlap does not agree, emits exactly 100 gap characters; an agreeing overlap is collapsed | Yes | NCBI AGP Spec v2.1; ABySS MergeContigs |
| INV-3 | Scaffold length for a path = Σ(contig lengths) + Σ(emitted gap lengths) − Σ(collapsed overlaps) | Yes | Jackman et al. (2017) — concatenation + gaps |
| INV-4 | Each contig appears in exactly one scaffold (no contig used twice) | Yes | Pop et al. (2004) path-of-distinct-contigs model |
| INV-5 | The original contig substrings (reverse-complemented for `-`) are preserved verbatim and in path order | Yes | Jackman et al. (2017) — "sequences ... are concatenated" |
| INV-6 | ≤ 1 selected link per contig end; no cycle; links considered in descending weight, ties by input order | Yes | Huson et al. (2002) Alg. 5.1 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Chain two links positive gaps | `["ACGT","TTGG","CCAA"]`, links `[(0,1,3),(1,2,2)]` | `"ACGTNNNTTGGNNCCAA"`, count 1 | Jackman et al. (2017) |
| M2 | Exact gap count | `["AA","TT"]`, link `(0,1,5)` | `"AANNNNNTT"`, gap run length 5 | Jackman et al. (2017) (INV-1) |
| M3 | Negative gap → 100 N | `["AAAA","TTTT"]`, link `(0,1,-5)` | `"AAAA"+"N"×100+"TTTT"`, length 108 | NCBI AGP Spec v2.1 (INV-2) |
| M4 | Zero gap → 100 N | `["AAAA","TTTT"]`, link `(0,1,0)` | gap run length 100 | NCBI AGP Spec v2.1 (zero invalid → unknown default) |
| M5 | Custom gap character | `["AA","TT"]`, link `(0,1,2)`, gapChar `'X'` | `"AAXXTT"` | Jackman et al. (2017) — "run of the character" parameterized |
| M6 | No links → one scaffold per contig | `["AAA","CCC"]`, links `[]` | `["AAA","CCC"]`, count 2 | Pop et al. (2004) length-1 paths |
| M7 | Length invariant | `["ACGT","TTGG","CCAA"]`, links `[(0,1,3),(1,2,2)]` | length = 12 + 5 = 17 | Jackman et al. (2017) (INV-3) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Contig not reused | `["AA","TT"]`, links `[(0,1,1),(1,0,1)]` | one scaffold `"AANTT"`, count 1 (index 0 already used) | INV-4 |
| S2 | Out-of-range link rejected (A5-6) | `["AA","TT"]`, link `(0,5,2)` | `ArgumentOutOfRangeException` | silent drop hid caller bugs |
| S3 | Self link rejected (A5-6) | `["AA","TT"]`, link `(0,0,2)` | `ArgumentException` | contig2==contig1 invalid |
| S4 | Null contigs throws | `Scaffold(null, links)` | `ArgumentNullException` | sibling convention |
| S5 | Null links throws | `Scaffold(contigs, null)` | `ArgumentNullException` | sibling convention |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Empty contigs | `Scaffold([], links)` | empty result | trivial identity |

### 4.4 B10 review additions (oracle values, Evidence table)

| ID | Test Case | Expected | Evidence |
|----|-----------|----------|----------|
| R1 | `AA,TT`, `(1,0,2)` | `TTNNAA` | Huson Alg. 5.1 (F16) |
| R2 | `AA,CC,GG`, `(2,0,1),(0,1,1)` | `GGNAANCC` | F16 |
| R3 | `AA,CC,GG`, `(1,0,1),(1,2,1)` | `CCNAA`, `GG` | ≤ 1 link per end |
| R4 | weights 1 vs 5 | heavier link wins | descending weight |
| R5 | cycle `2→0→1→2` | `GGNAANCC` | P1 ≠ P2 |
| R6 | orientation `+-`, `-+`, `--` | `AACGNNNGCAA`, `GCAANNNAACG`, `TTGCNNNAACG` | F17 |
| R7 | oriented chain / inconsistent orientation | `ACCANNAACCNNNNCATG`; `ACCANNAACC`,`CATG` | F17 |
| R8 | overlap agrees / with N / on RC / then gap | `ACGTACGGA` ×2, `GGATCCAAA`, `AAACGTTTNNNGGGG` | F18 |
| R9 | overlap disagrees | 100 N | AGP |
| R10 | ordering by lowest index | `AAA`, `GGGNNNNCCC` | documented order |
| R11 | weight 0 | `ArgumentOutOfRangeException` | weight = mate pairs |
| R12 | fuzz: oriented overlapping genome pieces | genome or its RC (1000 trials) | F17/F18 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No prior test file for `SequenceAssembler.Scaffold` exists. Searched `tests/Seqeron/Seqeron.Genomics.Tests/` for `Scaffold` — none found. Sibling: `SequenceAssembler_MergeContigs_Tests.cs`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new unit |
| M2 | ❌ Missing | new unit |
| M3 | ❌ Missing | new unit |
| M4 | ❌ Missing | new unit |
| M5 | ❌ Missing | new unit |
| M6 | ❌ Missing | new unit |
| M7 | ❌ Missing | new unit |
| S1 | ❌ Missing | new unit |
| S2 | ❌ Missing | new unit |
| S3 | ❌ Missing | new unit |
| S4 | ❌ Missing | new unit |
| S5 | ❌ Missing | new unit |
| C1 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssembler_Scaffold_Tests.cs` — all cases above.
- **Remove:** (none — no prior tests existed)

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `SequenceAssembler_Scaffold_Tests.cs` | Canonical | 13 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented | ✅ Done |
| 8 | S1 | ❌ Missing | Implemented | ✅ Done |
| 9 | S2 | ❌ Missing | Implemented | ✅ Done |
| 10 | S3 | ❌ Missing | Implemented | ✅ Done |
| 11 | S4 | ❌ Missing | Implemented | ✅ Done |
| 12 | S5 | ❌ Missing | Implemented | ✅ Done |
| 13 | C1 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 13
**✅ Done:** 13 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `Scaffold_TwoPositiveGapLinks_ChainsWithExactNRuns` |
| M2 | ✅ Covered | `Scaffold_PositiveGap_EmitsExactlyThatManyGapChars` |
| M3 | ✅ Covered | `Scaffold_NegativeGap_EmitsHundredGapChars` |
| M4 | ✅ Covered | `Scaffold_ZeroGap_EmitsHundredGapChars` |
| M5 | ✅ Covered | `Scaffold_CustomGapCharacter_UsesItVerbatim` |
| M6 | ✅ Covered | `Scaffold_NoLinks_OneScaffoldPerContig` |
| M7 | ✅ Covered | `Scaffold_FollowedPath_LengthEqualsContigsPlusGaps` |
| S1 | ✅ Covered | `Scaffold_LinkToAlreadyPlacedContig_ContigNotReused` |
| S2 | ✅ Covered | `Scaffold_OutOfRangeLink_Throws` |
| S3 | ✅ Covered | `Scaffold_SelfLink_Throws` |
| S4 | ✅ Covered | `Scaffold_NullContigs_ThrowsArgumentNullException` |
| S5 | ✅ Covered | `Scaffold_NullLinks_ThrowsArgumentNullException` |
| C1 | ✅ Covered | `Scaffold_EmptyContigs_ReturnsEmpty` |

---

## 6. Assumption Register

**Total assumptions:** 1

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | A zero estimate, or a negative estimate whose overlap is not confirmed, uses the AGP unknown-gap length (100 N); ABySS/SSPACE would emit a single `n` (AGP chosen as the submission format) | M3, M4, INV-2 |

---

## 7. Open Questions / Decisions

1. Decision: `Scaffold` consumes a supplied gap estimate; the distance estimators are separate public methods since R1-WP11 (`EstimateGapSize` = GapEst ML, Sahlin et al. 2012; `MateEdgeLength`/`BundleMateEdges` = Huson et al. 2002 §2.1-2.2).
2. Decision (B10, superseded by the R1-WP15 addendum): interleaving merge and happy/unhappy test with per-link σ (`ScaffoldLink.StdDev`) are implemented; without σ such links stay conflicts. Bundling (Huson §2.2: `BundleMateEdges`, R1-WP11 addendum), the SSPACE link-ratio filter (`BuildScaffoldLinks`, R1-WP16 addendum) and the ABySS gapped-overlap fallback (`Scaffold(…, alignOverlaps)`, R1-WP18 addendum) are all implemented (see Scaffolding.md §5.6, §5.7, §5.9).

## R1-WP1 addendum (2026-11-25): ASCII fold / span k-mers (A15-7)

`SequenceAssembler` private `char.ToUpperInvariant` folds -> `SequenceCase.ToUpperAscii`; `BuildDeBruijnGraph` / `SpellStrandPairsOnce` use `KmerEnumerator` + span dictionary lookups; `ReverseComplement` checks the `TryGetReverseComplement` result. New tests in `Unit/Alignment/SequenceAssembler_AsciiFold_Tests.cs`:

| Test | Locks |
|---|---|
| `ComputeConsensus_LongS_IsNotCountedAsAsciiS` | Biopython `dumb_consensus`: S, U+017F, s -> 2/3 < 0.7 -> N; threshold 0.5 -> S |
| `MergeContigs_ResolveConflicts_LongSDiffersFromS_BestQualityDecides` | EMBOSS merger quality windows: "A\u017F"+"ST" -> "AST" |
| `Scaffold_NegativeGap_LongSOverlapDisagrees_WritesUnknownGap` / `..._LowerCaseOverlapAgrees_Collapsed` | ABySS agreement ignoring ASCII case only; AGP unknown gap 100 |
| `BuildDeBruijnGraph_NonAsciiLetter_KeptVerbatim_SharedPrefixNodeAccumulates` | node/edge multimap unchanged by the span path |
| `AssembleDeBruijn_BothStrands_NonAsciiLetter_IsReadAsA_StrandPairEmittedOnce` | strand-pair emission unchanged |

## R1-WP4 addendum (2026-11-25): `unknownGapLength` (A5-4a)

Both `Scaffold` overloads (and MCP `scaffold_contigs`) take `unknownGapLength` (default 100 = `SequenceAssembler.DefaultUnknownGapLength`, AGP v2.1; 1 = the single `n` of ABySS/SSPACE; < 1 throws). Oracle: `scaffold_oracle.py` with `UNKNOWN` = 1/7/100, 750 random cases x 7 seeds identical (`wp4_oracle.py`). Tests: `Scaffold_UnknownGapLength_SetsTheZeroAndUnresolvedNegativeGaps` (1, 7, 100), `Scaffold_UnknownGapLength_DoesNotChangePositiveOrCollapsedGaps`, `Scaffold_UnknownGapLengthBelowOne_Throws`, MCP `ScaffoldContigs_UnknownGapLength_SetsUnknownGapSize`.

## R1-WP11 addendum (2026-12-03): gap-size estimation (A5-5)

Sources/oracle/numbers: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R1-WP11 addendum); oracle `gap_estimator_oracle.py` (3000/3000 vs BESST transcription within 0.1 bp, 2750 in-bracket cases vs scipy quad+brentq within 1e-3). Tests: `Unit/Alignment/SequenceAssembler_GapEstimation_Tests`.

| ID | Test Case | Expected Outcome | Test |
|----|-----------|------------------|------|
| G1 | 9 oracle rows (7 in-bracket, 2 outside GapEst's bracket) | ML gap = BESST value (0.11) and exact root (1e-3) | `EstimateGapSize_MatchesGapEstOracle` |
| G2 | long contigs, hand-derived G, G' (mu 1000, sigma 100, r 100): d 300 | naive 280.04, ML 300.0 | `EstimateGapSize_LongContigs_RecoversTheTruncationCorrectedGap_HandComputed` |
| G3 | contig <= 2 sigma | naive gap, `UsedMaximumLikelihood` false | `EstimateGapSize_ShortContig_FallsBackToTheNaiveGap` |
| G4 | invalid arguments | ArgumentNull / OutOfRange | `EstimateGapSize_InvalidArguments_Throw` |
| G5 | `MateEdgeLength` hand values (150, -660) | Huson §2.1 | `MateEdgeLength_IsInsertMinusTheContigExtensions_HandComputed` |
| G6 | bundling: {100,105,200 (s 10), 98 (s 20, w 2)} -> (102, 6.667, 4), (200, 10, 1); 5-edge case | Huson §2.2 | `BundleMateEdges_CombinesEdgesWithin3Sigma_ByInverseVarianceMean_HandComputed`, `BundleMateEdges_RandomEdges_MatchTheOracle`, `BundleMateEdges_InvalidEdges_Throw` |
| G7 | bundle -> ScaffoldLink -> Scaffold | AAAANNNNCGGG | `MateEdge_ToScaffoldLink_FeedsScaffold` |
| M | MCP `estimate_gap_size`, `bundle_mate_edges`; tool-registration contract lists both | delegation | `Seqeron.Mcp.Alignment.Tests.EstimateGapSizeTests` (3), `ToolRegistrationContractTests` |

## R1-WP15 addendum (2026-12-03): interleaving merge and transitive reduction (A5-1, A5-3)

`ScaffoldLink.StdDev` (default 0 = unknown, behaviour unchanged), `Scaffold(..., transitiveReduction)`, `SequenceAssembler.TransitiveReduceLinks`; MCP `scaffold_contigs` (`stdDev` per link, `transitiveReduction`). Algorithm: Scaffolding.md §5.6. Oracle: `tools/review/oracles/B10/scaffold_zipper_oracle.py` (20000/20000 random cases identical, Evidence addendum).
Tests (`SequenceAssembler_Scaffold_Tests`): `Scaffold_StdDevLink_ZippersContigIntoPathInterior`, `Scaffold_ZeroStdDev_LinkIntoPathInterior_StaysAConflict`, `Scaffold_ZipperWithUnhappyMajority_IsRejected`, `Scaffold_ZipperWithHappyChord_IsAccepted`, `Scaffold_ZipperOfReversedContig_ReverseComplementsIt`, `Scaffold_ZipperWhoseContigsOverlapUnconfirmed_IsRejected`, `Scaffold_ZipperGuideImplyingOverlapLongerThanAContig_IsRejected`, `Scaffold_ZipperWhoseContigsOverlapConfirmed_CollapsesTheOverlap`, `Scaffold_StdDevOnEndToEndLinks_GivesTheSameScaffoldAsWithout`, `Scaffold_InvalidStdDev_Throws` (3), `TransitiveReduceLinks_LongEdgeImpliedByPath_IsRemovedAndWeightsGrow`, `TransitiveReduceLinks_LengthOutsideTolerance_IsKept`, `TransitiveReduceLinks_ToleranceUsesTheLargerSigma`, `Scaffold_TransitiveReductionFlag_RemovesTheImpliedLinkBeforeMerging`; fuzz `Scaffold_RandomSigmaLinks_NeverThrow_Deterministic_WellFormed`; MCP `ScaffoldContigs_StdDevAndTransitiveReduction_DelegateToHusonAlgorithms`.

## R1-WP16 addendum (2026-12-03): SSPACE read-pair links (A5-2)

`SequenceAssembler.BuildScaffoldLinks(contigLengths, placements, insertMean, insertSd, minLinks, maxLinkRatio, orientation, minContigLength, insertSizeError, maximumLikelihoodGaps, reportStdDev)`, `ReadPairPlacement`, `LibraryOrientation`; MCP `build_scaffold_links`. Algorithm: Scaffolding.md section 5.7. Sources/oracle/numbers: Evidence R1-WP16 addendum; oracle `tools/review/oracles/B10/sspace_links_oracle.py` (20 000/20 000 random + genome-simulated cases identical).
Tests (`Unit/Alignment/SequenceAssembler_SspaceLinks_Tests`, 33): `BuildScaffoldLinks_MatchesTheSspaceTranscriptionOracle` (10 oracle rows), `_FivePairs_GiveOneLinkWithTheDistanceAndWeight`, `_GapIsTheMeanDistanceTruncatedTowardZero`, `_NegativeMeanDistance_IsTruncatedTowardZero`, `_MinimumLinks_IsInclusive`, `_DistanceBelowMinusErrorTimesInsert_IsNotCounted`, `_ErrorDefaultsToSdOverInsert`, `_BothMatesForward_ReverseComplementsTheSecondContig`, `_FirstMateReverse_PutsTheSecondContigFirst`, `_RfLibrary_SwapsTheMappedStrandsOfBothMates`, `_PairsOnOneContig_AreNotUsed`, `_ContigsShorterThanZ_AreLeftOut`, `_IdenticalReadPairs_AreCountedOnce`, `_TwoPartnersWithRatioAboveMax_MakeTheEndARepeat_AllLinksRemoved`, `_TwoPartnersWithRatioBelowMax_KeepsTheBestPartnerOnly`, `_PartnerWithHigherLinkDensity_MakesTheEndARepeat`, `_PartnerBelowMinimumLinks_DoesNotMakeARepeat`, `_TwoPartnersLinkedToEachOther_AreChained`, `_Chain_FeedsScaffoldAndKeepsEveryContig`, `_ChainWalksLeftFromTheSeed`, `_ReportStdDev_IsSigmaOverRootLinks`, `_MaximumLikelihoodGaps_UseEstimateGapSizeOnTheMeanDistance`, `_InvalidArguments_Throw`, `_NoPairs_NoLinks`; fuzz `BuildScaffoldLinks_RandomPlacements_NeverThrow_Deterministic_DisjointChains` (1500); MCP `BuildScaffoldLinksTests` (3), `ToolRegistrationContractTests` lists `build_scaffold_links`.

## R1-WP18 addendum (2026-12-04): ABySS gapped-overlap fallback (A5-4b)

`Scaffold(…, alignOverlaps = true, minAlignedOverlap = 20, minAlignedIdentity = 0.9)` (both overloads; `DefaultMinAlignedOverlap`, `DefaultMinAlignedIdentity`); MCP `scaffold_contigs` (`alignOverlaps`, `minAlignedOverlap`, `minAlignedIdentity`). Algorithm: Scaffolding.md §5.9; sources and oracle numbers: `ASSEMBLY-OLC-001-Evidence.md` R1-WP18 (5959/6000 vs the ABySS `mergeContigs` port).
Tests (`SequenceAssembler_GappedOverlap_Tests`): `Scaffold_NegativeGapWithInexactOverlap_UsesGappedAlignmentConsensus` (2 oracle cases: IUPAC `K`; `M` + lower-case gap column), `_FallsBackToUnknownGap_WhenAlignmentDisabledOrWeak` (off / identity 1.0 / minAlignedOverlap 41); MCP `ScaffoldContigs_AlignOverlaps_CollapsesInexactOverlap_AndCanBeDisabled`.

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP `AssemblyHelperToolsTests`: `MateEdgeLength_Binding_IsInsertMinusTheContigExtensions`, `TransitiveReduceLinks_Binding_RemovesImpliedEdge_AndAddsItsWeight`, `TransitiveReduceLinks_Schema_ValidatesCorrectly`. Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`AssemblyScaffoldFuzzTests`** (`Fuzzing/AssemblyScaffoldFuzzTests.cs`, 22 test methods): `Scaffold_DocWorkedExample_ChainsThreeContigsWithNRuns`, `Scaffold_ConsistentLinks_MatchOracleAndGapSizes`, `Scaffold_NoLinks_EachContigIsItsOwnScaffold`, `Scaffold_RandomContigsNoLinks_AlwaysSingletons`, `Scaffold_SingleContigNoLinks_TrivialScaffold`, `Scaffold_SingleContigSelfLink_Throws`, `Scaffold_SingleContigOutOfRangeLinks_Throws`, `Scaffold_SingleEmptyContig_OneEmptyScaffold`, `Scaffold_ConflictingForwardLinks_FirstDeclaredWins`, `Scaffold_ConflictingLinks_Deterministic`, `Scaffold_LinkCycle_TerminatesNoInfiniteLoop`, `Scaffold_LargerCycle_PlacesEachContigOnce`, `Scaffold_ConvergentLinks_TargetPlacedOnce`, `Scaffold_RandomConflictingLinks_NeverHangs_Deterministic_MatchesOracle`, `Scaffold_RandomSigmaLinks_NeverThrow_Deterministic_WellFormed`, `Scaffold_NonPositiveGap_Emits100GapChars`, `Scaffold_PositiveGap_EmitsExactlyThatManyGapChars`, `Scaffold_CustomGapCharacter_UsedForRuns`, `Scaffold_OrientedOverlappingPieces_ReconstructGenomeOrItsReverseComplement`, `BuildScaffoldLinks_RandomPlacements_NeverThrow_Deterministic_DisjointChains`, `Scaffold_EmptyContigs_EmptyResult`, `Scaffold_NullInputs_Throw`

**`SequenceAssembler_GapEstimation_Tests`** (`Unit/Alignment/SequenceAssembler_GapEstimation_Tests.cs`, 9 test methods): `EstimateGapSize_MatchesGapEstOracle`, `EstimateGapSize_LongContigs_RecoversTheTruncationCorrectedGap_HandComputed`, `EstimateGapSize_ShortContig_FallsBackToTheNaiveGap`, `EstimateGapSize_InvalidArguments_Throw`, `MateEdgeLength_IsInsertMinusTheContigExtensions_HandComputed`, `BundleMateEdges_CombinesEdgesWithin3Sigma_ByInverseVarianceMean_HandComputed`, `BundleMateEdges_RandomEdges_MatchTheOracle`, `BundleMateEdges_InvalidEdges_Throw`, `MateEdge_ToScaffoldLink_FeedsScaffold`

**`SequenceAssembler_Scaffold_Tests`** (`Unit/Alignment/SequenceAssembler_Scaffold_Tests.cs`, 45 test methods): `Scaffold_TwoPositiveGapLinks_ChainsWithExactNRuns`, `Scaffold_PositiveGap_EmitsExactlyThatManyGapChars`, `Scaffold_NegativeGap_EmitsHundredGapChars`, `Scaffold_ZeroGap_EmitsHundredGapChars`, `Scaffold_CustomGapCharacter_UsesItVerbatim`, `Scaffold_NoLinks_OneScaffoldPerContig`, `Scaffold_FollowedPath_LengthEqualsContigsPlusGaps`, `Scaffold_LinkToAlreadyPlacedContig_ContigNotReused`, `Scaffold_OutOfRangeLink_Throws`, `Scaffold_SelfLink_Throws`, `Scaffold_NullContigs_ThrowsArgumentNullException`, `Scaffold_NullLinks_ThrowsArgumentNullException`, `Scaffold_SuccessorAlreadyPlaced_SkippedKeepingContigsDistinct`, `Scaffold_MultipleForwardLinks_FollowsFirstDeclared`, `Scaffold_EmptyContigs_ReturnsEmpty`, `Scaffold_LinkIntoLowerIndexContig_IsJoined`, `Scaffold_PredecessorOfFirstContig_StartsTheScaffold`, `Scaffold_SecondSuccessorOfJoinedEnd_IsRejected`, `Scaffold_HeavierLinkWins_RegardlessOfInputOrder`, `Scaffold_CycleClosingLink_IsRejected`, `Scaffold_OrientedLink_ReverseComplementsContigs`, `Scaffold_OrientedChain_FollowsBidirectedPath`, `Scaffold_NegativeGapWithAgreeingOverlap_IsCollapsed`, `Scaffold_NegativeGapWithMismatchedOverlap_EmitsUnknownGap`, `Scaffold_NegativeGapOverlapOnReverseComplement_IsCollapsed`, `Scaffold_OverlapThenGap_Chain`, `Scaffold_ScaffoldsOrderedByLowestContigIndex`, `Scaffold_LinkWeightBelowOne_Throws`, `Scaffold_UnknownGapLength_SetsTheZeroAndUnresolvedNegativeGaps`, `Scaffold_UnknownGapLength_DoesNotChangePositiveOrCollapsedGaps`, `Scaffold_UnknownGapLengthBelowOne_Throws`, `Scaffold_StdDevLink_ZippersContigIntoPathInterior`, `Scaffold_ZeroStdDev_LinkIntoPathInterior_StaysAConflict`, `Scaffold_ZipperWithUnhappyMajority_IsRejected`, `Scaffold_ZipperWithHappyChord_IsAccepted`, `Scaffold_ZipperOfReversedContig_ReverseComplementsIt`, `Scaffold_ZipperWhoseContigsOverlapUnconfirmed_IsRejected`, `Scaffold_ZipperGuideImplyingOverlapLongerThanAContig_IsRejected`, `Scaffold_ZipperWhoseContigsOverlapConfirmed_CollapsesTheOverlap`, `Scaffold_StdDevOnEndToEndLinks_GivesTheSameScaffoldAsWithout`, `Scaffold_InvalidStdDev_Throws`, `TransitiveReduceLinks_LongEdgeImpliedByPath_IsRemovedAndWeightsGrow`, `TransitiveReduceLinks_LengthOutsideTolerance_IsKept`, `TransitiveReduceLinks_ToleranceUsesTheLargerSigma`, `Scaffold_TransitiveReductionFlag_RemovesTheImpliedLinkBeforeMerging`

**`SequenceAssembler_SspaceLinks_Tests`** (`Unit/Alignment/SequenceAssembler_SspaceLinks_Tests.cs`, 24 test methods): `BuildScaffoldLinks_MatchesTheSspaceTranscriptionOracle`, `BuildScaffoldLinks_FivePairs_GiveOneLinkWithTheDistanceAndWeight`, `BuildScaffoldLinks_GapIsTheMeanDistanceTruncatedTowardZero`, `BuildScaffoldLinks_NegativeMeanDistance_IsTruncatedTowardZero`, `BuildScaffoldLinks_MinimumLinks_IsInclusive`, `BuildScaffoldLinks_DistanceBelowMinusErrorTimesInsert_IsNotCounted`, `BuildScaffoldLinks_ErrorDefaultsToSdOverInsert`, `BuildScaffoldLinks_BothMatesForward_ReverseComplementsTheSecondContig`, `BuildScaffoldLinks_FirstMateReverse_PutsTheSecondContigFirst`, `BuildScaffoldLinks_RfLibrary_SwapsTheMappedStrandsOfBothMates`, `BuildScaffoldLinks_PairsOnOneContig_AreNotUsed`, `BuildScaffoldLinks_ContigsShorterThanZ_AreLeftOut`, `BuildScaffoldLinks_IdenticalReadPairs_AreCountedOnce`, `BuildScaffoldLinks_TwoPartnersWithRatioAboveMax_MakeTheEndARepeat_AllLinksRemoved`, `BuildScaffoldLinks_TwoPartnersWithRatioBelowMax_KeepsTheBestPartnerOnly`, `BuildScaffoldLinks_PartnerWithHigherLinkDensity_MakesTheEndARepeat`, `BuildScaffoldLinks_PartnerBelowMinimumLinks_DoesNotMakeARepeat`, `BuildScaffoldLinks_TwoPartnersLinkedToEachOther_AreChained`, `BuildScaffoldLinks_Chain_FeedsScaffoldAndKeepsEveryContig`, `BuildScaffoldLinks_ChainWalksLeftFromTheSeed`, `BuildScaffoldLinks_ReportStdDev_IsSigmaOverRootLinks`, `BuildScaffoldLinks_MaximumLikelihoodGaps_UseEstimateGapSizeOnTheMeanDistance`, `BuildScaffoldLinks_InvalidArguments_Throw`, `BuildScaffoldLinks_NoPairs_NoLinks`

## R1-WP27b addendum (2026-12-04): read pairs to links end to end (A2-6a)

`SequenceAssembler.PlaceReadPairs`, `SequenceAssembler.BuildScaffoldLinksFromPairs`; MCP `build_scaffold_links_from_pairs`. Evidence: R1-WP27b addendum.
Tests (`Unit/Alignment/SequenceAssembler_ReadPairLinks_Tests`): `BuildScaffoldLinksFromPairs_MatchesPlacementAndSspaceOracle` (34 oracle rows), `PlaceReadPairs_FrFragmentAcrossTwoContigs_GivesSspacePlacement`, `PlaceReadPairs_UniqueOnly_DropsRepeatMatesAndSecondBestMates`, `BuildScaffoldLinksFromPairs_FeedsScaffold_AndDuplicateFragmentsCountOnce`, `PlaceReadPairs_Validation`; fuzz `AssemblyReadPairsMultiKFuzzTests.ReadPairLinks_RandomInputs_HoldInvariants`; MCP `ReadPairsMultiKTests.BuildScaffoldLinksFromPairs_Binding_DelegatesToCore`, `BuildScaffoldLinksFromPairs_Validation`.

## R1-WP31 addendum

Read-pair repeat resolution on the de Bruijn graph (Velvet Pebble) is specified in ASSEMBLY-DBG-001 (`ResolveRepeatsWithReadPairs`); the contig-level SSPACE scaffolding of this unit is unchanged. (R4-WP7: the gap jumps of Velvet `-scaffolding` are now modelled, see the R4-WP7b/d addendum.)

## R2-WP4 addendum (2026-12-04): Huson §6 combinatorial constraints (A19-15, F291)

`SequenceAssembler.Scaffold(..., combinatorialConstraints: true)` (opt-in); MCP `scaffold_contigs` option `combinatorialConstraints`. Evidence: R2-WP4 addendum.
Tests (`Unit/Alignment/SequenceAssembler_ScaffoldConstraints_Tests`): `CombinatorialConstraints_MatchIndependentOracle_400Cases` (400 random link graphs, 61 change the result), `WithoutTheOption_PlacementIsTheExactGuideDistance_MatchesOracleBaseline`, `DirectConstraint_MovesActiveContigToTheSideTheMateEdgeSays`, `NoConstraintLinks_NoBehaviourChange`.

## R2-WP7 addendum (2026-12-04): BESST stddev_given_d, insert-size estimator, ABySS chomp-`n` retry (A19-16, F320-F322)

`SequenceAssembler.GapObservationStdDev`, `GapEstimate.StdDevGivenGap`, `SequenceAssembler.EstimateInsertSize` (`InsertSizeEstimate`), `Scaffold(..., chompTrailingN: true)`;
MCP `estimate_insert_size` (new), `estimate_gap_size.stdDevGivenGap`, `scaffold_contigs.chompTrailingN`. Evidence: R2-WP7 addendum.
Tests (`Unit/Alignment/SequenceAssembler_BesstEstimators_Tests`, 7): `GapObservationStdDev_MatchesBesstAndQuadrature_240Cases`, `GapObservationStdDev_LongContigs_HandComputed`, `GapObservationStdDev_InvalidArguments_Throw`, `EstimateGapSize_ReportsStdDevGivenTheEstimatedGap`, `EstimateInsertSize_MatchesBesstLibmetrics_220Cases`, `EstimateInsertSize_TailTrimming_RemovesTheFarOutliers_HandComputed`, `EstimateInsertSize_InvalidArguments_Throw`;
(`Unit/Alignment/SequenceAssembler_ScaffoldChomp_Tests`, 3): `Scaffold_ChompTrailingN_MatchesAbyssMergeContigsPort_240Cases`, `Scaffold_TailEndingInLowerCaseN_IsChompedUntilTheOverlapAgrees_HandComputed`, `Scaffold_UpperCaseTrailingN_IsNotChomped_ButMatchesAsWildcard`;
fuzz (`Fuzzing/AssemblyBesstEstimatorsFuzzTests`, 2): `GapObservationStdDev_RandomValidInputs_...`, `EstimateInsertSize_RandomSamples_AreDeterministicAndConsistent`;
MCP (`Seqeron.Mcp.Alignment.Tests`): `EstimateGapSizeTests` (+1 stdDev binding, +1 naive fallback), `EstimateInsertSizeTests` (2), `ScaffoldContigsTests.ScaffoldContigs_ChompTrailingN_...`; `ToolRegistrationContractTests` lists `estimate_insert_size`.
Decisions: BESST's log-normal *gap* estimator (`log_normal_param_est.GapEstimator`) is the consumer of the log-normal library parameters and stays out of scope (reported as remaining); only lower-case `n` is chomped (ABySS `chomp(seq, 'n')`).

## R2-WP8 addendum (2026-12-04): BESST log-normal gap estimator (A19-16 remainder, F330)

`SequenceAssembler.EstimateGapSizeLogNormal` (+ `InsertSizeEstimate` overload, `LogNormalGapMethod`); MCP `estimate_gap_size` options `logNormalMu`, `logNormalSigma`, `logNormalMethod`, `logNormalStepSize`. Evidence: R2-WP8 addendum.
Tests (`Unit/Alignment/SequenceAssembler_BesstLogNormal_Tests`, 6): `EstimateGapSizeLogNormal_MatchesBesstSource_320Cases`, `..._HandComputed_LongContigs`, `..._LowerBoundAboveUpperBound_ReturnsLowerBound`, `..._ConsumesInsertSizeEstimate`, `..._DoesNotMutateInputAndIgnoresOrder`, `..._InvalidArguments_Throw`;
fuzz (`Fuzzing/AssemblyBesstLogNormalFuzzTests`, 1): `EstimateGapSizeLogNormal_RandomInputs_AreDeterministicAndFiniteOrDocumentedFailure`;
MCP (`Seqeron.Mcp.Alignment.Tests/EstimateGapSizeTests`, +2): `EstimateGapSize_LogNormal_DelegatesToBesstLogNormalEstimator`, `EstimateGapSize_LogNormal_InvalidArguments_Throw`.


## R4-WP3 addendum (F490): `StatisticsHelper.ErfFdlibm`
`StatisticsHelper_ErfFdlibm_Tests`: `ErfFdlibm_MatchesCPythonMathErf` (25 values), `ErfFdlibm_SpecialValues`, `ErfFdlibm_AgreesWithErfAccurate_WhileA_AndS_Erf_IsOnly1e7`. The `~Besst` bit-parity tests are the regression lock.

## R4-WP7a addendum

Long-read repeat resolution on the de Bruijn graph (Velvet Rock Band, `readCoherentGraph.c`) is specified in ASSEMBLY-DBG-001 (`ResolveRepeatsWithLongReads`); the contig-level scaffolding of this unit is unchanged.



## R4-WP8 addendum (2026-12-05): Huson biconnected pruning (A21-30, F544)

Behaviour: `TransitiveReduceLinks` restricts the alternating-path search to the biconnected component (Hopcroft-Tarjan edge blocks of the contig-mate-pair graph) of the reduced edge, as Huson et al. 2002 section 2.3 describes; the result is unchanged, the search is smaller (algorithm doc Scaffolding.md section 5.6). No new option. Evidence: R4-WP8 addendum.
Tests (`SequenceAssembler_HusonBiconnected_Tests`): `TransitiveReduction_BiconnectedPruning_MatchesIndependentOracle_400Graphs` (reduced lists and path-extension counts identical with and without pruning; pruned search smaller in > 100 graphs, reduction removes links in > 100), `TransitiveReduction_PublicApi_IsThePrunedSearch`, `BiconnectedEdgeBlocks_TwoTrianglesSharingAVertex_AreTwoBlocks`, `BiconnectedEdgeBlocks_ParallelEdgesShareABlock_AndASelfLoopHasNone`, `TransitiveReduction_PathThroughAnotherBlock_IsNeverNeeded_AndPruningSkipsIt`, `TransitiveReduction_RandomGraphs_PrunedEqualsUnpruned_Property` (400 graphs). Oracle `tools/review/oracles/B10/huson_biconnected_oracle.py`; data `TestData/Assembly/scaffold_huson_biconnected_oracle.jsonl.gz`.

## R4-WP7b/d addendum (2026-12-05): Velvet Pebble gap jumps and libraries

`-scaffolding` N jumps, second / mate-pair libraries and same-strand orientation of the de Bruijn Pebble port are specified in ASSEMBLY-DBG-001 (R4-WP7b/c/d addendum; tests `SequenceAssembler_PebbleExtensions_Tests`). The contig-level SSPACE scaffolding of this unit is unchanged.


## R16-WP7 addendum (2026-12-21): ABySS 2.3.7 real-binary parity (A23-4)

Behaviour added (additive, defaults unchanged): `Scaffold(..., abyssKmer: k)` (literal port of ABySS `MergeContigs` joins: ambiguous node, `createConsensus` with lower-case mask, chomp-`n`, `alignOverlap` with libstdc++ sort order, case-keeping reverse complement, reading along the links), `SequenceAssembler.EstimateAbyssDistances` / `FormatAbyssDistances` / `ParseAbyssHistogram` (ABySS `DistanceEst`: empirical-PMF maximum likelihood, `--mean`, `--median`, `-l`, `-q`, `--mind/--maxd`, `--fr/--rf`) and `CalculateAbyssContiguity` / `FormatAbyssContiguity` (`abyss-fac`); MCP `abyss_distance_est`, `abyss_contiguity_stats`. `Scaffold` (MergeContigs semantics) and `CalculateStats` are unchanged and are now locked against the real binaries.
Tests (`Unit/Alignment`):
- `SequenceAssembler_AbyssDistanceEstReal_Tests`: `EstimateAbyssDistances_MatchesRealDistanceEst_Stdout_AllRuns` (88 real runs, byte-equal `.dist` text), `DistanceEstToScaffold_ChainLayouts_MatchRealAbyssScaffoldAndMergeContigs` (DistanceEst -> abyss-scaffold -> MergeContigs vs port estimates -> links -> `Scaffold`, two `--min-gap` values), `EstimateAbyssDistances_AlignmentOrderDoesNotMatter`, `EstimateAbyssDistances_InvalidArguments_Throw`, `ParseAbyssHistogram_ReadsSizeCountLines`;
- `SequenceAssembler_AbyssFacReal_Tests`: `CalculateAbyssContiguity_MatchesRealAbyssFac_AllRuns` (600 real runs), `..._N50_AscendingRule_DiffersFromQuastAtExactHalf`, `..._CountsOnlyAcgt_AndTrimsMaskedEnds`, `..._Empty_AndInvalid`;
- `SequenceAssembler_AbyssMergeContigsReal_Tests`: `Scaffold_AbyssKmer_MatchesRealMergeContigs_PathsWithAmbiguousNodes` (400 real runs, byte-equal; the generic collapse matched 83 of them): exact / substituted / IUPAC / N / lower-case / indel / garbage overlap windows, trailing-n chomp, reversed contigs, 2-3 contig chains).
MCP (`Seqeron.Mcp.Alignment.Tests/AbyssToolsTests`): `AbyssDistanceEst_Binding_MatchesRealDistanceEst_Mle`, `..._Median_...`, `..._ContigNames_...`, `..._InvalidArguments_Throw`, `AbyssContiguityStats_Binding_MatchesRealAbyssFac`, `..._GenomeSizeChastityAndMasking`.
Oracles: `tools/review/oracles/B10/abyss_distanceest_real_oracle.py`, `abyss_fac_real_oracle.py`, `abyss_mergecontigs_real_oracle.py` (corpora `TestData/Assembly/abyss_*_real_oracle.jsonl.gz`). Not covered: PathOverlap / PathConsensus / MergePaths, branching graphs of abyss-scaffold (see Evidence). **[Superseded (R23a, F2140-F2147): PathOverlap (R20c), MergePaths, PathConsensus, PopBubbles, abyss-filtergraph and the branching-graph abyss-scaffold are covered by the R20c / R23a tests below.]**

Fuzz (`Fuzzing/AssemblyAbyssSspaceFuzzTests`, 3): `EstimateAbyssDistances_RandomPairs_AreDeterministicOrderIndependentAndBounded`, `CalculateAbyssContiguity_RandomSets_KeepTheOrderInvariants`, `Scaffold_AbyssKmerAndSspaceSpellings_RandomChains_AreDeterministicAndKeepTheContigs`.
MCP (`Seqeron.Mcp.Alignment.Tests/AbyssToolsTests`, +2 R16 tests): `ScaffoldContigs_AbyssKmer_SpellsTheNegativeGapLikeMergeContigs`, `ScaffoldContigs_SspaceMinOverlap_MergesOnTheFoundOverlap_AndRejectsBothRules`; `ToolRegistrationContractTests` lists `abyss_distance_est`, `abyss_contiguity_stats`.

## R16-WP8 addendum (2026-12-21): SSPACE-Basic 2.1.1 real-binary parity (A23-8)

Behaviour added (additive, defaults unchanged): `ReadPlacementOptions.Bowtie1Exact` (SSPACE `bowtie -v 0 -m 1`), `Scaffold(..., sspaceMinOverlap: n)` (SSPACE `mergeContigs`: sequence-overlap merge for estimates ≤ 0, lower-case overlap, `n` otherwise); MCP `build_scaffold_links_from_pairs.placement` (`bowtie2` | `bowtie1-exact`), `scaffold_contigs.sspaceMinOverlap`.
Tests (`Unit/Alignment/SequenceAssembler_SspaceReal_Tests`, 3): `BuildScaffoldLinksFromPairs_MatchesRealSspaceEvidence` (80 real runs: links, orientations, counts, gaps; `-z` renumbering), `BuildScaffoldLinksFromPairs_ThenScaffold_MatchesRealSspaceScaffolds` (78 byte-equal scaffolds), `BuildScaffoldLinksFromPairs_DefaultBowtie2Placement_CountsMorePairsThanSspace_OnCase0` (locks the documented deviation: 42 real vs more with the Bowtie 2 default).
MCP (`AbyssToolsTests`): `BuildScaffoldLinksFromPairs_Placement_Bowtie1Exact_MatchesSspaceCounting_AndRejectsUnknownModels`.
Oracle: `tools/review/oracles/B10/sspace_real_oracle.py` (corpus `TestData/Assembly/sspace_real_oracle.jsonl.gz`). Not covered: contig extension (`-x 1`), several libraries, `-g > 0`, repeat edges (see Evidence).

## R19f addendum (2026-12-21): SSPACE-Basic 2.1.1 extension / libraries / `-g` / edges / statistics; ABySS `abyss-fixmate`

Behaviour added (additive, no default changed): `ExtendContigsSspace` (SSPACE `-x 1`: `-m -o -r -t -g -u`), `PlaceReadPairsSspace` (`bowtie -v g -m 1` on contig edges, pairs with an N dropped, reads as sequenced), `BuildScaffoldLinksWithStatistics` (`.summaryfile.txt` read-pair statistics), `RunSspace` (extension, several libraries, `-z` quirk), `ReadPairPlacement.Shift1/Shift2`, `BuildScaffoldLinks` dedupes pairs before the same-contig test; `AbyssFixMate` (`abyss-fixmate`); MCP `sspace_scaffold`, `abyss_fixmate`, `build_scaffold_links_from_pairs.placement = "sspace"` + `maxMismatches`.
Tests (`Unit/Alignment/SequenceAssembler_SspaceFeatures_Tests`, 6; Evidence R19f): `ExtendContigsSspace_MatchesRealExtendedContigs` (160 real runs: headers, sequences, counters), `RunSspace_Extension_MatchesRealFinalScaffolds_AndStatistics` (112 runs incl. `-t`, `-z` with `-x 1`), `RunSspace_BowtieMismatches_MatchesRealFinalScaffolds_AndStatistics` (96 runs, `-g 1..3`, `-x 0/1`), `RunSspace_SeveralLibraries_MatchesRealFinalScaffolds_AndStatistics` (90 runs, 2-3 libraries), `RunSspace_RepeatContigOnBranchingGraph_MatchesRealFinalScaffolds_AndStatistics` (96 runs, 56 with repeated edges), `RunSspace_LongContigsMappedAtTheirEdgesOnly_MatchesRealFinalScaffolds_AndStatistics` (112 runs); every run also compares the per-library summary counters (single reads found, pairs used / total, satisfied / unsatisfied pairs, insert-size pairs, mean, median).
Tests (`Unit/Alignment/SequenceAssembler_AbyssFixMateReal_Tests`, 3): `AbyssFixMate_MatchesRealAbyssFixmate_AllRuns` (240 real runs: stdout, `-s`, `-h`, `-c`, counters, exit status), `AbyssFixMate_SoftClippedForwardReverse_PairGivesTheExtrapolatedFragmentSize` (real: 347), `AbyssFixMate_DuplicateReadId_AndAllMateless_AreErrors`.
MCP (`Seqeron.Mcp.Alignment.Tests/AbyssToolsTests`, +3): `AbyssFixMate_Binding_MatchesRealAbyssFixmate`, `SspaceScaffold_Binding_ExtendsAndScaffoldsLikeRunSspace_AndRejectsBadInput`, `BuildScaffoldLinksFromPairs_PlacementSspace_UsesTheEdgeMappingAndMismatches`; `ToolRegistrationContractTests` lists `abyss_fixmate`, `sspace_scaffold`.
Oracles: `tools/review/oracles/B10/sspace_features_real_oracle.py` (kinds ext, gap, multi, repeat, edge; corpora `TestData/Assembly/sspace_{ext,gap,multi,repeat,edge}_real_oracle.jsonl.gz`), `abyss_fixmate_real_oracle.py` (`abyss_fixmate_real_oracle.jsonl.gz`). Not covered: see Evidence R19f and `B10-R19f-handoff.md`.

## R20c addendum (2026-12-21): ABySS `PathOverlap` (F1940)

`SequenceAssembler_AbyssPathOverlapReal_Tests` (oracle `tools/review/oracles/B10/abyss_pathoverlap_real_oracle.py`, frozen `abyss_pathoverlap_real_oracle.jsonl.gz` through `OracleData`; real `/usr/lib/abyss/PathOverlap` 2.3.7): `Overlap_EqualsRealBinary` (240 rows), `Assemble_EqualsRealBinary` (240), `AssembleStrandSpecific_EqualsRealBinary` (240), `Trim_EqualsRealBinary` (240: written paths in order, the `-r` repeat contigs; all four compare the `-g` ADJ graph too), `Corpus_ExercisesMergedAndTrimmedPaths` (>= 100 merged-path rows and >= 100 rows with repeat contigs), `NonWalkPath_AbortsLikeTheRealBinary_AndInvalidInputIsRejected`.
MCP: `AssemblyToolsR20cTests.AbyssPathOverlap_Trim_DelegatesToTheLibrary`; `ToolRegistrationContractTests` lists `abyss_path_overlap`.

## R21b tests (F1520): placement default

`SequenceAssembler_ReadPairLinks_Tests.BuildScaffoldLinksFromPairs_DefaultPlacement_MatchesRealBowtie2PlacementAndSspaceOracle` (corpus `readpairs_links_real_oracle.jsonl.gz`, 34 cases, real bowtie2 2.5.2 placements) and `BuildScaffoldLinksFromPairs_ExhaustiveModel_MatchesPlacementAndSspaceOracle` (the R1-WP27b Hamming corpus with `placement: ReadPlacementOptions.Exhaustive`); MCP `AssemblyToolsR21bTests.PlaceReadPairsAndScaffoldLinks_DefaultIsHeuristic_ExhaustiveIsExplicit`. Details: `tests/TestSpecs/ASSEMBLY-COVER-001.md` (R21b), `docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md` (R21b addendum).


## R23a tests (F2140-F2147): ABySS `MergePaths`, `PathConsensus`, `PopBubbles`, `abyss-scaffold` (branching graphs), `abyss-filtergraph`, pipeline stages

Oracles `tools/review/oracles/B10/abyss_{mergepaths,pathconsensus,popbubbles,scaffold,filtergraph,pipeline}_real_oracle.py`; corpora `TestData/Assembly/abyss_*_real_oracle.jsonl.gz` through `OracleData`; real `/usr/lib/abyss/*` 2.3.7. Details and numbers: `ASSEMBLY-SCAFFOLD-001-Evidence.md` (R23a).

| Test class | Tests |
|------------|-------|
| `SequenceAssembler_AbyssMergePathsReal_Tests` | `NoGreedy_EqualsRealBinary`, `NoGreedyWithGraphFile_EqualsRealBinary`, `Greedy_EqualsRealBinary`, `SeedLength_EqualsRealBinary`, `GenomeSize_EqualsRealBinary`, `Corpus_ExercisesMergedAndSubsumedPaths`, `InvalidInput_IsRejected`, `KnownExample_MergesOverlappingPaths` |
| `SequenceAssembler_AbyssPathConsensusReal_Tests` | `AllRows_EqualRealBinary`, `DefaultIdentity_EqualsRealBinary`, `MoreThanTwoBranches_ProgressiveAlignment_EqualsRealBinary`, `GraphOutput_EqualsRealBinary`, `Corpus_ExercisesMergedGapsConsensusContigsAndWarnings`, `KnownBubble_IsFilledWithTheConsensus`, `InvalidInput_IsRejected` |
| `SequenceAssembler_AbyssPopBubblesReal_Tests` | `AllRows_EqualRealBinary`, `Scaffold_`, `StrandSpecific_`, `MinimumCoverage_`, `BubbleGraph_EqualsRealBinary`, `Corpus_PopsBubblesAndScaffoldsOverTheRest`, `InvalidInput_IsRejected` |
| `SequenceAssembler_AbyssScaffoldReal_Tests` | `AllRows_EqualRealBinary`, `Complex_`, `StrandSpecific_`, `LineSearch_`, `DotInput_`, `MaxGap_`, `ParameterSearch_EqualsRealBinary`, `Corpus_ExercisesInvalidEdgesGapsAndSearches`, `KnownChain_IsScaffoldedWithAGap`, `InvalidInput_IsRejected` |
| `SequenceAssembler_AbyssFilterGraphReal_Tests` | `AllRows_EqualRealBinary`, `ShimRemoval_`, `InconsistentEdgeFilter_`, `IgnoreAndRemoveLists_`, `Assemble_EqualsRealBinary`, `InvalidInput_IsRejected` |
| `SequenceAssembler_AbyssPipelineStagesReal_Tests` | `AllLibraries_EveryPortedStageEqualsTheRealFiles` (80 libraries x 8 stages), `GeneratedPairedLibraries_EqualRealFiles`, `ReplayedLibraries_EqualRealFiles`, `Corpus_HasNonTrivialStages_AndTheFourLibrariesWhoseUnitigsDifferFromStage1AreFiltergraphShims` |

MCP: `AssemblyToolsR23aTests` (`AbyssMergePaths_MergesOverlappingPaths_LikeTheRealBinary`, `AbyssMergePaths_RejectsNullAndUnknownIds`, `AbyssScaffold_ScaffoldsAChainWithAGap`, `AbyssFilterGraph_RemovesAShim_AndRejectsNull`, `AbyssPopBubbles_PopsTheLowerCoverageBranch`, `AbyssPathConsensus_CountsAmbiguousPaths_AndRejectsNull`); `ToolRegistrationContractTests` lists `abyss_merge_paths`, `abyss_path_consensus`, `abyss_pop_bubbles`, `abyss_scaffold`, `abyss_filter_graph`.

## R24c tests (F2260-F2261, F2280)

- `SequenceAssembler_SspaceReal_Tests`: `BuildScaffoldLinksFromPairs_Default_MatchesRealSspaceEvidence`, `BuildScaffoldLinksFromPairs_Default_WithZAndMismatches_MatchesRealSspaceEvidence`, `BuildScaffoldLinksFromPairs_Bowtie2Mode_CountsMorePairsThanSspace_OnCase0` (replaces `..._DefaultBowtie2Placement_...`).
- `SequenceAssembler_ReadPairLinks_Tests`: the real bowtie2 corpus test is now `BuildScaffoldLinksFromPairs_Bowtie2Mode_MatchesRealBowtie2PlacementAndSspaceOracle` (explicit `EndToEnd`).
- `SequenceAssembler_AbyssGraphToolsReal_Tests`: `MoreThan16Branches_TieOrder_EqualsRealBinary`.

## R25a tests (F2300-F2306): ABySS `AdjList`, `MergeContigs`, `abyss-map`, `Overlap`, `SimpleGraph`, graph formats, `abyss-pe`

`SequenceAssembler_AbyssPeReal_Tests` (corpora `abyss_tools_r25a_real_oracle.jsonl.gz`, `abyss_pe_real_oracle.jsonl.gz`):

- `AbyssAdjList_MatchesRealAdjList`
- `ConvertAbyssGraph_MatchesRealAbyssTodot_AllInputAndOutputFormats`
- `AbyssMergeContigs_MatchesRealMergeContigs`
- `AbyssMap_MatchesRealAbyssMap`
- `AbyssOverlap_MatchesRealOverlap`
- `AbyssSimpleGraph_MatchesRealSimpleGraph`
- `AbyssScaffold_GfaAsqgSamFastaAndDotGraphInputs_MatchRealAbyssScaffold`
- `AbyssPe_EveryOutputFileEqualsRealAbyssPe` (78 frozen libraries, 60 successful)
- `AssembleAbyss_BinaryContigOrder_IsTheAbyssOutputOrder`
- `AbyssPe_Arguments_AreValidated`

MCP: `AssemblyToolsR25aTests` (`abyss_pe`, `abyss_adj_list`, `abyss_convert_graph`, `abyss_merge_contigs`, `abyss_map`, `abyss_overlap`, `abyss_simple_graph`: values from real runs, argument errors).

## R25b: SSPACE TAB libraries, evidence, `-p`, `-T` (F2350-F2353)

| Test | Checks |
|------|--------|
| `SequenceAssembler_SspaceTabReal_R25b_Tests.RunSspace_TabLibraries_EqualRealSspace` | 150 real sspace runs: scaffolds, `.final.evidence`, `.dot`, read-pair statistics |
| `...ParseSspaceTabFile_ReadsSixTabColumns_AndRejectsShortLines` | TAB format |
| `...RunSspace_TabLibrary_RefusesZFilterAndUnknownContig` | SSPACE's refusals |
| `R25bToolsTests.SspaceScaffold_TabLibrary_ReturnsScaffoldsEvidenceAndDotGraph` | MCP wrapper |

## R27c tests (F2580-F2585): `abyss-pe` libraries, mate pairs, FASTQ, long sequences, `np=1`

`SequenceAssembler_AbyssPeReal_Tests` (real-binary corpora): `AbyssPe_EveryOutputFileEqualsRealAbyssPe` (now including `.md`),
`AbyssPe_SeveralLibrariesMatePairsAndFastq_EveryOutputFileEqualsRealAbyssPe`, `AbyssPe_LongSequenceScaffolding_EveryOutputFileEqualsRealAbyssPe`,
`AssembleAbyss_MpiOneProcess_MatchesRealAbyssPWithOneProcess`, `TrimAbyssRead_FollowsTheAbyssFastaReader`.
MCP (`AssemblyToolsR25aTests`): `AbyssPe_FurtherAndLongLibraries_ReturnTheFilesOfTheRealPipeline`, `AbyssPe_LibraryArguments_AreValidated`.

## R28a tests (`SequenceAssembler_AbyssPeBloom_Tests`)

| Test | Checks |
|------|--------|
| `AbyssRResolver_MatchesRealRResolver_ContigsGraphAndHistograms` | 14 real runs: contigs, graph, histogram files |
| `AbyssPe_MatchesRealAbyssPe_EveryOutputFile` (`bloom`, `cs`, `kaligner`, `bwamem`) | every output file of real `abyss-pe` runs; real failures fail |
| `AbyssPe_NewOptions_RejectWhatTheRealPipelineRejects` | `e/E/c`, `H`, `np` with `B`, size syntax, asymmetric spaced seed |

## R29a tests (`SequenceAssembler_AbyssR29a_Tests`)

| Test | Checks |
|------|--------|
| `AbyssPe_EveryOutputFileEqualsRealAbyssPe` (`K`, `Knp`, `bwa`, `bowtie2`, `bwamem`, `map-ssq`, `bwasw`) | every output file of real `abyss-pe` runs; real failures fail |
| `AlignAlnSamseAndAbyssBowtie2_MatchRealBwaAndBowtie2OnSeveralContigs` | 9 real runs: the first 11 SAM columns of every record |
| `AlignReadMulti_HitAtTheEndOfTheReference_PicksTheHitBowtie2Picks` | suffix-array sentinel order (real POS 16 / 141) |
| `AbyssAdjList_SingleKmer_IgnoresTheGapOfTheOverlap` | real `AdjList -K3` output |
| `AssembleAbyssPaired_Arguments_AreValidated` | k >= 2K, `--SS` with `-g`, `AbyssBowtie2` quality length |

## R31a tests (`SequenceAssembler_AbyssBowtieDb_Tests`)

| Test | Checks |
|------|--------|
| `AbyssBowtie_MatchesRealBowtie` | 24 real `bowtie -S` runs (12 with `-n`/`-l`/`-e`/... options): the first 11 SAM columns of every record |
| `AbyssPe_DbTablesAndBowtieFilesEqualRealAbyssPe` (15 modes) | `db=`: every row of the counter tables of the real SQLite file; `aligner=bowtie`: every output file; real failures fail |
| `AbyssPe_Db_IsOptInAndAbyssBowtie_ValidatesArguments` | `db` is opt-in and changes no file; argument validation |

MCP: `AssemblyToolsR31aTests` (`abyss_pe` `db` and `aligner=bowtie`), `AssemblyToolsR28aTests` (B=, K=, aligner, cs, contigsOnly parameters reach the pipeline).

## R32c tests (`BwaSw_Tests`)

| Test | Checks |
|------|--------|
| `AlignBwaSw_EveryLineEqualsRealBwaBwasw` (`random`, `tandem`, `duplicated`, `contigs`) | header and every record line of real `bwa bwasw`, single and paired |
| `AlignBwaSw_OnAnIndexWrittenByBwaIndex_EqualsRealBwaBwasw` | `Load` of the files of `bwa index` (`XN` from `.amb`) |
| `Corpus_CoversPairsRescueAmbiguityAndClipping` | the corpus reaches rescue, proper pairs, `XN`, hard / soft clipping, unmapped reads |
| `AlignBwaSw_Arguments_AreValidatedAndUnalignableReadsAreReportedUnmapped` | quality length, option ranges, empty and unalignable reads |
| `AbyssPe_BwaSw_WhereBothMatesSurviveTheWrapper_EveryOutputFileEqualsRealAbyssPe` | every output file of real `abyss-pe aligner=bwasw`; real failures fail |

MCP: `BwaSwToolTests` (`bwa_bwasw`: a line of the real binary, pairs and options, errors).

## F6104 / F6105 - `xtip` and `--max-cost`

| ID | Test | Expected |
|----|------|----------|
| F6104 | `SequenceAssembler_AssemblerOptions_F6104_Tests.AbyssPe_XTipAndSimpleGraphMaxCost_EveryOutputFileEqualsRealAbyssPe` | every output file of real `abyss-pe` (4 `xtip=1`, 4 `--max-cost` runs) |
| F6105 | `...AbyssSimpleGraph_MaxCost_EqualsRealSimpleGraph` (33 rows) | paths and stdout of `SimpleGraph --max-cost` |
| F6104/5 MCP | `AssemblyOptionsF6104ToolsTests.Binding_MaxCostAndXTip_AreValidatedAndReachTheCore` | `abyss_pe`, `abyss_simple_graph` parameters; values outside `unsigned` throw |

## B10 P35: `abyss-sealer`, `abyss-fatoagp`, abyss-pe goals `seal-scaffolds` / `scaftigs`

Test files: `Unit/Alignment/SequenceAssembler_AbyssSealer_P35_Tests.cs`, `Seqeron.Mcp.Alignment.Tests/AbyssSealer_P35_ToolsTests.cs`.

| ID | Test | Expected (source) |
|----|------|-------------------|
| P35-1 | `AbyssSealer_MatchesRealAbyssSealer_AllOutputFiles` | 110 runs: scaffold, merged, log, flanks, gaps and trace files of the real binary |
| P35-2 | `AbyssBuildKonnectorBloom_MatchesRealAbyssBloomBuild` | SHA-256 of 24 real filter files (k 1-192, 1-4 levels, seeds) |
| P35-3 | `AbyssFatoAgp_MatchesRealAbyssFatoAgp`, `AbyssFatoAgp_ShortScaftigBecomesGap_KeepsAbyssNamesAndPartNumbers` | 150 runs of the real script and the three-row example |
| P35-4 | `AbyssPe_ScaftigsAndSealScaffolds_MatchRealAbyssPe` | 24 real pipeline runs |
| P35-5 | `AbyssSealer_RejectsWhatTheBinaryRejects` | missing -b / -k / reads, filter under 2000 B, over-large -P, `-nan%` without gaps |
| P35-6 | `AbyssSealerToolsTests` | MCP wrappers; the 64-bp gap closed as by the binary |

## B10 P40: `abyss-pe` single-end input, goals, stage options

| ID | Test | Expected (source) |
|----|------|-------------------|
| P40-1 | `SequenceAssembler_AbyssPeGoalsOptions_P40_Tests.EveryRunOfRealAbyssPe_IsReproducedFileByFile` | 61 real runs: every file and failure |
| P40-2 | `SingleEndReadsOnly_DefaultGoalsAreUnitigsAndStats` | abyss-pe default goals without `lib` |
| P40-3 | `GoalAndInputContradictions_Throw` | no reads; contradictory or unknown goal; invalid SCAFFOLD values |
| P40-4 | `AbyssRecursion: SimpleGraph_SelfLoopWithFarConstraint_EqualsRealBinaryWithLargeStack` | real SimpleGraph (64 MB stack); 256 KB test thread |
| P40-5 | `AbyssPe_P40_ToolsTests` | MCP wrapper, values of the real run |

## P41: transitive reduction depth

- `TransitiveReduceLinks` searches alternating paths on an explicit stack: `maxMateEdges` and the contig count no longer bound the process stack (`SequenceAssembler_Recursion_P41_Tests`).
