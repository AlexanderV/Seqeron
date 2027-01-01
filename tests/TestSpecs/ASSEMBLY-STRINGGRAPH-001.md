# Test Specification: ASSEMBLY-STRINGGRAPH-001

**Test Unit ID:** ASSEMBLY-STRINGGRAPH-001
**Area:** Assembly
**Algorithm:** String-graph assembly (containment removal, Myers transitive reduction, SGA clean-up: edge cap, tips, small repeats, BFS bubble smoothing, unitig layout)
**Status:** ☑ Complete (R1-WP19, R2-WP3)
**Last Updated:** 2026-12-04

## 1. Evidence Summary

| # | Source | Rank | Reference |
|---|--------|------|-----------|
| 1 | Myers EW (2005), The fragment assembly string graph, Bioinformatics 21 Suppl 2:ii79 (not opened; via SGA source) | 1 | https://doi.org/10.1093/bioinformatics/bti1114 |
| 2 | Simpson & Durbin (2012), Genome Res 22:549 (opened in full R10-WP2, PMC3290790; claims table in the Evidence R10-WP2 addendum; the numeric `assemble` defaults are not in the article) | 1 | https://doi.org/10.1101/gr.126953.111 |
| 3 | SGA `SGVisitors.cpp` (`SGTransitiveReductionVisitor`, `SGTrimVisitor`, `SGSmoothingVisitor`), `SGSearch.cpp`, `assemble.cpp` | 2 | https://github.com/jts/sga (read 2026-12-03) |

Evidence file: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md. Algorithm doc: docs/algorithms/Assembly/String_Graph_Assembly.md.
Oracle: tools/review/oracles/B10/string_graph_oracle.py (data TestData/StringGraph/*.jsonl.gz).

## 2. Test Classes and Tests

`SequenceAssembler_StringGraph_Tests` and `SequenceAssembler_StringGraphCleanup_Tests` (Unit/Alignment), `AssemblyStringGraphFuzzTests` (Fuzzing), `AssembleStringGraphTests` (Mcp.Alignment.Tests).

| Test | Locks |
|---|---|
| `TransitiveReduce_LongEdgeImpliedByPath_IsRemoved` | stage 1: 5 + 5 ≤ 10 |
| `TransitiveReduce_NonTransitiveEdge_IsKept` | path sum 17 > 8, C not shortest edge of B |
| `TransitiveReduce_FuzzAbsorbsAnOverhangMismatch` | fuzz 0 keeps, fuzz 3 removes |
| `TransitiveReduce_DoubleStranded_RemovesTheTwinEdgeToo` | bidirected twin removal |
| `TransitiveReduce_InvalidArguments_Throw` | argument validation |
| `TransitiveReduce_MatchesPythonOracle_1200Cases` | remaining edge set = independent Python port, 1200 graphs |
| `AssembleStringGraph_MatchesGenomeOracle_300Genomes` | both-strand error-free reads → one canonical genome contig |
| `AssembleStringGraph_SingleStrand_ReconstructsGenomeFromForwardReads` | single-strand mode, 100 genomes |
| `AssembleStringGraph_OppositeStrandReadsJoinOnlyWithReverseComplement` | strand model |
| `AssembleStringGraph_ContainedReadsAreRemovedAndPlaced` | containment removal + placement |
| `AssembleStringGraph_TransitiveEdgesAreRemovedBeforeLayout` | reduced graph is a path (n − 1 edges) |
| `AssembleStringGraph_RepeatLongerThanReads_SplitsUnitigsAtTheBranch` | branch ends unitigs; every unitig occurs in the genome |
| `AssembleStringGraph_SimpleBubble_IsCollapsedToTheBetterCoveredBranch` / `_DivergentBubble_IsKeptWhenAboveTheLimit` | SGA smoothing |
| `AssembleStringGraph_ShortDeadEndTip_IsRemovedOnlyWhenRequested` | SGA trim |
| `AssembleStringGraph_GappedOverlaps_ReconstructGenomeWithAnIndelRead` | gapped overlaps path |
| `AssembleStringGraph_EmptyNullAndInvalid` | empty / null / validation |
| Fuzz: `..._RandomReadSets_NeverThrow_Deterministic_WellFormed`, `..._ErrorFreeReads_EveryUnitigOccursInTheGenome` | robustness, determinism, soundness |
| `CleanStringGraph_MatchesPythonOracle_600Cases` (Cleanup) | edge cap, trim, small repeats, BFS smoothing (simple + complex), cumulative indel limit = independent Python transcription of SGA, 600 graphs, removed reads / edges / six counters (F280-F284); asserts the corpus exercises every visitor |
| `IndelLimit_SgaCumulativeGapLength_SumsAllGapColumns`, `IndelLimit_DegenerateEmptyInterior_...` | F281: `maxGapLength` = total gap length (2 single-base gaps: limit 1 fails, 2 passes; `CumulativeIndelLength = false` passes); degenerate empty interior |
| `ComplexBubble_ThreeBranches_IsCollapsedToTheBestCoveredBranch`, `ComplexBubble_BranchesOfDifferentLength_ConvergeAtTheJoin`, `ComplexBubble_MoreBranchesThanMaxWalks_IsNotCollapsed` | F280: BFS walk search, coverage selection, `MaxBubbleWalks` |
| `SmallRepeat_ShortestEdgeWithLongerCompetitorAtTheOtherEnd_IsRemovedOnlyAboveTheLength` | F282: strict `> LEN` on both sides (14 = 14 not removed, LEN 13 removed) |
| `EdgeCap_ReadsAboveTheLimitBecomeSuperRepeats_AndLoseAllEdges` | F283: `count > maxEdges` marks both reads, all their edges deleted |
| `CleanStringGraph_InvalidArguments_Throw`, `AssembleStringGraph_NewOptions_AreValidated` | validation |
| Fuzz: `CleanStringGraph_RandomGraphs_NeverThrow_Deterministic_OnlyRemoveWhatTheyReport` | 300 random graphs: deterministic, no invented edge, no edge of a removed read, counters consistent |
| MCP: `AssembleStringGraph_NewSgaOptions_AreValidated_AndDefaultsKeepTheOutput`, `AssembleStringGraph_EdgeCapOne_MarksSuperRepeatsAndSplitsTheAssembly` | new options delegate; defaults unchanged |
| MCP: `AssembleStringGraph_DefaultIsDoubleStranded_AndDelegatesToTheCore`, `_ReportsTransitiveReduction`, `_ScoringOptionsWithoutIndels_Throw`, `_NullReads_GivesEmptyResult` | wrapper delegation |

## 3. Assumptions
- Edge-length ties in the reduction are ordered by target node (SGA leaves them unspecified); the oracle uses the same order.
- Tip removal follows SGA's default 300 since F341 (`MinTipLength` 0 = off; toy genome tests pass 0 because 300 would remove short genome ends; this replaces the earlier opt-in choice). Transitive reduction stays on by default.
- SGA behaviours made default in R2-WP3: BFS complex-bubble search, cumulative `gapLength` indel limit, `--max-edges` 128; small-repeat resolution stays off (SGA `-r` default: not performed).
- Vertex visit order = read order and bubble-branch order = search-tree creation order (SGA: undefined); the oracle uses the same.
- Evidence added in R2-WP3: SGA `GraphSearchTree.h`, `SGSearch.cpp`, `SGVisitors.cpp`, `SGAlgorithms.cpp`, `SGUtil.cpp`, `assemble.cpp`, `Bigraph/*` (read 2026-12-04) | 2 | https://github.com/jts/sga |


## R3-WP2 addendum — F341 (A20-2) — `StringGraphOptions.MinTipLength` default 0 -> 300

Tests: SequenceAssembler_StringGraph_Tests.StringGraph_MinTipLength_DefaultIs300_AsSgaAssemble_AndZeroIsOff; MCP minTipLength default 300.

## R4-WP2 addendum (2026-12-05)

Default `MinContigLength` per assembler (F482): see ASSEMBLY-OLC-001.md R4-WP2 addendum; tests `SequenceAssembler_ReferenceDefaults_Tests`, MCP `AssemblyReferenceDefaultsTests`.


## R4-WP9d addendum (2026-12-05) — SGA FM-index overlap step and visitors (F610–F613)

New test classes: `SequenceAssembler_FmIndex_Tests`, `SequenceAssembler_StringGraphVisitors_Tests`, fuzz `AssemblyFmIndexFuzzTests`; oracles `tools/review/oracles/B10/sga_fmindex_oracle.py`, `sga_visitors_oracle.py` (embedded `TestData/FmIndex/*.jsonl.gz`).

| Test | Locks |
|---|---|
| `Oracle_AllCases_Match` (FmIndex) | 320 cases of the independent Python transcription of SGA: BWT / reverse BWT / suffix array / backward-search intervals (40), exact all (80) and irreducible (80), inexact all (80) and irreducible (40) overlaps (both strands and single strand, seed length / stride, `maxSeeds` aborts) — edges, `isSubstring`, identical pairs, contained reads, aborted reads |
| `Bwt_OfSmallSet_IsSgaOrder`, `FindInterval_And_Counts_MatchNaiveSearch`, `Bwt_CaseInsensitive_And_RejectsAmbiguityCodes` | `sga index` semantics, backward search vs naive count (300 sets, both strands) |
| `ExactOverlaps_Equal_SuffixArrayPath_On2400RandomReadSets`, `ExactOverlaps_SingleStrand_Equal_SuffixArrayPath` | differential: same edges, same order, `Position1/2` as `FindAllOverlaps` on the oriented reads (F421 path) |
| `ContainedReads_Equal_ExactContainment_On2400RandomReadSets_WithDuplicatesAndSubstrings` | FM containment (`isSubstring` + identical) = `FindContainersExact` contained set |
| `IrreducibleOverlaps_AreSubsetOfAllOverlaps_AndKeepTheReducedGraph`, `SubstringRead_IsFlagged_AndHasNoOverlapsOfItsOwn` | `processIrreducibleBlocks`: subset, same connected components, strictly smaller on > 100 of 600 sets; a substring read is flagged |
| `InexactOverlaps_AreWithinErrorRate_AndMatchBruteForce_OnErrorFreeAndNoisyReads` | every reported overlap within `errorRate` |
| `AssembleStringGraph_FmIndexMethod_GivesTheSameAssemblyAsTheSuffixArray`, `..._ErrorFreeGenomeIsOneContig_WithAndWithoutIrreducibleFilter`, `..._WithIndels_Throws`, `FindOverlapsFmIndex_ArgumentValidation`, `MaxSeeds_AbortsTheSearchOfAReadWithTooManySeeds` | opt-in `OverlapMethod.FmIndex`: identical contigs and summary on 120 read sets; genome reconstruction; validation |
| `Timing_20kReads_100bp` (Explicit) | speed of the two paths |
| `Oracle_Stats_Duplicates_ContainedVertices_Match` (Visitors) | 400 graphs: `SGGraphStatsVisitor`, `SGDuplicateVisitor`, `SGContainRemoveVisitor` equal to the Python transcription |
| `Stats_ToString_IsSgaPrintfLine_AndClassifiesVertices`, `Duplicate_*`, `Pipeline_ReportsInputAndFinalStats_*`, `ArgumentValidation` | statistics line, duplicate rule, summary fields |
| Fuzz: `FindOverlapsFmIndex_RandomReadSets_NeverThrow_Deterministic_ValidOverlaps`, `ExactOverlaps_ArbitraryReadSets_EqualSuffixArray_WhenSubstringFree` | 400 + 300 random sets (2-letter alphabets, lower case, seeds, aborts) |
| MCP: `FindOverlapsFmIndex_*`, `StringGraphStats_*`, `AssembleStringGraph_FmIndexOption_*` (Mcp.Alignment.Tests) | delegation and defaults |

Assumptions: SGA's `std::sort`/`std::unique` on equal left ranges and the visit order of vertices are unspecified (stable order used); the plain-array BWT replaces the run-length BWT (identical results).


## R6-WP2 addendum (F693-F695): SGA remodelling containment removal

API: `ProcessSgaStringGraph(IReadOnlyList<SgaVertexInput>, IReadOnlyList<SgaOverlapInput>, SgaGraphOptions?, removeIdentical = false, removeContained = true)` -> `SgaGraphResult`; MCP `process_sga_string_graph`.
Oracle: `tools/review/oracles/B10/sga_remodel_oracle.py` (150 graphs -> `sga_remodel_oracle.jsonl.gz`).
Tests (`Unit/Alignment/SequenceAssembler_StringGraphRemodel_R6WP2_Tests`): `ProcessSgaStringGraph_MatchesOracle_150Graphs`, `ProcessSgaStringGraph_Remodel_ReconnectsNeighboursOfARemovedContainedRead`, `ProcessSgaStringGraph_IdenticalVisitor_RemovesOneOfTwoIdenticalReads`, `ProcessSgaStringGraph_ArgumentAndDefaults`, `SgaCoordinateAlgebra_InferTransitiveOverlap_ThroughTheGraph`; fuzz `AssemblyR6Wp2FuzzTests.ProcessSgaStringGraph_RandomGraphs_HoldInvariants`; MCP `IdbaUdSgaToolsTests.ProcessSgaStringGraph_Binding_DelegatesToCore_AndRejectsNull`.
Assumptions: vertex visit order = ascending id (SGA hash order unspecified); `std::sort` and `std::priority_queue` ties as libstdc++.

## R7-WP3 tests (2026-12-05): ASQG reader / writer (F728)

`SequenceAssembler_Asqg_R7WP3_Tests`: `ParseAndProcess_MatchOracle_OnAllGraphs` (130 graphs + 11 rejected files of `sga_asqg_oracle.py`: options, vertices, overlaps, warnings, written ASQG text), `WrittenHeader_ErrorRate_FormatsLikeCxxFloatOutput` (11 values: `%g` of the float), `Parse_HeaderlessFile_UsesLoadDefaults`, `Parse_ContainmentSubstringTag_AndEdgeFieldIsOneSpaceSeparatedTabField`. MCP `IdbaUdSgaToolsTests.ProcessSgaAsqg_DelegatesAndRejectsMalformedText`.
`ParseAndProcess_MatchOracle_OnAllGraphs` also runs `SGSmallRepeatResolveVisitor` (F729: 85 graphs with `--resolve-small`, 15 changed by it).
**Exact remainder:** `SGSmoothingVisitor` and `Bigraph::simplify` on the `ProcessSgaStringGraph` graph model (they exist on the compact graph of `CleanStringGraph`).


## R8-WP2 tests (2026-12-09): `Bigraph::simplify` on the graph model (F744)

`SequenceAssembler_SgaSimplify_R8WP2_Tests`: `ProcessSgaStringGraph_Simplify_MatchesOracle_140Graphs` (`sga_simplify_oracle.jsonl.gz`: 140 graphs, 447 merges; sequences, coverages, edges), `ProcessSgaStringGraph_Simplify_JoinsALinearChainIntoOneContig`, `ProcessSgaStringGraph_Simplify_KeepsBranchPointsAndRequiresNoContainment`. MCP `AssemblyToolsR8Wp2Tests.ProcessSgaAsqg_Simplify_DelegatesAndMergesTheChain`.
`ProcessSgaStringGraph_Smoothing_MatchesOracle_140BubbleGraphs` (`sga_smooth_oracle.jsonl.gz`, F745: 140 graphs, 82 with bubbles removed), `BubbleDivergenceDefaults_AreTheDoublesOfSgaFloatLiterals`.
**Exact remainder:** the variant FASTA output of `SGSmoothingVisitor`; SGA's reversed antisense walk strings.

## R10 tests (2026-12-15): `aln_stdaln`, `-variants.fa`, `sga filter` (F816-F817)

`SequenceAssembler_SgaStdAln_Tests`: `SgaStdAlnGlobal_MatchesOracle_410Pairs` (`sga_stdaln_oracle.jsonl.gz`: score, CIGAR, columns, differences, gap lengths, aligned strings; 410 pairs incl. length differences beyond the band of 50), `SgaStdAlnGlobal_HandComputed_CigarColumnsDifferencesAndGaps` (7 pairs), `SgaStdAlnGlobal_ScoreFollowsBlastDnaParameters`, `SgaStdAlnGlobal_RejectsEmptyAndNull`, `SgaStdAlnGlobal_BandedAlignmentStillSpansLengthDifferenceBeyondTheBand`, `BubbleBranchWithinLimits_UsesTheStdAlnAlignment` (also the empty-interior shortcut); fuzz `AssemblySgaStdAlnFuzzTests.RandomPairs_ConsumeBothSequencesAndScoreTheirOwnAlignment`.
`SequenceAssembler_SgaVariants_Tests`: `ProcessSgaStringGraph_VariantsFasta_MatchesOracle_140BubbleGraphs` (`sga_variants_oracle.jsonl.gz`: record text, counts and contig sequences; 90 graphs with removed bubbles (78 simple, 16 complex; -d, -g and --max-indel varied)), `..._RecordGrammarAndNumbering`, `..._NoSmoothing_NoVariants`, `CppDouble_IsOstreamDefaultFormatting` (15 values).
`SequenceAssembler_SgaFilter_Tests`: `SgaFilterReads_MatchesOracle_60ReadSets` (`sga_filter_oracle.jsonl.gz`: verdicts, counts, both FASTA outputs; 4257 reads), `KmerCheck_NeedsMoreThanThresholdOccurrences_...`, `KmerCheck_CountsBothStrands_SumByDefault_MinimumWithKmerBothStrand`, `KmerCheck_ReadShorterThanKFails_...`, `DuplicateCheck_KeepsTheFirstOfEachGroup_AlsoReverseComplements`, `DuplicateCheck_SubstringsAreRemoved_FullLengthDuplicatesKeptWithSubstringOnly`, `DuplicateCheck_ClaimsTheGroupEvenWhenTheReadLaterFailsTheKmerCheck`, `LowComplexityCheck_MoreThanNinetyPercentOfOneBase_NotExactlyNinety`, `HomopolymerCheck_RemovesARunLengthSeenRarelyAgainstTheDominantLength`, `Output_PassFastaAndDiscardFastaWithSeqrank`, `SgaFilterReads_ValidatesInput`, `SgaFilterReads_Defaults_AreFilterCppDefaults`; fuzz `AssemblySgaFilterFuzzTests` (partition / determinism / strand symmetry; order independence of the k-mer check).
MCP: `sga_filter_reads` (`SgaFilterReadsToolTests`), `variantsFasta` of `process_sga_string_graph` / `process_sga_asqg` (`SgaVariantsToolTests`).


## R10-WP10 tests (2026-12-15): real sga 0.10.15 (F891)

`SequenceAssembler_AssemblersRealBinary_R10WP8_Tests.StringGraph_Contigs_EqualRealSgaAssemble` (4 cases of `assemblers_real_oracle.jsonl.gz`). Evidence: `docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md` (R10-WP10).

## R13 tests (2026-12-16): SGA hash order (F1070-F1072)

`SequenceAssembler_SgaHashOrder_R13_Tests`: `LibstdcxxStringHash_EqualsStdHashOfString` (10 g++ 13 constants), `HashTable_IterationOrder_EqualsIndependentTranscription_40Sequences` (`sga_hash_table_oracle.jsonl.gz`), `HashTable_ClearKeepsBucketCount_InsertAfterEraseReusesTombstone`, `AssembleSgaAsqg_HashOrder_EqualsRealSgaAssemble_ByteForByte` (`sga_assemble_real_oracle.jsonl.gz`: 23 real assemblies, contigs / variants / graph byte-equal), `AssembleSgaAsqg_IdOrder_DiffersFromRealSga_ButNotInContigSet`, `AssembleSgaAsqg_RejectsNegativeRounds`. MCP: `AssembleSgaAsqgTests` (real 5-contig output in hash order, id-order control, default trim removes 160-base contigs, empty / malformed ASQG), `ToolRegistrationContractTests` (+ `assemble_sga_asqg`). Evidence: `docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md` R13.

## R16-WP16 tests (2026-12-21): the default of `AssembleStringGraph` is the real SGA pipeline (F1500-F1509; B13, B14, A23-11 f)

`SequenceAssembler_SgaPipeline_R16WP16_Tests` (corpora `sga_pipeline_real_oracle.jsonl.gz`: 57 raw read sets with the real sga 0.10.15 `reads.pp.asqg`, `-contigs.fa`, `-variants.fa`, `-graph.asqg`; `sga_filter_real_oracle.jsonl.gz`: 36 read sets with the real `sga filter -t 1` output):
`SgaOverlapAsqg_EqualsRealSgaOverlap_RecordForRecord` (header, `VT ... SS`, every `ED` in the real record order; exact and `-e` inexact; reads dropped by preprocess; substring reads),
`AssembleStringGraph_Default_EqualsRealSga_PreprocessOverlapAssemble` (contigs / variants / graph byte-equal; default `AssembleStringGraph` = `AssembleSgaStringGraph`), `SgaPreprocess_UppercasesAndDropsShortAndAmbiguousReads_KeepsIdsAndOrder`,
`SgaOverlapAsqg_SmallKnownCase_HeaderVertexAndEdgeRecords` (hand-derived `ED` fields, ordinal id rule, reverse-complement `isReverse`), `FindOverlapsFmIndex_Inexact_ReverseComplementContainmentIsFoundFromBothQueryStrands` (F1500),
`FindOverlapsFmIndex_Hits_ListEveryBlockEntryInOrder_ReadShorterThanMinOverlapIsSkipped`, `AssembleStringGraph_DefaultLayoutIsSga_ExplicitCompactUnitigKeepsTheOldRoute`, `AssembleStringGraph_SingleStrandAndGapped_FallBackToCompactUnitig_ExplicitSgaThrows`,
`AssembleStringGraph_SgaRoute_OptionsWithoutAnSgaSwitch_MustKeepTheirDefaults`, `AssembleStringGraph_SgaRoute_ReadIds_AreTheVertexKeys_AndAreValidated`, `AssembleStringGraph_SgaRoute_EmptyShortAndAmbiguousInputs`, `AssembleStringGraph_SgaRoute_SummaryAndStats`,
`SgaFilterReads_EqualsRealSgaFilter_OneThread_PassedAndDiscardedIds` (B14: kept / discarded reads and discard order of the one-thread real filter), `ProcessSgaAsqg_DefaultVertexOrder_IsTheSgaHashOrder_AscendingIdOrderIsExplicit`.
Fuzz (`AssemblyStringGraphFuzzTests`): `AssembleStringGraph_SgaRoute_RandomReadSets_NeverThrow_Deterministic_WellFormed`, `AssembleStringGraph_SgaRoute_ErrorFreeReads_EveryContigOccursInTheGenome`; the earlier fuzz and unit tests of the compact route run with `Layout = CompactUnitig`.
Re-baselined (default flip): `SequenceAssembler_StringGraph_Tests`, `_StringGraphVisitors_Tests`, `_FmIndex_Tests`, `_ReferenceDefaults_Tests` (the compact route is explicit, `AssembleStringGraph_Defaults_AreSgaOverlap45Exact_NoContigFilter` tests the default SGA route),
`SequenceAssembler_AssemblersRealBinary_R10WP8_Tests.StringGraph_Contigs_EqualRealSgaAssemble` (default route, 4 cases). MCP (`Seqeron.Mcp.Alignment.Tests`): `AssembleStringGraph_DefaultLayoutIsSga_ReturnsContigIdsAndVariantsLikeTheRealProgram`,
`AssembleStringGraph_SingleStrandAndGapped_AreCompactUnitig_ExplicitSgaThrows_BadLayoutThrows`, `AssembleStringGraph_SgaLayout_ReadIdsAreTheHashKeys`; the compact-route MCP tests pass `layout: "compact-unitig"`.
`SequenceAssembler_FmIndex_Tests.Oracle_AllCases_Match` runs on the regenerated `sga_fmindex_oracle.jsonl.gz` (F1500: the Python transcription had the swapped-argument termination too; `ident` of two inexact cases changes, everything else is identical). The `sga rmdup` step the pipeline runs where the real `sga overlap` exits on a substring read is exercised by `AssembleStringGraph_SgaRoute_ErrorFreeReads_EveryContigOccursInTheGenome` (asserts that it happens and that every contig still occurs in the genome).
Tests that lock the earlier vertex order now pass `HashOrder: false` / `hashOrder: false` (ascending id order, the Python models of R6-R8 and the ASQG oracle): `SequenceAssembler_StringGraphRemodel_R6WP2_Tests`, `_SgaSimplify_R8WP2_Tests`, `_SgaVariants_Tests`, `_Asqg_R7WP3_Tests`, `AssemblyR6Wp2FuzzTests`, `AssemblyR8Wp2FuzzTests`, MCP `ProcessSgaStringGraph_Binding_DelegatesToCore_AndRejectsNull`.
Real-binary evidence outside the stored corpora (not re-runnable offline): 520 generated assemblies, ASQG byte-equal 520/520, contigs / variants / graph byte-equal on all 446 without a heap-order-sensitive bubble (462/520 overall); 80 `sga filter -t 1` read sets byte-equal (Evidence R16-WP16).

## R24c tests (F2265)

- `SequenceAssembler_SgaHashOrder_R13_Tests.ProcessSga_Defaults_EqualRealSgaAssemble_OnEveryCase` (23 real assemblies).
- MCP `AssembleSgaAsqgTests.ProcessSgaAsqg_Defaults_AreThoseOfSgaAssemble`.
- Tests of the graph primitives (`_StringGraphRemodel_R6WP2_`, `_SgaSimplify_R8WP2_`, `_SgaVariants_`, `_Asqg_R7WP3_`, fuzz R6/R8, MCP SGA tool tests) select `GraphPrimitives` / `fullAssemble: false` explicitly; their expectations are unchanged.

## R32d additions

| Test | Asserts |
|------|---------|
| `SgaPreprocess_EqualsRealSgaPreprocess` | 300 real `sga preprocess` runs (primer, dust, -q, -f, -h, -m): ids, sequences, qualities equal |
| `PrimerCheck_IsOnByDefault_AlsoInAssembleStringGraph` | primer-like read dropped by default, kept with the check off |
| `SgaPreprocess_InvalidInput_Throws` | quality length / range, negative switches, NaN threshold |
| `CleanStringGraph_ContainedReads_AreRemovedWithTheirEdges` (MCP) | containment removal before the clean-up |

## R33b: remaining `sga preprocess` options and `sga_overlap_asqg`

`SequenceAssembler_SgaPreprocessOptions_R33b_Tests`: `SgaPreprocess_AllOptions_EqualsRealSgaPreprocess` (600 real sga 0.10.15 runs: `-p 0/1/2`, orphans, `--phred64`, `--suffix`, `--discard-quality`, `-r/-c`, GC filter, `--permute-ambiguous`, `-s`, `--seed`; ids, sequences and qualities of both outputs equal), `GlibcRandom_SeedOne_IsTheCSequence`, `AdapterRemoval_CutsFirstForwardOccurrence_ElseReverse_WithQualities`, `Paired_EqualIds_GetSuffixAndMateNumbers_FailedMateMakesAnOrphan`, `SingleEnd_PermuteGcPhred64DiscardQuality`. MCP: `SgaPreprocess_PairedModes_OrphansAndRemainingOptions`, `SgaOverlapAsqg_ReadsToAsqg_FeedsSgaAssemble`.

## R35b: the other SGA programs

`SequenceAssembler_SgaTools_R35b_Tests` (Genomics): frozen real-program rows `sga_r35b_tools_real_oracle.jsonl.gz` (rmdup, fm-merge, correct with all three algorithms, byte equal) and `sga_r35b_scaffold_real_oracle.jsonl.gz` (scaffold then scaffold2fasta, byte equal); `sga preqc` JSON rows `sga_r35b_preqc_real_oracle.jsonl.gz` (full, `--simple`, `--diploid-reference-mode`); the string order of `rmdup` duplicate indices; argument and malformed-input errors; the `std::unordered_map` order model. `SequenceAssembler_VelvetFiles_R15b_Tests.Cleanup_DropsOnlyTheFilesVelvetgRemoves`. `SgaToolsR35bTests` (MCP): the five tools.

## B10 p12: repeat-rich reads with `-e` (F4370)

`SequenceAssembler_SgaRepeatSeeds_Tests`: the five-read reproducer (values of real `sga rmdup -e 0.1`), 12 `rmdup -e` sets and 12 `overlap -m -e` sets (`sga_repeat_seeds_real_oracle.jsonl.gz`, real sga 0.10.15; every row differed before the fix). Invariant: output equals the program byte for byte (VT and ED records for the ASQG).

## B10 p25: `sga gapfill`

`SequenceAssembler_SgaGapFill_Tests` (Genomics): `SgaGapFill_EqualsRealSga` (61 frozen real sga 0.10.15 rows, `sga_gapfill_real_oracle.jsonl.gz`: output file, the seven printed counters and the `std::out_of_range` abort; every counter and the abort occur), `SgaGapFill_ClosesAGapWithTheSequenceOfTheReads`, `SgaGapFill_KeepsAGapThatHasNoLeftAnchor_AndReadsFastq`, `SgaGapFill_StopsAtARecordWithoutSequence_AndDropsAnUnterminatedLine`, `SgaGapFill_RejectsBadInput`. MCP: `SgaGapFillToolTests` (value, counters, argument errors).

`SequenceAssembler_SgaBamTools_Tests` (Genomics): `SgaAStat_EqualsRealScript` and `SgaBamToDe_EqualsRealScript` (53 frozen rows of the real scripts, `sga_bamtools_real_oracle.jsonl.gz`: standard output of `sga-astat`; `.de` and `.hist` of `sga-bam2de`), `SgaAStat_ValuesOfOneContig`, `SgaBamTools_RejectBadInput`. MCP: `SgaBamToolsToolTests` (values; bam2de output fed to `sga_scaffold`).

`SequenceAssembler_SgaFilterBam_Tests` (Genomics): `SgaFilterBam_EqualsRealSga` (65 frozen rows of real sga 0.10.15, `sga_filterbam_real_oracle.jsonl.gz`: decompressed output BAM, counter lines, aborts), `SgaFilterBam_AppliesTheFiltersOfTheProgram`, `SgaFilterBam_WithAGraph_KeepsOnlyShortPairs`, `SgaFilterBam_RewritesTheHeaderAsBamTools`, `SgaFilterBam_RejectsWhatTheProgramRejects`, `ReadRaw_WriteRaw_KeepsTheRecordBlocks`. MCP: `SgaFilterBamToolTests`.

## B10 P31: FASTQ records of `sga filter`

- `SequenceAssembler_UnnamedReadSeed_Tests.SgaFilterReads_FastqInput_WritesFastqWithQualities_AsSga`: pass and discard text equal to sga 0.10.15.
- MCP `Audit22bToolTests.SgaFilterReads_Quality_WritesFastq`.

## B10 p29: adjacency order of `--resolve-small` (F5804)

`SequenceAssembler_SpadesSgaAudit22_F5800_Tests.SgaAssemble_ResolveSmallRepeats_KeepsTheAdjacencyOrderWithoutTransitiveReduction`: four reads, four overlaps, `sga assemble -x 0 -l 150 -b 0 -r 20`; the `-graph.asqg` records (without the header) and contigs of the real sga 0.10.15. Fails on the previous code (edge records in the order of a length sort).

## B10 p34: `--transitive-reduction` and `--dust-threshold` (`SequenceAssembler_SgaTransitiveDust_P34_Tests`)

- `AssembleSgaAsqg_TransitiveReduction_EqualsRealSga`: contigs, variants and graph text equal to real sga 0.10.15 on 40 frozen cases, with and (contigs) without the switch.
- `ProcessSgaAsqg_TransitiveReduction_RemovesTheImpliedEdgeAndClearsTheFlag`: a-b-c triangle loses a-c and its twin; `TE:i:0`.
- `ProcessSgaAsqg_TransitiveReductionWithContainments_Throws`: the visitor's containment-free precondition.
- `SgaPreprocess_DustThresholdGiven_SwitchesTheFilterOnAsSga`: a given threshold filters without `DustFilter`, as the program (8 cases).

## B10 P37

- Documented compact-unitig example (`minTipLength: 0`) runs on the real server via `tools/review/oracles/B10/mcp_doc_examples.py`.
