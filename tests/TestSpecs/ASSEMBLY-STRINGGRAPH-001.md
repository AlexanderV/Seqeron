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
| 2 | Simpson & Durbin (2012), Genome Res 22:549 | 1 | https://doi.org/10.1101/gr.126953.111 |
| 3 | SGA `SGVisitors.cpp` (`SGTransitiveReductionVisitor`, `SGTrimVisitor`, `SGSmoothingVisitor`), `SGSearch.cpp`, `assemble.cpp` | 2 | https://github.com/jts/sga (read 2026-12-03) |

Evidence file: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md. Algorithm doc: docs/algorithms/Assembly/String_Graph_Assembly.md.
Oracle: tools/review/oracles/B10/string_graph_oracle.py (data TestData/StringGraph/*.jsonl).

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
