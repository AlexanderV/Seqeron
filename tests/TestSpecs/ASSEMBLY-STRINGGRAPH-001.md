# Test Specification: ASSEMBLY-STRINGGRAPH-001

**Test Unit ID:** ASSEMBLY-STRINGGRAPH-001
**Area:** Assembly
**Algorithm:** String-graph assembly (containment removal, Myers transitive reduction, tip / simple-bubble removal, unitig layout)
**Status:** ☑ Complete (R1-WP19)
**Last Updated:** 2026-12-03

## 1. Evidence Summary

| # | Source | Rank | Reference |
|---|--------|------|-----------|
| 1 | Myers EW (2005), The fragment assembly string graph, Bioinformatics 21 Suppl 2:ii79 (not opened; via SGA source) | 1 | https://doi.org/10.1093/bioinformatics/bti1114 |
| 2 | Simpson & Durbin (2012), Genome Res 22:549 | 1 | https://doi.org/10.1101/gr.126953.111 |
| 3 | SGA `SGVisitors.cpp` (`SGTransitiveReductionVisitor`, `SGTrimVisitor`, `SGSmoothingVisitor`), `SGSearch.cpp`, `assemble.cpp` | 2 | https://github.com/jts/sga (read 2026-12-03) |

Evidence file: docs/Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md. Algorithm doc: docs/algorithms/Assembly/String_Graph_Assembly.md.
Oracle: tools/review/oracles/B10/string_graph_oracle.py (data TestData/StringGraph/*.jsonl).

## 2. Test Classes and Tests

`SequenceAssembler_StringGraph_Tests` (Unit/Alignment), `AssemblyStringGraphFuzzTests` (Fuzzing), `AssembleStringGraphTests` (Mcp.Alignment.Tests).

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
| MCP: `AssembleStringGraph_DefaultIsDoubleStranded_AndDelegatesToTheCore`, `_ReportsTransitiveReduction`, `_ScoringOptionsWithoutIndels_Throw`, `_NullReads_GivesEmptyResult` | wrapper delegation |

## 3. Assumptions
- Edge-length ties in the reduction are ordered by target node (SGA leaves them unspecified); the oracle uses the same order.
- Tip removal is opt-in; SGA default 300 not adopted (would remove short genome ends).
