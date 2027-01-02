# Test Specification: ASSEMBLY-DBG-001

**Test Unit ID:** ASSEMBLY-DBG-001
**Area:** Assembly
**Algorithm:** De Bruijn graph assembly — graph construction (`BuildDeBruijnGraph`), maximal non-branching paths (`FindMaximalNonBranchingPaths`) and unitig contigs (`AssembleDeBruijn`)
**Status:** ☑ Validated (ASSEMBLY-DBG-001, 2026-06-15)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-25 (B10 re-validation, see §8)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Langmead B. "De Bruijn Graph assembly" (JHU lecture notes) | 3 | https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_dbg.pdf | 2026-06-13 |
| 2 | Jones NC, Pevzner PA. 2004. *An Introduction to Bioinformatics Algorithms*, MIT Press (Theorems 8.1, 8.2; §8.8-8.9) | 1 | https://eclass.uoa.gr/modules/document/file.php/NURS565/BioinformaticsAlgsBook.pdf | 2026-06-13 |
| 3 | Compeau PEC, Pevzner PA, Tesler G. 2011. How to apply de Bruijn graphs to genome assembly. *Nat Biotechnol* 29:987-991 | 1 | https://doi.org/10.1038/nbt.2023 | 2026-06-13 |
| 4 | Compeau P, Pevzner P. *Bioinformatics Algorithms* ch.3 — Rosalind BA3K, BA3M | 1 | https://rosalind.info/problems/ba3k/ , https://rosalind.info/problems/ba3m/ | 2026-11-25 |
| 5 | Zerbino DR, Birney E. 2008. Velvet. *Genome Res* 18:821-829 | 1 | https://doi.org/10.1101/gr.074492.107 | 2026-11-25 |

### 1.2 Key Evidence Points

1. Nodes are (k-1)-mers; each input k-mer is a directed edge from its prefix (left k-1-mer) to its suffix (right k-1-mer); repeated k-mers create multiedges — Langmead DBG p.5-9.
2. Construction iterates `i in [0, len(read)-(k-1))`, `kmer = read[i:i+k]`, edge `read[i:i+k-1] → read[i+1:i+k]`; reads shorter than k contribute no edges — Langmead DBG p.16.
3. Contigs = strings spelled by the maximal non-branching paths of the de Bruijn graph, plus isolated cycles (BA3K, BA3M); a single Eulerian walk fails on real data with coverage gaps (BA3K; Langmead p.24-28).
4. Read data: the graph is built from k-mers, not reads — redundancy adds no nodes/edges (Velvet); each k-mer may be recorded with its reverse complement (Velvet, option).
5. Reconstruction spells the walk: `path[0] + concat(node[-1] for node in path[1:])` — Langmead DBG p.18-19.
6. Oracle values (BA3M pseudocode + Velvet merge rule, agreeing): see Evidence "Re-validation 2026-11-25" table.

### 1.3 Documented Corner Cases

- Repeats ≥ k-1 create shared nodes joining cycles ⇒ multiple Eulerian walks, only one is the true genome (Langmead p.21); a repeat unresolvable at small k may be resolvable at larger k (p.22).
- Coverage gaps disconnect the graph ⇒ multiple contigs (p.24-25); coverage excess / errors make the graph non-Eulerian (p.26-27).
- A read shorter than k yields no k-mers (p.16).

### 1.4 Known Failure Modes / Pitfalls

1. Non-unique Eulerian walk when a (k-1)-mer repeats — reconstruction may not equal the source genome (Langmead p.21-22).
2. Disconnected / unbalanced graph from real (errored, uneven-coverage) data has no single Eulerian walk — Langmead p.24-27; Jones & Pevzner Theorem 8.2.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `BuildDeBruijnGraph(reads, k)` | SequenceAssembler | Canonical | (k-1)-mer multigraph adjacency; node/edge correctness |
| `AssembleDeBruijn(reads, parameters[, includeReverseComplement])` | SequenceAssembler | Canonical | unitig contigs over distinct k-mers + stats |
| `FindMaximalNonBranchingPaths(graph)` | SequenceAssembler | Canonical | BA3M |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-01 | Every emitted graph edge goes from a (k-1)-mer prefix to the (k-1)-mer suffix of some input k-mer | Yes | Langmead DBG p.6-7 |
| INV-02 | The total number of directed edges equals the total number of k-mers chopped from all reads (multigraph; repeats counted) | Yes | Langmead DBG p.7-8 |
| INV-03 | A read of length < k contributes zero edges | Yes | Langmead DBG p.16 |
| INV-04 | A sequence without a repeated (k-1)-mer (any coverage of it) assembles to exactly one contig equal to it | Yes | BA3M; Velvet |
| INV-05 | Every distinct input k-mer lies in exactly one contig; no contig contains a foreign k-mer | Yes | BA3M; Chikhi 2016 |
| INV-06 | Result statistics are consistent: `TotalLength` = sum of contig lengths, `LongestContig` = max contig length | Yes | definition (mirrors `AssembleOLC`) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | BuildDeBruijnGraph AAABBBA | k=3 graph of `AAABBBA` | Nodes `{AA,AB,BB,BA}`; edges `AA→AA, AA→AB, AB→BB, BB→BB, BB→BA` (5 edges) | Langmead DBG p.5-11 |
| M2 | BuildDeBruijnGraph multiedge | k=3 graph of `AAABBBBA` | Two `BB→BB` edges (multiedge); 6 edges total | Langmead DBG p.8 |
| M3 | BuildDeBruijnGraph edge count | edges == #k-mers (INV-02) for `AAABBBA` | 5 edges == (7-3+1)=5 k-mers | Langmead DBG p.7 |
| M4 | AssembleDeBruijn AAABBBA | k=3, single read `AAABBBA` | one contig `AAABBBA` | Langmead DBG p.11 |
| M5 | AssembleDeBruijn a_long… | k=5, `a_long_long_long_time` | one contig `a_long_long_long_time` | Langmead DBG p.18 |
| M6 | AssembleDeBruijn to_every k=4 | k=4, `to_every_thing_turn_turn_turn_there_is_a_season` | one contig == input | Langmead DBG p.19, p.22 |
| M7 | AssembleDeBruijn DNA unique | k=4, `ATGGCGTGCA` | one contig `ATGGCGTGCA` | construction+spelling rule, p.18 |
| M8 | Empty reads | `AssembleDeBruijn([])` | empty `AssemblyResult` (0 contigs/reads/length) | ASSUMPTION-2 |
| M9 | Null reads | `AssembleDeBruijn(null)` | empty result, no exception | contract (mirrors OLC) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Read shorter than k | `BuildDeBruijnGraph(["AC"], 5)` | empty graph (INV-03) | Langmead p.16; ASSUMPTION-3 |
| S2 | Empty graph build | `BuildDeBruijnGraph([], 3)` | empty graph | trivial identity |
| S3 | INV-05 substring | each input k-mer of `ATGGCGTGCA` (k=4) is a substring of the reconstructed contig | all true | Langmead p.7, p.18 |
| S4 | Stats consistency | `AssembleDeBruijn` on `a_long…` (k=5): TotalLength == contig length, LongestContig == that length | INV-06 holds | definition |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Repeat → branch node | `to_every…` graph at k=3 | some node has out-degree ≥ 2 (branching ⇒ multiple Eulerian walks) | Langmead DBG p.21-22 |
| C2 | Property: edges == #kmers | random-free deterministic multi-read set; |edges| equals total chopped k-mers (INV-02) | equality holds | Langmead p.7 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing test file targets `AssembleDeBruijn` or `BuildDeBruijnGraph`. The sibling `SequenceAssembler_AssembleOLC_Tests.cs` covers only the OLC methods (ASSEMBLY-OLC-001). The DBG methods existed in `SequenceAssembler.cs` (`AssembleDeBruijn`, private `BuildDeBruijnGraph`/`FindContigs`/`TraceContig`) but were untested.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new |
| M2 | ❌ Missing | new |
| M3 | ❌ Missing | new |
| M4 | ❌ Missing | new |
| M5 | ❌ Missing | new |
| M6 | ❌ Missing | new |
| M7 | ❌ Missing | new |
| M8 | ❌ Missing | new |
| M9 | ❌ Missing | new |
| S1 | ❌ Missing | new |
| S2 | ❌ Missing | new |
| S3 | ❌ Missing | new |
| S4 | ❌ Missing | new |
| C1 | ❌ Missing | new |
| C2 | ❌ Missing | new |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssembler_AssembleDeBruijn_Tests.cs` — all M/S/C cases above.
- **Remove:** none (no prior DBG tests exist).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `SequenceAssembler_AssembleDeBruijn_Tests.cs` | canonical DBG fixture | 15 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented graph node/edge assertion | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented multiedge assertion | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented edge-count == #kmers | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented AAABBBA reconstruction | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented a_long… reconstruction | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented to_every… k=4 reconstruction | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented ATGGCGTGCA reconstruction | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented empty-reads result | ✅ Done |
| 9 | M9 | ❌ Missing | Implemented null-reads result | ✅ Done |
| 10 | S1 | ❌ Missing | Implemented read<k empty graph | ✅ Done |
| 11 | S2 | ❌ Missing | Implemented empty-reads empty graph | ✅ Done |
| 12 | S3 | ❌ Missing | Implemented INV-05 substring property | ✅ Done |
| 13 | S4 | ❌ Missing | Implemented stats consistency | ✅ Done |
| 14 | C1 | ❌ Missing | Implemented repeat→branch-node structural assertion | ✅ Done |
| 15 | C2 | ❌ Missing | Implemented edges==#kmers property | ✅ Done |

**Total items:** 15
**✅ Done:** 15 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `BuildDeBruijnGraph_AaabbbaK3_ProducesExpectedNodesAndEdges` |
| M2 | ✅ Covered | `BuildDeBruijnGraph_RepeatedKmer_ProducesMultiedge` |
| M3 | ✅ Covered | `BuildDeBruijnGraph_EdgeCount_EqualsNumberOfKmers` |
| M4 | ✅ Covered | `AssembleDeBruijn_Aaabbba_EmitsMaximalNonBranchingPaths` |
| M5 | ✅ Covered | `AssembleDeBruijn_ALongRepeat_SplitsAtRepeatBranches` |
| M6 | ✅ Covered | `AssembleDeBruijn_ToEveryK4_SplitsAtTurnRepeat` |
| M7 | ✅ Covered | `AssembleDeBruijn_DnaUniqueWalk_ReconstructsInput` |
| M8 | ✅ Covered | `AssembleDeBruijn_EmptyReads_ReturnsEmptyResult` |
| M9 | ✅ Covered | `AssembleDeBruijn_NullReads_ReturnsEmptyResult` |
| S1 | ✅ Covered | `BuildDeBruijnGraph_ReadShorterThanK_ProducesEmptyGraph` |
| S2 | ✅ Covered | `BuildDeBruijnGraph_EmptyReads_ProducesEmptyGraph` |
| S3 | ✅ Covered | `AssembleDeBruijn_DnaUniqueWalk_EveryKmerIsSubstringOfContig` |
| S4 | ✅ Covered | `AssembleDeBruijn_ALongRepeat_StatisticsAreConsistent` |
| C1 | ✅ Covered | `BuildDeBruijnGraph_ToEveryK3_HasBranchNode` |
| C2 | ✅ Covered | `BuildDeBruijnGraph_MultiRead_EdgeCountEqualsKmerCount` |

### 5.7 Validation Addendum (ASSEMBLY-DBG-001, 2026-06-15)

Validation added three tests (historical 2026-06-15 text; the Eulerian/Hierholzer wording below is superseded by section 8, the code spells maximal non-branching paths, `SequenceAssembler.cs` `FindMaximalNonBranchingPaths`) for documented Stage-A branches that the original fixture
(17 tests) left untested. Values were re-derived from the fetched Langmead PDF + an
independent Hierholzer reference (superseded: the current oracle is the unitig/BA3M reference, section 8), not from the implementation's output:

| Test | Branch covered | Expected value | Source |
|------|----------------|----------------|--------|
| `AssembleDeBruijn_DisconnectedGraph_OneContigPerComponent` | weakly-connected components → one contig each | `{ATGGCGTGCA, GATTACAGGTC}` (reads share no 3-mer; each unique-walk) | Langmead DBG p.24; algorithm step 3-4 |
| `AssembleDeBruijn_MinContigLength_FiltersShortContigs` | `MinContigLength` discard filter | only `GATTACAGGTC` survives at MinContigLength=11 | contract §3.1 |
| `BuildDeBruijnGraph_NullReads_ProducesEmptyGraph` | null-reads guard | empty graph, no exception | contract §3.3 |

Fixture count after validation: **20** (17 prior + 3). Full unfiltered suite: 6497 passed, 0 failed.

---

## 6. Assumption Register

**Total assumptions:** 3

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | ~~Walk-selection among multiple Eulerian walks is unspecified; exact reconstruction asserted only on unique-walk inputs~~ (withdrawn, section 8: unitig sets asserted) | M4-M7, C1 (C1 asserts the branching structure, not a specific walk) |
| 2 | Empty/null reads → empty result | M8, M9 |
| 3 | Read shorter than k contributes no k-mers | S1 |

---

## 7. Open Questions / Decisions

1. **Decision:** `BuildDeBruijnGraph` is promoted from private to public (per the unit's Methods table listing it as a tested method) returning the (k-1)-mer adjacency multigraph.
2. **Decision (SUPERSEDED by section 8: the Eulerian reconstruction was replaced by maximal non-branching paths / unitigs, `FindMaximalNonBranchingPaths`):** the prior `AssembleDeBruijn` (greedy non-branching-stretch tracer via `FindContigs`/`TraceContig`) did not compute an Eulerian walk and could not reconstruct the published examples (e.g. `a_long_long_long_time`). It is replaced by an Eulerian-path (Hierholzer) reconstruction conforming to Langmead p.18 / J&P Theorem 8.2. The checklist text ("Find Eulerian paths / contigs") is consistent with this correction.

---

## 8. Re-validation 2026-11-25 (review campaign B10)

**Stage A:** FAIL-fixed — the description (one Eulerian walk per component over every k-mer
occurrence) is the String Reconstruction model, not contig assembly from reads. Corrected to
BA3K/BA3M contigs over distinct k-mers (Velvet). **Stage B:** FAIL-fixed (F-DBG-1 duplicate /
overlapping reads produced chimeric contigs; F-DBG-2 null parameters threw instead of using
`DefaultParameters`). Rows M4-M6 and C-rows now assert the oracle unitig sets; the Eulerian
exact-reconstruction expectations (Assumption 1) are withdrawn.

| Test | Expected | Source |
|------|----------|--------|
| `AssembleDeBruijn_Aaabbba_EmitsMaximalNonBranchingPaths` | `AAA, AABB, BBA, BBB` | BA3M + oracle |
| `AssembleDeBruijn_ALongRepeat_SplitsAtRepeatBranches` | `A_LON, ONG_LON, ONG_TIME, _LONG_` | oracle |
| `AssembleDeBruijn_ToEveryK4_SplitsAtTurnRepeat` | 6 unitigs | oracle |
| `AssembleDeBruijn_OverlappingReads_AssembleIntoGenome` | `ATGGCGTGCA` | Velvet + oracle (F-DBG-1) |
| `AssembleDeBruijn_DuplicateReads_DoNotDoubleTheGenome` | `ACGT` | F-DBG-1 |
| `AssembleDeBruijn_SharedKmersAcrossReads_CountedOnce` | `AAA, AABB, BBB, BBC` | F-DBG-1 |
| `AssembleDeBruijn_IsolatedCycle_IsEmitted` | `ACGTTACG` | BA3M |
| `AssembleDeBruijn_LoopThroughBranchNode_EmittedAsPath` | `ACGTACGT, ACGTTTT, TTTTT` | oracle |
| `AssembleDeBruijn_ToEveryK3_ContigsPartitionTheKmerSet` | INV-05 | BA3M |
| `AssembleDeBruijn_MixedCaseReads_JoinCaseInsensitively` | `ATGGCGTGCA` | CountKmersSpan |
| `AssembleDeBruijn_ReadShorterThanK_IsSkipped` | `ATGGCGTGCA`, TotalReads 2 | INV-03 |
| `AssembleDeBruijn_ReverseComplementOption_*` (2) | `GATTACAGGTCCTTA` | Velvet + oracle |
| `AssembleDeBruijn_NullParameters_UseDocumentedDefaults` | 120-bp genome; 99-bp read filtered | F-DBG-2 |
| `AssembleDeBruijn_KmerSizeBelowTwo_Throws` (3 cases) | `ArgumentOutOfRangeException` | k ≥ 2 |
| `AssembleDeBruijn_ReadOrder_DoesNotChangeContigs` | INV-07 | distinct sorted k-mer set |
| `FindMaximalNonBranchingPaths_Ba3mSample` | `1->2->3, 3->4, 3->5, 6->7->6` | Rosalind BA3M |
| `FindMaximalNonBranchingPaths_Ba3kSample_OverKmerMultigraph` | `AGA ATG ATG CAT GAT TGGA TGT` | Rosalind BA3K |
| `FindMaximalNonBranchingPaths_EmptyGraph_NoPaths`, `_NullGraph_Throws` | contract | — |

Fuzz (`AssemblyDeBruijnFuzzTests`): worked example, identical-reads (now exact for every copy
count), tandem-repeat cycle (`ACACA`), permutation invariance, and new
`AssembleDeBruijn_RandomReads_ContigsPartitionDistinctKmers` (INV-05, 600 trials).
MCP (`Seqeron.Mcp.Alignment.Tests/AssembleDeBruijnTests`): 4 tests incl. new
`includeReverseComplement` parameter.

## R1-WP1 addendum (2026-11-25): ASCII fold / span k-mers (A15-7)

`SequenceAssembler` private `char.ToUpperInvariant` folds -> `SequenceCase.ToUpperAscii`; `BuildDeBruijnGraph` / `SpellStrandPairsOnce` use `KmerEnumerator` + span dictionary lookups; `ReverseComplement` checks the `TryGetReverseComplement` result. New tests in `Unit/Alignment/SequenceAssembler_AsciiFold_Tests.cs`:

| Test | Locks |
|---|---|
| `ComputeConsensus_LongS_IsNotCountedAsAsciiS` | Biopython `dumb_consensus`: S, U+017F, s -> 2/3 < 0.7 -> N; threshold 0.5 -> S |
| `MergeContigs_ResolveConflicts_LongSDiffersFromS_BestQualityDecides` | EMBOSS merger quality windows: "A\u017F"+"ST" -> "AST" |
| `Scaffold_NegativeGap_LongSOverlapDisagrees_WritesUnknownGap` / `..._LowerCaseOverlapAgrees_Collapsed` | ABySS agreement ignoring ASCII case only; AGP unknown gap 100 |
| `BuildDeBruijnGraph_NonAsciiLetter_KeptVerbatim_SharedPrefixNodeAccumulates` | node/edge multimap unchanged by the span path |
| `AssembleDeBruijn_BothStrands_NonAsciiLetter_IsReadAsA_StrandPairEmittedOnce` | strand-pair emission unchanged |

## R1-WP4 addendum (2026-11-25): double-strand default (A2-4) and Velvet non-ACGT rule (A2-5)

`AssembleDeBruijn` is double-stranded by default (Velvet) and reads every non-ACGT symbol as A (Velvet `velvetifySequence` + `writeNucleotide`). Oracle: `tools/review/oracles/B10/wp4_oracle.py` (two independent constructions, BA3M and Velvet node-centric; 7 seeds x 1500 random cases incl. even/odd k, both strand modes, N/IUPAC/U/lower-case noise, isolated cycles compared as rotation classes) equals the C# output.

| Test | Locks |
|------|-------|
| `AssembleDeBruijn_Default_IsDoubleStranded` | default = `includeReverseComplement: true`; `false` stays reachable (BA3M single strand) |
| `AssembleDeBruijn_Default_ReverseComplementedReadsGiveTheSameContigs` | strand symmetry; palindromic 4-mer TGCA joins the strand with its reverse complement (oracle `ATGGCGTGCACGCCAT`) |
| `AssembleDeBruijn_Default_RepeatReadsJoinWithReverseComplementUnitigs` | oracle `AAAAA, AAAACGT, ACGTACGT` |
| `AssembleDeBruijn_Default_AssembledReadsCountsEitherStrand` | `AssembledReads` on folded reads, either strand |
| `AssembleDeBruijn_NonAcgtSymbols_AreReadAsA` / `..._NonAsciiSymbol_IsReadAsA` / `..._NonAcgtAndLowerCase_ShareKmersWithTheAFoldedRead` | N, R/Y/U, other symbols, lower case, U+017F -> A |
| `AssemblyProperties.Dbg_DoubleStrandedDefault_IsStrandSymmetric` (property) | contigs(reads) = contigs(reverse-complemented reads), odd k |
| MCP `AssembleDeBruijn_DefaultIsDoubleStranded_AndFalseIsReachable`, `AssembleDeBruijn_NonAcgtSymbols_AreReadAsA` | wrapper default true; Velvet read rule |

Tests that lock the single-strand BA3K/BA3M oracle values now pass `includeReverseComplement: false` explicitly (`SingleStrand` helper in `SequenceAssembler_AssembleDeBruijn_Tests`, `AssemblyDeBruijnFuzzTests`, `AssemblyProperties.Dbg`; `AssembleDeBruijn_AssembledReads_CountsReadsWithAKmerInAReportedContig`). The Langmead/Rosalind text examples (`AAABBBA`, `a_long_long_long_time`, `to_every...`, `AAABBB/AABBBC`) are not DNA, so they are asserted through `BuildDeBruijnGraph` + `FindMaximalNonBranchingPaths` (`TextUnitigs` helper, same oracle values) and DNA analogues (B -> C) through the assembler; MCP examples likewise (`AAACCC`, `AACCCG`).

## R1-WP5 addendum (2026-12-02): Velvet tip clipping (A2-2) and coverage cut-off (A2-1)

New parameters of `AssembleDeBruijn`: `clipTips` (default true, Velvet `clipTips_pg` + `clipTipsHard`), `minTipLength` (k-mers, 0 = 2k), `coverageCutoff` (Velvet `-cov_cutoff`, integer quotient total coverage / length), `autoCoverageCutoff` (`estimated_cov / 2`). Implementation `SequenceAssembler.DeBruijnCleaning.cs`; oracle `tools/review/oracles/B10/wp5_oracle.py`. Tests that locked textbook (unclipped) unitigs now pass `clipTips: false` explicitly.

| ID | Test (SequenceAssembler_AssembleDeBruijn_Tests unless noted) | Locks |
|----|------|-------|
| R5-1 | `AssembleDeBruijn_TipClipping_IsOnByDefault_AndRemovesTheErroneousTip` | default clipping returns the 50-nt genome; `clipTips:false` keeps the tip |
| R5-2 | `AssembleDeBruijn_TipClipping_SingleStrandModel`, `_TipClipping_CleanReadsAreUnchanged` | single-strand model; error-free reads unchanged |
| R5-3 | `AssembleDeBruijn_MinTipLength_IsInKmers_AndALengthEqualToTheCutoffIsNotATip` | `total >= cutoff` is not a tip |
| R5-4 | `AssembleDeBruijn_IsolatedSnippetShorterThanTwoK_IsRemoved_UnlessItsLengthReachesTheCutoff` | `clipTipsHard` removes isolated unitigs < 2k |
| R5-5 | `AssembleDeBruijn_CoverageCutoff_UsesTheIntegerQuotient` (cases), `_CountsBothStrandsOfADoubleStrandedRead`, `_RemovesTheLowCoverageBranchThenTheJoinedUnitigsMerge` | C integer division; twin coverage; re-concatenation between passes |
| R5-6 | `AssembleDeBruijn_AutoCoverageCutoff_IsHalfTheLengthWeightedMedianCoverage` | `estimated_cov / 2`, length weighted |
| R5-7 | `AssembleDeBruijn_Cleaning_SelfComplementaryUnitig_IsTwoTwinNodesJoinedByAHairpinArc`, `_InvalidCleaningParameters_Throw` | hairpin rule; argument validation |
| R5-8 | `AssembleDeBruijn_Cleaning_MatchesVelvetOracle` (15 frozen oracle cases) | differential vs oracle |
| R5-F | Fuzzing `AssembleDeBruijn_RandomCleaning_OnlyRemovesKmers_AndIsDeterministic`, `AssembleDeBruijn_PlantedTips_ClippingRecoversTheErrorFreeGenome` | cleaning only removes k-mers; planted errors recovered to the error-free genome |
| R5-M | MCP `AssembleDeBruijnTests`: `_TipClipping_IsOnByDefault_AndFalseKeepsTheTip`, `_MinTipLength_IsInKmers_AndZeroMeansTwoK`, `_CoverageCutoff_UsesIntegerQuotientOfCoverageAndLength`, `_AutoCoverageCutoff_...`, `_InvalidCleaningParameters_Throw` | binding delegates, defaults |

## R1-WP14 addendum (2026-12-03): Velvet Tour Bus bubble removal (A2-3)

New parameters of `AssembleDeBruijn`: `removeBubbles` (default **true**, Velvet `correctGraph`, run between `clipTips_pg` and `clipTipsHard`), `maxBubbleLength` (100, `-max_branch_length`), `maxBubbleDivergence` (0.2, `-max_divergence`), `maxBubbleGaps` (3, `-max_gap_count`). Implementation `SequenceAssembler.DeBruijnBubbles.cs`; oracle `tools/review/oracles/B10/wp14_oracle.py`. Tests that lock textbook (uncleaned) unitigs now pass `removeBubbles: false` together with `clipTips: false`; `AssembleDeBruijn_Cleaning_MatchesVelvetOracle` (wp5 cases, no tour bus) passes `removeBubbles: false`.

| ID | Test (SequenceAssembler_AssembleDeBruijn_Tests unless noted) | Locks |
|----|------|-------|
| R14-1 | `AssembleDeBruijn_BubbleRemoval_IsOnByDefault_AndTheLowerCoverageBranchGoes` | SNP bubble 3x/1x: default = genome contig, `removeBubbles:false` = 4 unitigs (oracle) |
| R14-2 | `AssembleDeBruijn_BubbleRemoval_KeepsTheHigherCoverageBranch` | variant at 3x wins over the genome at 1x |
| R14-3 | `AssembleDeBruijn_MaxBubbleLength_BoundsTheSumOfTheNodeLengthsAfterTheOrigin` (29/30/31/100) | `extractSequence`: branch 7 + destination 24 = 31 bp |
| R14-4 | `AssembleDeBruijn_MaxBubbleDivergence_IsOneMinusLcsOverTheLongerBranch` (0.03/0.04/0.2/0) | 1 - 30/31 = 0.0323 |
| R14-5 | `AssembleDeBruijn_MaxBubbleGaps_RequiresTheLcsToBeWithinTheGapAllowance` (0/1/3) | LCS 30 >= 31 - gaps |
| R14-6 | `_BubbleRemoval_ThreeSubstitutionsPassAtThreeGapsAndFailAtTwo`, `_RemovesASingleBaseDeletionBranch` | 1-3 substitutions, indel branch |
| R14-7 | `_BubbleRemoval_CleanReadsAreUnchanged`, `_IsStrandSymmetric`, `_InvalidParameters_Throw` | no bubble = no change; reverse-complemented reads give the same contigs; argument validation |
| R14-8 | `AssembleDeBruijn_BubbleRemoval_MatchesVelvetOracle` (8 frozen oracle cases, seed 20260526) | differential vs oracle |
| R14-F | Fuzzing `AssembleDeBruijn_PlantedBubbles_RemovalRecoversTheErrorFreeGenome`, `AssembleDeBruijn_RandomBubbleRemoval_OnlyRemovesKmers_AndIsDeterministic` | planted SNP bubbles (1-3 substitutions) recovered to the error-free genome; never invents k-mers; `maxBubbleLength 0` = no merge |
| R14-M | MCP `AssembleDeBruijnTests`: `_BubbleRemoval_IsDefault_AndParametersAreReachable`, `_InvalidBubbleParameters_Throw` | wrapper default true, knobs reachable |

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP `AssemblyHelperToolsTests`: `BuildDeBruijnGraph_Binding_AaabbbaK3_AndMultiedges`, `FindMaximalNonBranchingPaths_Binding_Ba3mSample`, `BuildThenFindPaths_Ba3kSample_Contigs`, `FindMaximalNonBranchingPaths_Schema_ValidatesCorrectly`. Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`AssemblyDeBruijnFuzzTests`** (`Fuzzing/AssemblyDeBruijnFuzzTests.cs`, 25 test methods): `AssembleDeBruijn_WorkedExample_ReconstructsGenome`, `AssembleDeBruijn_UniqueWalkGenome_ReconstructsExactlyWithKmerCoverage`, `BuildDeBruijnGraph_WorkedExample_ProducesDocumentedNodesAndEdges`, `BuildDeBruijnGraph_KGreaterThanReadLength_EmptyGraph_NoCrash`, `AssembleDeBruijn_KGreaterThanReadLength_EmptyResult`, `BuildDeBruijnGraph_KOneMoreThanLongestRead_EmptyGraph`, `AssembleDeBruijn_KAboveAllReadLengths_AlwaysEmpty_NeverThrows`, `BuildDeBruijnGraph_KBelowTwo_ThrowsArgumentOutOfRange`, `AssembleDeBruijn_SingleReadUniqueWalk_ReconstructsRead`, `AssembleDeBruijn_SingleReadLengthEqualsK_ReconstructsRead`, `AssembleDeBruijn_SingleRandomRead_ReconstructsOrCoversKmers`, `AssembleDeBruijn_AllIdenticalReads_OneComponentDeterministicTerminates`, `AssembleDeBruijn_DuplicatedReads_OrderIndependentContigs`, `AssembleDeBruijn_IdenticalRepeatRichReads_TerminateAndCoverKmers`, `AssembleDeBruijn_EmptyReads_EmptyResult`, `AssembleDeBruijn_NullReads_EmptyResult`, `BuildDeBruijnGraph_NullAndEmptyReads_EmptyGraph`, `AssembleDeBruijn_AllEmptyStringReads_EmptyResult`, `AssembleDeBruijn_RandomReadsAndK_NeverThrows_WellFormed_Terminates`, `AssembleDeBruijn_ArbitraryReads_FixedInputDeterministic`, `AssembleDeBruijn_RandomReads_ContigsPartitionDistinctKmers`, `AssembleDeBruijn_RandomCleaning_OnlyRemovesKmers_AndIsDeterministic`, `AssembleDeBruijn_PlantedTips_ClippingRecoversTheErrorFreeGenome`, `AssembleDeBruijn_PlantedBubbles_RemovalRecoversTheErrorFreeGenome`, `AssembleDeBruijn_RandomBubbleRemoval_OnlyRemovesKmers_AndIsDeterministic`

**`AssemblyMetamorphicTests`** (`Metamorphic/AssemblyMetamorphicTests.cs`, 16 test methods): `Consensus_ReadOrder_Invariant`, `Consensus_AddConcordantRead_Unchanged`, `ErrorCorrect_ErrorFreeReads_Unchanged`, `ErrorCorrect_MoreCoverage_FewerOrEqualResidualErrors`, `Coverage_ReadOrder_Invariant`, `Coverage_Additive_OverReadPartition`, `DeBruijn_ReadOrder_Invariant`, `DeBruijn_LargerK_FewerOrEqualBranchingNodes`, `MergeContigs_CompatibleChain_OrderIndependent`, `Olc_ReadOrder_Invariant`, `Olc_HigherMinOverlap_FewerOrEqualJoins`, `Scaffold_LinkOrder_Invariant`, `Stats_ContigOrder_Invariant`, `Stats_SplitContig_NonIncreasingN50`, `Trim_HigherCutoff_SubsetOfBases`, `Trim_ReadOrder_Independent`

**`AssemblyProperties`** (`Properties/AssemblyProperties.cs`, 13 test methods): `Consensus_GoldenAndBoundaryCases`, `Correct_HigherCoverage_RemovesMoreErrors`, `Correct_Boundaries`, `Coverage_Boundaries`, `Dbg_LargerK_ReducesBranching`, `Dbg_Boundaries`, `Merge_BoundaryAndGoldenCases`, `Olc_CleanTiling_ReconstructsGenome`, `Olc_EmptyInput_YieldsNoContigs`, `Scaffold_LinkChain_PreservesOrderAndGaps`, `Scaffold_NoLinks_OneScaffoldPerContig`, `Stats_GoldenAndBoundary`, `Trim_GoldenAndBoundary`

**`SequenceAssemblerTests`** (`Unit/Alignment/SequenceAssemblerTests.cs`, 27 test methods): `CalculateIdentity_IdenticalSequences_ReturnsOne`, `CalculateIdentity_CompletelyDifferent_ReturnsZero`, `CalculateIdentity_HalfMatch_ReturnsFifty`, `CalculateIdentity_CaseInsensitive`, `CalculateIdentity_EmptySequences_ReturnsOne`, `CalculateIdentity_DifferentLengths_ReturnsZero`, `AssembleDeBruijn_SimpleReads_ProducesContigs`, `AssembleDeBruijn_EmptyReads_ReturnsEmptyResult`, `MergeContigs_ValidOverlap_MergesCorrectly`, `MergeContigs_ZeroOverlap_Concatenates`, `MergeContigs_OverlapTooLarge_Throws`, `CalculateStats_ValidContigs_CalculatesN50`, `CalculateStats_N50_MatchesQuast`, `CalculateStats_N50_EqualsCanonicalGenomeAssemblyAnalyzerN50`, `CalculateStats_AssembledReads_DefaultsToTotalAndAcceptsExplicitCount`, `NullCollectionsAndElements_AreRejected`, `AssembleOLC_AssembledReads_CountsOnlyReadsInReportedContigs`, `AssembleDeBruijn_AssembledReads_CountsReadsWithAKmerInAReportedContig`, `AssembleDeBruijn_ReverseComplementOption_CountsOppositeStrandReadAsAssembled`, `CalculateStats_EmptyContigs_ReturnsZeros`, `Scaffold_WithLinks_JoinsContigs`, `Scaffold_NoLinks_ReturnsOriginalContigs`, `Scaffold_CustomGapCharacter`, `CalculateCoverage_ReadsMapToReference`, `CalculateCoverage_NoMatchingReads_ZeroCoverage`, `ErrorCorrectReads_CorrectsSingleErrors`, `ErrorCorrectReads_NoChangesNeeded`

**`SequenceAssembler_AssembleDeBruijn_Tests`** (`Unit/Alignment/SequenceAssembler_AssembleDeBruijn_Tests.cs`, 66 test methods): `BuildDeBruijnGraph_AaabbbaK3_ProducesExpectedNodesAndEdges`, `BuildDeBruijnGraph_RepeatedKmer_ProducesMultiedge`, `BuildDeBruijnGraph_EdgeCount_EqualsNumberOfKmers`, `BuildDeBruijnGraph_MultiRead_EdgeCountEqualsKmerCount`, `BuildDeBruijnGraph_ReadShorterThanK_ProducesEmptyGraph`, `BuildDeBruijnGraph_EmptyReads_ProducesEmptyGraph`, `BuildDeBruijnGraph_ToEveryK3_HasBranchNode`, `BuildDeBruijnGraph_KLessThanTwo_Throws`, `BuildDeBruijnGraph_NullReads_ProducesEmptyGraph`, `AssembleDeBruijn_Aaabbba_EmitsMaximalNonBranchingPaths`, `AssembleDeBruijn_ALongRepeat_SplitsAtRepeatBranches`, `AssembleDeBruijn_ToEveryK4_SplitsAtTurnRepeat`, `AssembleDeBruijn_DnaUniqueWalk_ReconstructsInput`, `AssembleDeBruijn_OverlappingReads_AssembleIntoGenome`, `AssembleDeBruijn_DuplicateReads_DoNotDoubleTheGenome`, `AssembleDeBruijn_SharedKmersAcrossReads_CountedOnce`, `AssembleDeBruijn_IsolatedCycle_IsEmitted`, `AssembleDeBruijn_LoopThroughBranchNode_EmittedAsPath`, `AssembleDeBruijn_ToEveryK3_ContigsPartitionTheKmerSet`, `AssembleDeBruijn_MixedCaseReads_JoinCaseInsensitively`, `AssembleDeBruijn_ReadShorterThanK_IsSkipped`, `AssembleDeBruijn_ReverseComplementOption_JoinsOppositeStrandReads`, `AssembleDeBruijn_ReverseComplementOption_ReportsEachStrandPairOnce`, `AssembleDeBruijn_DnaUniqueWalk_EveryKmerIsSubstringOfContig`, `AssembleDeBruijn_ALongRepeat_StatisticsAreConsistent`, `AssembleDeBruijn_DisconnectedGraph_OneContigPerComponent`, `AssembleDeBruijn_MinContigLength_FiltersShortContigs`, `AssembleDeBruijn_NullParameters_UseDocumentedDefaults`, `AssembleDeBruijn_KmerSizeBelowTwo_Throws`, `AssembleDeBruijn_EmptyReads_ReturnsEmptyResult`, `AssembleDeBruijn_NullReads_ReturnsEmptyResult`, `AssembleDeBruijn_ReadOrder_DoesNotChangeContigs`, `AssembleDeBruijn_Default_IsDoubleStranded`, `AssembleDeBruijn_Default_ReverseComplementedReadsGiveTheSameContigs`, `AssembleDeBruijn_Default_RepeatReadsJoinWithReverseComplementUnitigs`, `AssembleDeBruijn_NonAcgtSymbols_AreReadAsA`, `AssembleDeBruijn_NonAcgtAndLowerCase_ShareKmersWithTheAFoldedRead`, `AssembleDeBruijn_NonAsciiSymbol_IsReadAsA`, `AssembleDeBruijn_Default_AssembledReadsCountsEitherStrand`, `FindMaximalNonBranchingPaths_Ba3mSample`, `FindMaximalNonBranchingPaths_Ba3kSample_OverKmerMultigraph`, `FindMaximalNonBranchingPaths_EmptyGraph_NoPaths`, `FindMaximalNonBranchingPaths_NullGraph_Throws`, `AssembleDeBruijn_TipClipping_IsOnByDefault_AndRemovesTheErroneousTip`, `AssembleDeBruijn_TipClipping_SingleStrandModel`, `AssembleDeBruijn_MinTipLength_IsInKmers_AndALengthEqualToTheCutoffIsNotATip`, `AssembleDeBruijn_IsolatedSnippetShorterThanTwoK_IsRemoved_UnlessItsLengthReachesTheCutoff`, `AssembleDeBruijn_TipClipping_CleanReadsAreUnchanged`, `AssembleDeBruijn_CoverageCutoff_UsesTheIntegerQuotient`, `AssembleDeBruijn_CoverageCutoff_CountsBothStrandsOfADoubleStrandedRead`, `AssembleDeBruijn_AutoCoverageCutoff_IsHalfTheLengthWeightedMedianCoverage`, `AssembleDeBruijn_CoverageCutoff_RemovesTheLowCoverageBranchThenTheJoinedUnitigsMerge`, `AssembleDeBruijn_InvalidCleaningParameters_Throw`, `AssembleDeBruijn_Cleaning_SelfComplementaryUnitig_IsTwoTwinNodesJoinedByAHairpinArc`, `AssembleDeBruijn_Cleaning_MatchesVelvetOracle`, `AssembleDeBruijn_BubbleRemoval_IsOnByDefault_AndTheLowerCoverageBranchGoes`, `AssembleDeBruijn_BubbleRemoval_KeepsTheHigherCoverageBranch`, `AssembleDeBruijn_MaxBubbleLength_BoundsTheSumOfTheNodeLengthsAfterTheOrigin`, `AssembleDeBruijn_MaxBubbleDivergence_IsOneMinusLcsOverTheLongerBranch`, `AssembleDeBruijn_MaxBubbleGaps_RequiresTheLcsToBeWithinTheGapAllowance`, `AssembleDeBruijn_BubbleRemoval_ThreeSubstitutionsPassAtThreeGapsAndFailAtTwo`, `AssembleDeBruijn_BubbleRemoval_RemovesASingleBaseDeletionBranch`, `AssembleDeBruijn_BubbleRemoval_CleanReadsAreUnchanged`, `AssembleDeBruijn_BubbleRemoval_IsStrandSymmetric`, `AssembleDeBruijn_BubbleRemoval_InvalidParameters_Throw`, `AssembleDeBruijn_BubbleRemoval_MatchesVelvetOracle`

## R1-WP27b addendum (2026-12-04): iterative multi-k assembly (A2-6b)

`SequenceAssembler.AssembleDeBruijnMultiK` (IDBA-UD k-mer-set iteration); MCP `assemble_de_bruijn_multik`. Evidence: R1-WP27b addendum. R1-WP31: `SequenceAssembler.ResolveRepeatsWithReadPairs` (Velvet Pebble; `SequenceAssembler.Pebble.cs`; MCP `resolve_repeats_with_read_pairs`); Rock Band not implemented.
Tests: `SequenceAssembler_Pebble_Tests` (`ResolveRepeats_MatchesIndependentOracle`, `ResolveRepeats_CorrectPairs_JoinGenomeThroughRepeat`, `ResolveRepeats_NoPairs_ReturnsUnitigs`, `ResolveRepeats_MinPairCountAboveEvidence_KeepsRepeatUnresolved`, `ResolveRepeats_ArgumentValidation`), `AssemblyPebbleFuzzTests.ResolveRepeats_RandomInputs_AreDeterministicAndBounded`, MCP `ResolveRepeatsWithReadPairsTests` (`Binding_DelegatesToCore_AndJoinsThroughRepeat`, `Validation`); oracle `tools/review/oracles/B10/pebble_oracle.py`, data `TestData/Assembly/pebble_oracle.jsonl.gz`.
Tests (`Unit/Alignment/SequenceAssembler_DeBruijnMultiK_Tests`): `AssembleDeBruijnMultiK_MatchesIdbaUdKmerSetOracle` (60 oracle rows), `_SingleSize_IsAssembleDeBruijn`, `_ContigsOfSmallerKAreContained_AndRepeatNeighbourhoodExtends`, `_MinSupportDropsLowSupportIterativeKmers`, `_Validation`; fuzz `AssemblyReadPairsMultiKFuzzTests.MultiK_RandomInputs_HoldInvariants`; MCP `ReadPairsMultiKTests.AssembleDeBruijnMultiK_Binding_DelegatesToCore`.


## R2-WP2 addendum (2026-12-04): duplication sweep (F270-F274)

New tests (no existing expectation changed): `StatisticsHelper_GammaErfc_Tests` (LogGamma 25 scipy `gammaln` values + pole; Erfc 22 scipy `erfc` values incl. tails x = 0.1..10; RegularizedGammaP/Q 23 scipy `gammainc`/`gammaincc` pairs; GammaDensity 10 scipy `gamma.pdf` values), `SequenceAssembler_NonAsciiFold_R2WP2_Tests` (one test per fold site: IupacMask, AreCompatible, EdnaFullScore, LocalAlignAffine identities, ProteinAligner.Score, GappedOverlapConsensus, Quake read decode: 'ſ' U+017F is not S, U+212A Kelvin sign is not k), `GenomeAssemblyAnalyzer_NonAsciiFold_R2WP2_Tests` (IupacComplementLower table + non-ASCII passthrough, postnuc `Complement`, `DnadiffLoad`, `CompareIupac`, Dnadiff `IupacMask` n/u = 0). The canonical k-mer / span k-mer refactors are locked by the existing Quake / MultiK / Pebble oracle (jsonl) tests, unchanged.

## R2-WP4 addendum (2026-12-04): Velvet read-consecutive arcs (A19-14, F290)

`SequenceAssembler.AssembleDeBruijn(..., arcsFromReadAdjacencyOnly: true)` (opt-in; default false keeps the textbook (k-1)-overlap graph); MCP `assemble_de_bruijn` option `arcsFromReadAdjacencyOnly`. Evidence: R2-WP4 addendum.
Tests (`Unit/Alignment/SequenceAssembler_ReadArcs_Tests`): `ReadArcs_MatchIndependentVelvetOracle_400Cases` (400 oracle rows: repeats, both strands / single strand, k-mer-length and short reads, errors, `-cov_cutoff` 0/2/3 with the hairpin node rule), `KmerLengthReads_OverlappingByKMinus1_AreNotJoined_ButAreInTheOverlapGraph`, `ReadsOverlappingByK_AreJoined`, `FullWindowReads_GiveTheSameContigsAsTheOverlapGraph_WithCleaningOn` (tip clipping + Tour Bus + cut-off agree with the overlap graph when every overlap is read-consecutive), `ReadArcs_ContigsAreSubstringsOfTheGenome_WithCleaningOn`, `ReadArcs_DefaultStaysOverlapGraph`.


## R3-WP2 addendum — F340 (A20-1) — `AssembleDeBruijn` default arcs = Velvet read-consecutive arcs

Tests: SequenceAssembler_ReadArcs_Tests.ReadArcs_IsTheDefault_AndTheKmerCompositionModeGivesTheTextbookGraph, KmerComposition_RosalindBA3M_Example; SequenceAssembler_AssembleDeBruijn_Tests keeps the overlap-graph corpora via explicit `false` (DbgOverlap helper); MCP AssembleDeBruijn_ArcsFromReadAdjacencyOnly_DelegatesVelvetReadConsecutiveArcs.

## R4-WP2 addendum (2026-12-05)

Default `MinContigLength` per assembler (F482): see ASSEMBLY-OLC-001.md R4-WP2 addendum; tests `SequenceAssembler_ReferenceDefaults_Tests`, MCP `AssemblyReferenceDefaultsTests`.

## R4-WP7a addendum (2026-12-05): Velvet Rock Band long-read repeat resolution (F530)

`SequenceAssembler.ResolveRepeatsWithLongReads(reads, longReads, k, expectedCoverage, longMultCutoff = 2, minContigLength = 0)` (`SequenceAssembler.RockBand.cs`; shared unitig/concatenation helpers in `SequenceAssembler.Pebble.cs`); MCP `resolve_repeats_with_long_reads`. Evidence: R4-WP7a addendum; algorithm doc De_Bruijn_Graph_Assembly.md §5.3.3.
Tests: `SequenceAssembler_RockBand_Tests` (`OracleCorpus_HasAtLeast120Cases`, `ResolveRepeats_MatchesIndependentOracle_AllCases` (150 rows), `ResolveRepeats_CorrectLongReadsSpanningRepeats_JoinGenomeThroughRepeat`, `ResolveRepeats_ErrorFreeLongReads_AllContigsAreGenomeSubstrings`, `ResolveRepeats_NoLongReads_ReturnsTheUnitigsOfTheShortReads`, `ResolveRepeats_MultiplicityCutoffAboveSupport_KeepsRepeatUnresolved`, `ResolveRepeats_Deterministic`, `ResolveRepeats_MinContigLength_OnlyRemovesContigs`, `ResolveRepeats_ArgumentValidation`), `AssemblyRockBandFuzzTests.ResolveRepeatsWithLongReads_RandomInputs_AreDeterministicAndBounded`, MCP `ResolveRepeatsWithLongReadsTests` (`Binding_DelegatesToCore_AndJoinsThroughRepeat`, `Validation`) + tool-name registration list; oracle `tools/review/oracles/B10/rockband_oracle.py`, data `TestData/Assembly/rockband_oracle.jsonl.gz`. No existing expectation changed (the Pebble tests are unchanged; Pebble's unitig/coverage/concatenation code moved into the shared `BuildUnitigNodes` / `ConcatenateOneToOneChains` / `CanonicalContigs` helpers with identical behaviour).



## R4-WP8 addendum (2026-12-05): Tour Bus deviations 1-4 (A21-29, F540-F543)

Behaviour: exact Velvet Fibonacci heap (`dfib.c` / `fib.c`) for the Tour Bus queue and the starting points, signed-id ticket order, `remapBackOfNodeOntoNeighbour` for unequal aligned lengths (halfway point, marker split, virtual-coverage share, node lengths), `foldSymmetricalNode` for a slow node that is the twin of a fast node, node / twin id model (algorithm doc section 4.1, section 5.4 rows 9-12). No new option (MCP `assemble_de_bruijn` unchanged). Evidence: R4-WP8 addendum.
Tests (`SequenceAssembler_TourBusVelvetOrder_Tests`): `VelvetFibHeap_OperationLogs_MatchTheDfibTranscription_150Sequences`, `VelvetFibHeap_EqualKeys_LeaveInTheOrderOfTheConsolidatedRootList` (0,4,3,2,1), `VelvetFibHeap_Delete_IsReplaceKeyIntMinThenExtract` (2,0,4,1,5), `VelvetFibHeap_IncreasingAKey_IsRefused`, `TourBus_VelvetOrderFoldAndSplit_MatchesIndependentOracle_240Cases` (260 rows: contigs and assembled reads identical, Tour Bus changes 82, differs from the previous unitig approximation in 24), `TourBus_EqualCoverageSnp_ResultDoesNotDependOnReadOrder`; fuzz `AssembleDeBruijn_IndelAndPalindromeBubbles_VelvetTourBus_IsOrderIndependent_AndOnlyRemovesKmers` (400 trials). Oracle: `tools/review/oracles/B10/tourbus_oracle.py` (`DFibHeap` transcription + Tour Bus with splits and folds on the wp14 unitig model); data `TestData/Assembly/tourbus_oracle.jsonl.gz`, `dfib_heap_oracle.jsonl.gz`. Existing bubble tests (8 frozen WP14 cases etc.) unchanged and passing.

## R4-WP7b/c/d addendum (2026-12-05): Pebble single-read connections, `-scaffolding` jumps, libraries, orientation, cleaning (F560-F563)

API: `ResolveRepeatsWithReadPairs(..., singleReadConnections = true, scaffolding = true, cleanGraph = false, coverageCutoff = 0)`, `ResolveRepeatsWithLibraries(reads, libraries, k, expectedCoverage, ...)` (`PebbleLibrary`, `ReadPairOrientation`), internal `ProjectSingleRead`; `ResolveRepeatsWithLongReads(..., longCoverageCutoff = -1, coverageCutoff = 0, cleanGraph = false)`; MCP options of `resolve_repeats_with_read_pairs` (`singleReadConnections`, `scaffolding`, `matePair`, `sameStrand`, `pairs2`, `insertLength2`, `insertStdDev2`, `matePair2`, `sameStrand2`, `cleanGraph`, `coverageCutoff`) and `resolve_repeats_with_long_reads` (`longCoverageCutoff`, `coverageCutoff`, `cleanGraph`). Defaults follow Velvet (single-read connections and `-scaffolding` on; cleaning opt-in). Evidence: R4-WP7b/c/d addendum.
Tests: `SequenceAssembler_PebbleExtensions_Tests` (`ProjectSingleRead_MatchesOracle_AllBranches` 160 rows, `ProjectSingleRead_HandComputedBlurredMarkers`, `SingleReadConnections_MatchOracle` 130, `ScaffoldingJumps_MatchOracle` 130, `TwoLibraries_MateAndOrientation_MatchOracle` 130, `Scaffolding_JoinsAcrossACoverageHole_WithNGap` (N runs >= 10 and <= insert, both flanks genome substrings, `-scaffolding no` makes no N), `FlagsOff_EqualsPairsOnlyBehaviour`, `SameStrandOrientation_EqualsReverseComplementedFirstReads`, `Libraries_ArgumentValidation`), `SequenceAssembler_GraphCleaning_Tests` (`LongCoverageCutoff_MatchesIndependentOracle` 130, `LongCoverageCutoff_ChangesTheResult_OnMostCases`, `LongCoverageCutoff_ZeroOrNegative_RemovesNothing`, `CleanGraph_Pebble_WithoutPairs_EqualsTheCleanedUnitigs`, `CleanGraph_RockBand_NoLongCutoff_EqualsPebbleStyleCleanedNodesWhenNoLongReads`, `Cutoffs_ArgumentValidation`), fuzz `AssemblyPebbleFuzzTests.ResolveRepeatsWithLibraries_RandomLibrariesAndOptions_AreDeterministicAndBounded`, `AssemblyRockBandFuzzTests.ResolveRepeatsWithLongReads_RandomCutoffsAndCleaning_AreDeterministicAndBounded`, MCP `ResolveRepeatsPebbleExtensionsToolsTests` (2). Changed expectations: `SequenceAssembler_Pebble_Tests` oracle rows regenerated with the Velvet defaults (`pebble_oracle.jsonl.gz` from `pebble_ext_oracle.py`); `SequenceAssembler_RockBand_Tests.ResolveRepeats_NoLongReads_...` passes `singleReadConnections: false, scaffolding: false` to keep "no pairs = unitig graph"; the Pebble fuzz bound counts non-N bases.



## R4-WP9a addendum (2026-12-05): IDBA-UD hash-graph edges, HashAligner + CorrectReads (F580-F582)

`AssembleDeBruijnMultiK(..., readAdjacencyEdges = true, correctReads = true, correctionOptions, firstIterationHashGraph = false, minCount = 2)`, `CorrectReadsIdba`, `IdbaCorrectionOptions`, `EstimateIdbaInsertDistance`; MCP `assemble_de_bruijn_multik` (+ `readAdjacencyEdges`, `correctReads`, `similar`, `maxMismatch`, `seedKmerSize`, `firstIterationHashGraph`, `minCount`). Evidence: R4-WP9a addendum. Oracle `tools/review/oracles/B10/idba_oracle.py`, data `TestData/Assembly/idba_hashgraph_oracle.jsonl.gz` (150 rows).
Tests (`Unit/Alignment/SequenceAssembler_IdbaHashGraph_Tests`): `AssembleDeBruijnMultiK_MatchesIdbaHashGraphOracle` (150 rows), `_ReadAdjacencyEdges_DifferFromImplicitOverlapEdges_InSomeOracleCases`, `FirstIterationHashGraph_OverlapNoReadSpans_IsNotAnEdge`, `FirstIterationHashGraph_MinCount_DropsSingletonKmers`, `AssembleDeBruijnMultiK_SingleStrand_FallsBackToImplicitModel`, `IdbaCorrectionOptions_DefaultsAreIdbaUdDefaults`, `CorrectReadsIdba_SubstitutionErrorsInDeepReads_AreCorrectedToTheContig`, `CorrectReadsIdba_WrongContigBase_IsReplacedByTheReadConsensus`, `CorrectReadsIdba_ContigShorterThanMinContig_IsNotIndexed_AndReadsStayUnchanged`, `CorrectReadsIdba_ReadWithTwoPlacements_IsDiscarded`, `CorrectReadsIdba_MatchThreshold_IsTruncatedSimilarTimesLength`, `CorrectReadsIdba_Validation`, `CorrectReadsIdba_MatchesHashAlignerCorrectReadsOracle` (140 rows, `idba_correct_oracle.jsonl.gz`), `EstimateIdbaInsertDistance_MatchesEstimateDistanceOracle` (130 rows, `idba_insert_oracle.jsonl.gz`), `EstimateIdbaInsertDistance_ValidityRule_AndValidation`, `AssembleDeBruijnMultiK_CorrectionIsTheIdentity_OnErrorFreeReads`; fuzz `AssemblyIdbaFuzzTests` (`CorrectReadsIdba_RandomInputs_HoldInvariants`, `MultiK_IdbaOptionCombinations_HoldInvariants`); MCP `ReadPairsMultiKTests.AssembleDeBruijnMultiK_IdbaOptions_DelegateToCore`.
Changed existing expectations: `SequenceAssembler_DeBruijnMultiK_Tests.AssembleDeBruijnMultiK_MatchesIdbaUdKmerSetOracle` now passes `readAdjacencyEdges: false, correctReads: false` (the 60 rows are the implicit-edge model; expectations unchanged).

## R4-WP9b addendum (2026-12-05): IDBA-UD ContigGraph + LocalAssembler (A21-33 remainder, F584-F589)

API: `AssembleDeBruijnMultiK(..., contigGraph: IdbaContigGraphOptions? = null)`, `IdbaContigGraphOptions`; internal `IdbaContigGraph`, `IdbaBranchGroup`, `LibstdcxxSort.Sort (formerly IdbaStdSort)`, `IdbaFirstContigGraph`, `AssembleIdbaContigGraphMultiK`; MCP `assemble_de_bruijn_multik` (+ `idbaContigGraph`, `idbaBubble`, `idbaCoverage`, `idbaLocalAssembly`, `idbaInnerMinK`, `idbaInnerStep`). Evidence: R4-WP9b addendum.
Oracles: `tools/review/oracles/B10/idba_contig_graph_oracle.py` (`ops` 80 rows `idba_contig_graph_ops_oracle.jsonl.gz`, `pipe` 80 rows `idba_contig_graph_pipeline_oracle.jsonl.gz`), `idba_std_sort_ref.cpp` (g++ record `idba_std_sort_gcc.jsonl.gz`, 48 rows).
Tests (`Unit/Alignment/SequenceAssembler_IdbaContigGraph_Tests`): `ContigGraphOperations_MatchOracle_80Cases`, `AssembleDeBruijnMultiK_ContigGraph_MatchesOracleTraceAndResult_80Cases`, `LibstdcxxSort_MatchesGccStdSort_OnRecordedOutputs`, `ContigGraph_Percentile_NegativeProbabilityWrapsToZero`, `ContigGraph_RemoveBubble_KeepsHigherCountBranch_AndMergesIntoOneContig`, `IdbaContigGraph_Disabled_LeavesTheDefaultPipelineUnchanged`, `IdbaContigGraphOptions_Validate_RejectsBadInnerK`; fuzz `Fuzzing/AssemblyIdbaFuzzTests.AssembleDeBruijnMultiK_ContigGraph_RandomInputs_HoldInvariants`; MCP `Seqeron.Mcp.Alignment.Tests/ReadPairsMultiKTests.AssembleDeBruijnMultiK_IdbaContigGraphOptions_DelegateToCore`.
Not modelled: `--pre_correction`, `ScaffoldGraph` scaffolding, long reads, contig-graph methods unused by idba_ud (see Evidence R4-WP9b). **[superseded by later entries: `--pre_correction` F690, `ScaffoldIdba` (idba_ud scaffolding) landed]**

## R4-WP9c addendum (2026-12-05): SPAdes k iteration + graph simplification (A21-32, F600-F602)

API: `SequenceAssembler.AssembleDeBruijnSpades(reads, kSizes, coverageBound = 0, meanCoverage = 0, careful = false, minContigLength = 0)` (`SequenceAssembler.Spades.cs`; opt-in, `AssembleDeBruijn`/`AssembleDeBruijnMultiK` unchanged); MCP `assemble_de_bruijn_spades` (reuses `AssemblyResultDto`).
Oracle: `tools/review/oracles/B10/spades_oracle.py` (independent transcription of SPAdes `simplification.cpp`/`graph_simplification.hpp`/`tip_clipper.hpp`/`bulge_remover.hpp`/`path_processor.hpp`/`construction.cpp`/`spades_iteration_stage.py`), 130 rows `TestData/Assembly/spades_oracle.jsonl.gz`.
Tests (`Unit/Alignment/SequenceAssembler_DeBruijnSpades_Tests`): `AssembleDeBruijnSpades_MatchesSpadesSimplificationOracle` (130 rows: contigs, N50, genome-substring flag), `AssembleDeBruijnSpades_N50_IsNotBelowSingleK_ExceptOracleRecordedCases` (128/130), `AssembleDeBruijnSpades_ErrorFreeReads_ReconstructGenome`, `AssembleDeBruijnSpades_TipRemoved_OnlyWithSpadesLengthAndCoverageRule`, `AssembleDeBruijnSpades_ArgumentValidation`, `AssembleDeBruijnSpades_ReadsShorterThanKPlusOne_GiveNoContigs`; fuzz `Fuzzing/AssemblySpadesFuzzTests.AssembleDeBruijnSpades_RandomInputs_HoldInvariants` (120 random inputs: no throw, determinism, ACGT-only, canonical + sorted contigs, consistent stats); MCP `Mcp.Alignment.Tests/SpadesAssemblyTests.AssembleDeBruijnSpades_Binding_DelegatesToCore`, `ToolRegistrationContractTests` (+ `assemble_de_bruijn_spades`).
Not modelled: k-mer coverage model (`coverageBound`/`meanCoverage` are parameters), parallel buffered bulge remover, GapClosing, MismatchCorrection, paired repeat resolution, SelfConjugateDisruptor (see Evidence R4-WP9c addendum). **[superseded by later entries: mfec/rcc/cbr landed in R7-WP1 (F700-F709), MismatchCorrection in R6-WP1 (F680-F689), BayesHammer in F750-F754, GapClosing in R9-WP3 (F780-F789)]**

## R4-WP8b addendum (2026-12-05): explicit node / arc Tour Bus, `correctGraphLocally` (F545-F549)

Behaviour: `AssembleDeBruijn(..., explicitTourBus: true)` (default; double-stranded model) runs Velvet's Tour Bus on an explicit node / arc / passage-marker graph (`VelvetGraph`, `VelvetCorrectedGraph`): arc moves and Dijkstra identity swap of `remapBackOfNode...`, `remapEmptyPathOntoMiddlePath`, ticket-list merging, `foldSymmetricalNode` arcs + hairpin arc, in-run concatenation, `concatenateGraph`, `clipTipsHard`; `extractSequence` excludes the join node; `false` = the earlier unitig-graph model; `VelvetLocalCorrection` = `correctGraphLocally`. MCP `assemble_de_bruijn.explicitTourBus`. Evidence: R4-WP8b addendum.
Tests (`SequenceAssembler_VelvetExplicitTourBus_Tests`): `ExplicitTourBus_NodesArcsMergesAndKmers_MatchTheCTranscription_300Cases` (300 rows of `tourbus_explicit_oracle.jsonl.gz`: graph after the loop / `concatenateGraph` / `clipTipsHard`, merge order, operation counts, k-mers; every operation reached), `CorrectGraphLocally_Statuses_MatchTheCTranscription_160Cases` (`tourbus_local_oracle.jsonl.gz`), `CorrectGraphLocally_HandCase_TipAndSlowBranchAreHandicapped_NothingElse`, `SplitNodeDescriptor_SourceKeepsTheBack_TargetTakesTheFront_AndTheTwinsFollow`, `CreateArc_Hairpin_HasMultiplicityTwoAndIsItsOwnTwin_AnalogousArcDoublesAForwardReference`, `ConcatenateGraph_ChainOfSimpleNodes_AppendsDescriptorsAndSumsCoverage`, `ExplicitTourBus_ComparesTheBranchesAlone_WhileTheUnitigModelAlsoCountedTheJoinNode`, `ExplicitTourBus_Pipeline_KeepsTheInputKmers_IsStrandClosed_AndDiffersFromTheUnitigModel`; fuzz `AssembleDeBruijn_ExplicitTourBus_NeverThrows_AndKeepsInputKmers` (`AssemblyDeBruijnFuzzTests`); MCP `AssembleDeBruijn_ExplicitTourBus_DelegatesVelvetExplicitNodeArcGraph`. `SequenceAssembler_TourBusVelvetOrder_Tests` now passes `explicitTourBus: false` (regression test of the retained unitig model, 260 oracle rows).

**R4-WP13 (F640-F643) tests.** `SequenceAssembler_PebbleVelvetResidual_Tests`: `ReadMarkers_MatchTheFillUpGraphWalkOracle` (140 rows `pebble_annot_oracle.jsonl.gz`), `ReadMarkers_HandComputed_StartingAndEnteringReads` (two reads sharing a 12-mer, markers (0, 0) and (0, 8)), `EstimatedLibraries_AndAutoCoverage_MatchTheOracle` (140 rows `pebble_est_oracle.jsonl.gz`, estimated insert lengths, `-exp_cov auto`, `estCov` 1e-12), `EstimatedInsertLength_ResolvesTheSameRepeatAsTheTrueInsertLength` (informational), `AutoCoverage_IsTheLengthWeightedMedianOfTheNodeCoverages`, `LibraryArguments_NullMeansEstimated_ZeroStillThrows`, `LocalCorrection_MatchesTheOracle_AndChangesManyResults` (150 rows `pebble_local_oracle.jsonl.gz`, on and off). Regenerated corpora: `pebble_oracle`, `pebble_single_oracle`, `pebble_jumps_oracle`, `pebble_libs_oracle` (19 of 396 rows changed). Changed MCP expectation: `ResolveRepeatsPebbleExtensionsToolsTests` (second library without insert length is estimated; explicit 0 throws).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R4-WP13 addendum).

## R5-WP2 addendum (F670-F673): SPAdes k-mer coverage model, ParallelBulgeRemover, post simplification, opt-in removers

API: `SequenceAssembler.AssembleDeBruijnSpades(reads, kSizes, double? coverageBound = null, double? meanCoverage = null, careful = false, minContigLength = 0, SpadesSimplificationOptions? options = null)` (`null` bounds = the k-mer coverage model per k; `SpadesSimplificationOptions`: parallel bulge remover and buffer constants, self-conjugate disruptor, `max_repeat_length`, `use_coverage_threshold`, `rcec`, early tip clipper, `min_identity`, hidden-EC remover); `FitSpadesKmerCoverageModel(histogram, ...)` -> `SpadesCoverageFit`, `SpadesKmerCoverageHistogram(reads, k)`; MCP `assemble_de_bruijn_spades` (new options) and `fit_spades_coverage_model` (`SpadesCoverageFitDto`).
Oracles: `tools/review/oracles/B10/spades_covmodel_oracle.py` (real NLopt + scipy transcription; `expected` = the compiled SPAdes `kmer_coverage_model.cpp` via `spades_covmodel_real.sh`, 126 rows `spades_covmodel_oracle.jsonl.gz`), `spades_oracle.py` R5 (`spades_r5_oracle.jsonl.gz` 120, `spades_r5_parallel_big_oracle.jsonl.gz` 4, `spades_r5_extras_oracle.jsonl.gz` 460, `spades_r5_hec_oracle.jsonl.gz` 185 rows).
Tests (`Unit/Alignment/SequenceAssembler_DeBruijnSpadesR5_Tests`): `FitSpadesKmerCoverageModel_MatchesNloptOracle` (126 rows), `SpadesKmerCoverageHistogram_TwoRecordsPerCanonicalKPlusOneMer` (hand count `[4, 0, 0, 2]`), `FitSpadesKmerCoverageModel_HistogramOfAtMostTenCoverages_IsNotFitted`, `FitSpadesKmerCoverageModel_UseCoverageThreshold_TrustedBound`, `AssembleDeBruijnSpades_DefaultBounds_AreTheModelFit`, `AssembleDeBruijnSpades_ParallelBulgeRemoverRows_MatchOracle` (120 rows), `AssembleDeBruijnSpades_LargeBuffers_AtDefaultThresholds_MatchOracle` (4 rows above `SMALL_BUFFER_THR`), `AssembleDeBruijnSpades_PostSimplificationOptionRows_MatchOracle` (460 rows + option-sensitivity bounds), `AssembleDeBruijnSpades_HiddenEcRemoverRows_MatchOracle` (185 rows), `AssembleDeBruijnSpades_PalindromeGenome_SelfConjugateEdgeIsCutOnlyAboveMaxRepeatLength` (hand-derived 75/40/75 -> 27/75/75), `AssembleDeBruijnSpades_OptionValidation`; the R4-WP9c class `SequenceAssembler_DeBruijnSpades_Tests` (130 rows) is unchanged and passes with the new defaults. Fuzz (`Fuzzing/AssemblySpadesFuzzTests`): `AssembleDeBruijnSpades_RandomInputs_HoldInvariants` now draws null/explicit bounds and random options (parallel, buffer constants, disruptor, thresholds, rcec, early tip clipper, identity, hidden EC), 120 inputs; `FitSpadesKmerCoverageModel_RandomHistograms_HoldInvariants` (120 random histograms: no throw, determinism, integer `ecBound`, `estimatedMean` rule). MCP (`Mcp.Alignment.Tests/SpadesAssemblyTests`): `AssembleDeBruijnSpades_Binding_PassesSimplificationOptions`, `FitSpadesCoverageModel_Binding_DelegatesToCore`, `ToolRegistrationContractTests` (+ `fit_spades_coverage_model`).
Not modelled: topology / reliability / thorn / multiplicity / max-flow EC removers and the topology tip clipper, `rcc`, GapClosing, MismatchCorrection, paired repeat resolution (see Evidence R5-WP2 addendum). **[superseded by later entries: mfec/rcc/cbr landed in R7-WP1 (F700-F709), MismatchCorrection in R6-WP1 (F680-F689), BayesHammer in F750-F754, GapClosing in R9-WP3 (F780-F789)]**


## R6-WP2 addendum (F690-F695): IDBA-UD pre-correction, scaffolding, long reads

API: `AssembleIdbaUd(reads, kSizes, minContigLength, minSupport, minCount, correctReads, correctionOptions, contigGraph, IdbaScaffoldOptions? scaffold, extraLibraries, longReads)` -> `IdbaUdResult(Assembly, Scaffolds)`; `ScaffoldIdba(contigs, maxK, libraries, IdbaScaffoldOptions?)` -> `IdbaScaffoldResult(Levels[Scaffolds, Library, Edges])`; `IdbaContigGraphOptions.PreCorrection` (default false); `AssembleIdbaContigGraphMultiK(..., longReads)`; MCP `assemble_idba_ud`, `assemble_de_bruijn_multik.idbaPreCorrection`.
Oracle: `tools/review/oracles/B10/idba_scaffold_oracle.py` (`scaffold`: 150 cases -> `idba_scaffold_oracle.jsonl.gz`; `pipeline`: 140 cases -> `idba_pipeline_ud_oracle.jsonl.gz`; normal CDF table `idba_normal_cdf_table.txt` transcribed from `basic/math.cpp`).
Tests (`Unit/Alignment/SequenceAssembler_IdbaScaffold_R6WP2_Tests`): `ScaffoldIdba_MatchesOracle_150Cases`, `AssembleIdbaUd_PreCorrectionLongReadsScaffolds_MatchesOracle_140Cases`, `PreCorrection_ChangesTheResultOnSomeInputs_AndIsOffByDefault`, `ScaffoldIdba_JoinsTwoContigsAcrossAGap_WithN`, `ScaffoldIdba_NoLibrary_ReturnsNoLevels_And_TrailingNTrimmed`, `IdbaNormalCdf_TableValues_And_Symmetry`, `AssembleIdbaUd_ArgumentValidation`.
Fuzz (`Fuzzing/AssemblyR6Wp2FuzzTests`): `ScaffoldIdba_RandomContigsAndLibraries_HoldInvariants`, `ScaffoldIdba_IsDeterministic_AndInvalidLibrariesLeaveContigsAlone`, `AssembleIdbaUd_RandomReads_Deterministic_ScaffoldsNeverExceedContigs`. MCP: `IdbaUdSgaToolsTests.AssembleIdbaUd_*` (Mcp.Alignment.Tests).
Not modelled: `ParseEdges(is_uneven)`, `AssembleMulti`, the `ContigGraph` methods idba_ud never calls (listed in the Evidence R6-WP2 addendum). Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R6-WP2 addendum).


## R6-WP1 addendum (F680-F689): SPAdes MismatchCorrection (default on) + opt-in topology family

Tests (`Unit/Alignment/SequenceAssembler_DeBruijnSpadesR6_Tests`): `AssembleDeBruijnSpades_MismatchCorrectionRows_MatchOracle` (136 oracle rows, stage on and off; the stage changes 11 results), `AssembleDeBruijnSpades_MismatchCorrection_SingleK_OnlySubstitutesNucleotides` (36 single-k rows: contig count and lengths unchanged), `SpadesSimplificationOptions_DefaultsAreTheConfigInfoValues` (`correct_mismatches true`, topology off, `final_tc`/`dead_end` empty, block defaults 55/1500/200, 100/1500/2.5, 100/1500/15000, 3.5/250/1500), `AssembleDeBruijnSpades_ErrorFreeReads_AreNotChangedByMismatchCorrection` (empty k-mer map, genome reconstructed), `AssembleDeBruijnSpades_TopologyFamilyRows_MatchOracle` (135 rows, options on and off; 115 topology, 79 `final_tc`, 46 `dead_end`, 37 changed), `AssembleDeBruijnSpades_RelativeEdgeDisconnectorRows_MatchOracle` (135 rows `red`, with `expectedNoRed`: red alone changes 17), `AssembleDeBruijnSpades_RelativeEdgeDisconnector_Validation`, `AssembleDeBruijnSpades_ComplexTipClipperRows_MatchOracle` (276 rows, `expectedNoCtc`: ctc alone changes 13), `AssembleDeBruijnSpades_ComplexTipClipper_OptionDefaultsAndValidation`, `AssembleDeBruijnSpades_FinalTipClipperCondition_Parsing` (`{ disabled }` = none, all documented tokens, `nbr`/`mmm`/missing brace/`loop 0` rejected), `AssembleDeBruijnSpades_TopologyOptionValidation`, `AssembleDeBruijnSpades_TopologyOnlyOnTheLastK`. The R4-WP9c and R5 oracle classes now pass `CorrectMismatches = false` for the rows generated before the stage existed. MCP: `AssembleDeBruijnSpades_Binding_PassesMismatchAndTopologyOptions`. Fuzz: `AssemblySpadesFuzzTests` draws the new options (see Evidence R6-WP1).
Not modelled: `mfec`, `rcc`, complex bulge remover, GapClosing (needs paired libraries), paired repeat resolution, BayesHammer. **[superseded by later entries: mfec/rcc/cbr landed in R7-WP1 (F700-F709), MismatchCorrection in R6-WP1 (F680-F689), BayesHammer in F750-F754, GapClosing in R9-WP3 (F780-F789)]**


## R7-WP1 addendum (F700-F709): SPAdes max-flow EC remover (`mfec`), relative-coverage component remover (`rcc`), complex bulge remover (`cbr`)

Tests (`Unit/Alignment/SequenceAssembler_DeBruijnSpadesR7_Tests`): `AssembleDeBruijnSpades_ComplexBulgeRemoverRows_MatchOracle` (150 oracle rows, `cbr` on and off; 81 fire, 63 change the contigs, 64 multi-k), `AssembleDeBruijnSpades_RelativeCoverageComponentRemoverRows_MatchOracle` (160 rows; 42 fire, 25 change), `AssembleDeBruijnSpades_MaxFlowEcRemoverRows_MatchOracle` (150 rows; 92 fire, 85 change), `AssembleDeBruijnSpades_R7Options_DefaultsAreTheSimplificationInfoValues` (`rcc` false/5/2.0/3.0/30/30/2.0, `cbr` false/5/5, `mfec` false/30/1500/200), `AssembleDeBruijnSpades_R7Options_Validation` (the `VERIFY`s of `RelativeCovComponentFinder` and the `MaxFlowECRemover` constructor as `ArgumentOutOfRangeException`; checked against the last k only; disabled blocks are not validated), `AssembleDeBruijnSpades_ComplexBulgeRemover_ProjectsFourHaplotypesOntoOnePath` (hand-built case with oracle values: ten contigs without, one with `cbr`, unchanged when the search length is below one k). MCP: `SpadesAssemblyTests.AssembleDeBruijnSpades_Binding_PassesRccCbrAndMfecOptions`. Fuzz: `AssemblySpadesFuzzTests.AssembleDeBruijnSpades_RandomInputs_HoldInvariants` now also draws `rcc`, `cbr` and `mfec` parameters (120 random inputs, deterministic, invariants as before). Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R7-WP1 addendum).

## R7-WP2 addendum (F710-F714): Velvet node numbering by read order

API: `AssembleDeBruijn(..., explicitTourBus: true, readOrderNodeNumbering: true)` (default true; false = unitig numbering); internal `BuildVelvetReadGraph(reads, k, clipTips, tipCutoff, out kmers)`, `RunVelvetReadGraphTourBus(...)`.
Oracle: `tools/review/oracles/B10/velvet_numbering_oracle.py corpus OUT 150 20261210 2500` -> `TestData/Assembly/velvet_readorder_oracle.jsonl.gz` (150 cases; splay-table roadmaps, pre-graph construction, concatenation, `clipTips_pg`, import threading, then the F545 Tour Bus oracle).
Tests (`Unit/Alignment/SequenceAssembler_VelvetReadOrderGraph_Tests`): `ReadOrderGraph_NodesArcOrderCoverageAndTourBus_MatchTheCTranscription_150Cases`, `ReadOrderGraph_PreNodesAreNumberedInReadOrder_AndALoneReadHasNoNodeForItsUnreferencedTail`, `ReadOrderGraph_OppositeStrandRead_GetsTheNodeIdOfTheFirstRead`; fuzz `AssemblyDeBruijnFuzzTests.AssembleDeBruijn_PlantedBubbles_RemovalRecoversTheErrorFreeGenome` (read-order and unitig numbering counted separately); MCP `AssembleDeBruijnTests` (default `readOrderNodeNumbering`).
Not modelled: read markers / read starts on `VelvetGraph`, Pebble on `VelvetGraph` (Evidence R7-WP2, F714). **[superseded by later entries: read markers / read starts landed (F730-F731), Pebble on `VelvetGraph` landed (R9-WP1, F760-F761)]**

## R8-WP1 addendum (F730-F734): read starts on `VelvetGraph`, node contigs after the Tour Bus

API: internal `VelvetGraph.ActivateReadStarts / AddReadStart / BlurLastShortReadMarker / OrderNodeReadStartArrays / CommonNodeReads / ExtractFront|BackOfNodeReads / SpreadReadIDs / InjectShortReads / MergeNodeReads / FoldSymmetricalNodeReads / ShareReadStarts / ConcatenateReadStarts / SnapshotReadStarts`, `BuildVelvetReadGraph(..., readTracking: true)`, `RunVelvetReadGraphTourBus(..., readTracking: true)`; public `AssembleDeBruijn(..., velvetNodeContigs: false)` (MCP `velvetNodeContigs`), internal `RunVelvetReadGraphNodeContigs`.
Oracles: `tools/review/oracles/B10/velvet_readstarts.py` + `velvet_numbering_oracle.py reads OUT 150 20261211 14000` -> `TestData/Assembly/velvet_readstarts_oracle.jsonl.gz` (150 cases, ~18,800 markers, 117 blurred; arrays compared after import, Tour Bus, `concatenateGraph`, `clipTipsHard`); `velvet_numbering_oracle.py nodes OUT 150 20261213 3000` -> `TestData/Assembly/velvet_nodes_oracle.jsonl.gz` (150 cases, 120 merged, 113 with a coverage cut-off).
Tests: `Unit/Alignment/SequenceAssembler_VelvetReadStarts_Tests` (`ReadStarts_ThroughTheTourBus_ConcatenationAndClipping_MatchTheCTranscription_150Cases`, `AddReadStart_And_Blur_KeepOneMarkerPerReadAndNode_AndBlurOnlyThePosition`, `OrderNodeReadStartArrays_SortsByReadId_AndCommonNodeReadsIsTheBlurredUnion`, `SpreadReadIDs_AddsBlurredIds_AndKeepsTheTargetsOwnMarkersOfOtherReads`, `InjectShortReads_ForAReadOnBothNodes_KeepsTheSmallerNonBlurredPositionAndOffset`, `FoldSymmetricalNodeReads_GivesBothStrandsTheBlurredUnion`, `ExtractBackOfNodeReads_SplitsAtTheBreakpoint_AndSaddleReadsGoToBothHalves`, `ExtractFrontOfNodeReads_ReturnedCountOmitsSaddleReads_AsInTheCText`, `ConcatenateReadStarts_ShiftsThePositionsByTheNodeLengths_AndMergesBothStrands`, `BuildVelvetReadGraph_WithReadTracking_PlacesTheFirstKmerOfEveryRead_AndBlursAReadThatMeetsANodeTwice`), `Unit/Alignment/SequenceAssembler_VelvetNodeContigs_Tests` (`NodeContigs_AfterTourBusTipsAndCoverageCutoff_MatchTheCTranscription_150Cases`, `AssembleDeBruijn_VelvetNodeContigs_ReportsTheNodesOfTheCasesThatMerged_AndTheOptionOffKeepsTheKmerRoute`, `AssembleDeBruijn_VelvetNodeContigs_IsOptIn_AndWithoutAMergeNothingChanges`), fuzz `AssemblyVelvetReadStartsFuzzTests` (`ReadTracking_RandomReads_IsPassiveSortedUniqueAndWithinTheNodes`, `ReadTracking_ThroughTheTourBus_NeverThrows_AndIsDeterministic`); MCP `AssembleDeBruijnTests` default of `velvetNodeContigs`.
Not modelled: Pebble on `VelvetGraph` (Evidence R8-WP1, F733-F739 remainder). **[superseded by later entries: Pebble on `VelvetGraph` landed (R9-WP1, F760-F761)]**



## R8-WP3 addendum (F750-F759): SPAdes BayesHammer, GapCloser facts, IDBA `ParseEdges(is_uneven)` reachability

API: `CorrectReadsBayesHammer(reads, qualities, BayesHammerOptions?)` and `CorrectReadsBayesHammer(left, leftQ, right, rightQ, singles, singleQ, options)` -> `BayesHammerResult(LeftReads, RightReads, SingleReads, PairIndices, Statistics)`; `AssembleDeBruijnSpadesCorrected(reads, qualities, kSizes, hammerOptions, ...)`. MCP `correct_reads_bayes_hammer`, `assemble_de_bruijn_spades` (`bayesHammer` default false, `qualities`, `qualityOffset`).
Oracle: `tools/review/oracles/B10/bayeshammer_oracle.py gen OUT 140 20261209` -> `TestData/Assembly/bayeshammer_oracle.jsonl.gz` (143 rows).
Tests (`Unit/Alignment/SequenceAssembler_BayesHammer_Tests`): `Oracle_Rows_AreIdentical` (143 rows: reads, pair indices, all counters; 117 fire, 65 drop reads, 60 paired, 1 error row), `Defaults_AreConfigInfo`, `SingleSubstitution_InDeepCoverage_IsCorrectedToTheGenome`, `ReadWithoutSolidKmer_AndShortRead_AreDropped` (a unique high-quality read is itself solid; Phred 5 junk is dropped), `Pair_WithOneDroppedMate_MovesTheSurvivorToSingles`, `TrimmedEnds_AreRemoved_AndNonAcgtIsN`, `Validation`, `OffsetDetection_Phred64`, `AssembleDeBruijnSpadesCorrected_EqualsAssemblyOfCorrectedReads`.
Fuzz (`Fuzzing/AssemblyBayesHammerFuzzTests`): `RandomLibraries_AreDeterministicAndWellFormed` (40 libraries, junk characters, ragged qualities, option mixes), `RandomPairedLibraries_KeepPairsAligned`. MCP (`Mcp.Alignment.Tests/BayesHammerTests`): `SingleReads_DelegateToCore`, `PairedLibrary_DelegatesToCore`, `AssembleSpades_BayesHammerFlag_EqualsCorrectedAssembly`, `InvalidInput_Throws`; `ToolRegistrationContractTests` lists `correct_reads_bayes_hammer`.
Not modelled: SPAdes `GapClosing` (read in full, Evidence F755), `general_tau > 1`, IDBA `ParseEdges(is_uneven)`/`AssembleMulti`/`ExtendPathMulti` (unreachable from every released program: `tools/review/oracles/B10/idba_scaffold_reachability.py`, Evidence F756). **[superseded by later entries: GapClosing landed (R9-WP3, F780-F789)]**

## R9-WP3 addendum (F780-F789): SPAdes GapCloser with a paired-end library

API: `AssembleDeBruijnSpades(..., SpadesSimplificationOptions? options = null, SpadesPairedLibrary? pairedLibrary = null)`, `SpadesPairedLibrary(InsertSize, InsertSizeDeviation, Orientation, Pairs)`, `SpadesGapCloserOptions` (`SpadesSimplificationOptions.GapCloser`). MCP `assemble_de_bruijn_spades` +12 parameters (`pairedInsertSize`, `pairedInsertSizeDeviation`, `pairedOrientation`, `pairedReadIndices`, `gapCloserEnabled`, `gapCloserMinimalIntersection`, `gapCloserWeightThreshold`, `gapCloserMaxDistToTip`, `avoidRcConnections`, `gapCloserBeforeRawSimplify`, `gapCloserBeforeSimplify`, `gapCloserAfterSimplify`).
Oracle: `tools/review/oracles/B10/spades_oracle.py gen9 20261215 160 OUT` -> `TestData/Assembly/spades_r9_gapcloser_oracle.jsonl.gz` (160 rows).
Tests (`Unit/Alignment/SequenceAssembler_DeBruijnSpadesR9_Tests`): `AssembleDeBruijnSpades_PairedLibraryRows_MatchOracle` (160 rows x library / no library / gap_closer_enable false; counts asserted), hand-derived `TwoTipsWithTwoSpanningPairs_ClosesTheGap` (500-base genome, segments overlapping by 12, k = 15: one contig = genome; two contigs of 250 and 262 without the library), `OneSpanningPair_DoesNotReachTheWeightThreshold`, `OverlapBelowMinimalIntersection_IsNotClosed`, `HomopolymerOverlap_FailsTheComplexityCheck`, `OverlapWithElevenIdenticalOfTwelve_IsLowComplexityAtGapThree`, `NoPairedLibrary_SkipsTheGapCloser`, `MaxDistToTipZero_StillMapsTheDeadEndEdgeItself`, `SecondMateOrientation_FollowsTheLibrary`, `ExplicitPairs_AreUsedInsteadOfConsecutiveMates`, `EarlyTipClipper_StaysOffWithAnEnabledGapCloser`, `MinimalIntersectionNotBelowK_ThrowsLikeTheVerify`, `InvalidGapCloserArguments_Throw`, `PairedLibraryOnEmptyOrOddInput_IsHandled`. Fuzz (`Fuzzing/AssemblySpadesGapCloserFuzzTests`): `RandomPairedLibraries_HoldInvariants` (120 libraries incl. junk reads, odd counts, random orientations/explicit pairs/gap-closer parameters; determinism, canonical ACGT contigs, disabled = no library), `RandomExplicitPairsOutOfRange_AreRejected`. MCP (`Mcp.Alignment.Tests/SpadesAssemblyTests`): `Binding_PairedLibrary_RunsTheGapCloser`.
Not modelled: pair info / distance estimation / repeat resolution, `prelim_gapcloser`, several PairedEnd libraries, `HandlePositiveHammingDistanceCase` (unreachable with `hamming_dist_bound` 0).


## R9-WP1 addendum (F760-F769): Velvet Pebble on `VelvetGraph`

**[Superseded (R16-WP19): since R21a (F1510-F1511) `velvetGraph` defaults to true, `velvetGraph: false` throws, and an even k is decremented by `velvethHashLength` (default true) instead of being rejected.]** API: public `ResolveRepeatsWithReadPairs(..., velvetGraph, autoCoverageCutoff)` and `ResolveRepeatsWithLibraries(..., velvetGraph, autoCoverageCutoff)` (additive last parameters; node-graph path needs odd k, `ArgumentOutOfRangeException` otherwise); internal `VelvetPebble` (`shortReadPairs.c` / `scaffold.c`), `RunVelvetPebble`, `PrepareVelvetPebbleGraph`, `ExportVelvetContigs`; `VelvetGraph.ActivateGapMarkers / AppendGap / AppendNodeGaps / SortGapMarkers / GetGap / RenumberNodes / ConcatenateGraph(renumber) / RemoveLowCoverageNodes(cutoff, renumber, dubious)`, `VelvetCorrectedGraph.RenumberOnConcatenate`. MCP `resolve_repeats_with_read_pairs`: `velvetNodeGraph`, `autoCoverageCutoff`.
Oracle: `tools/review/oracles/B10/velvet_pebble_oracle.py` + `pebble_ext_oracle.py faithful 240 20261301` -> `TestData/Assembly/velvet_pebble_faithful_oracle.jsonl.gz` (240 cases; faithful contigs + the earlier model's contigs for the 107 rows without cleaning / cut-off).
Tests (`Unit/Alignment/SequenceAssembler_VelvetPebble_Tests`): `FaithfulPebble_ContigsMatchTheCTranscription_AllCases` (240 rows; asserts 20+ gap rows, 50+ cleaned, 50+ cut-off, 10+ auto cut-off, 20+ estimated-library rows), ~~`EarlierSequenceModel_StaysAvailable_AndMatchesItsOracle_OnTheSameCases`, `FaithfulAndEarlierModel_DifferOnManyCases_WhichIsWhyTheOracleComparisonExists`~~ (deleted in R21a with the earlier model); `SequenceAssembler_VelvetPebbleGraph_Tests` (hand-computed: `AppendGap_OnThePositiveNode_PutsTheMarkerAtTheOldLength_AndPadsBothDescriptorsWithAdenine`, `AppendGap_OnTheTwin_ShiftsTheExistingGapsAndPutsTheNewOneAtZero`, `AppendNodeGaps_MovesTheGapsOfTheSource_AndEmptiesIt` x 4 sign cases, `SortGapMarkers_OrdersEveryListByPosition`, `RenumberNodes_ClosesTheHolesInOrder_AndMovesReadStartsAndGaps`, `ConcatenateGraph_WithRenumber_ShrinksNodeCount_AndKeepsUniqueFlagsOfTheChain`); fuzz `AssemblyPebbleFuzzTests.ResolveRepeatsWithLibraries_VelvetNodeGraph_RandomLibrariesAndOptions_NeverThrow_AreDeterministic_AndWellFormed` (60 random inputs incl. N, empty reads, cleaning, cut-offs, estimated libraries) and `..._VelvetNodeGraph_IsDeterministic_AndRejectsEvenK`; MCP `ResolveRepeatsWithReadPairsTests` (new options).
Changed tests: the oracle-locked tests of the earlier model (`SequenceAssembler_Pebble_Tests`, `SequenceAssembler_PebbleExtensions_Tests`, `SequenceAssembler_PebbleVelvetResidual_Tests`, `SequenceAssembler_GraphCleaning_Tests` Pebble calls, `SequenceAssembler_RockBand_Tests` unitig builder) called `velvetGraph: false` (the default became the node graph for an odd k); **since R21a the earlier model is deleted** and those calls were migrated (see the R21a addendum); MCP `NodeGraphOption_DefaultsToTheNodeGraphForOddK_FalseSelectsTheEarlierModel_EvenKFallsBack` (renamed in R21a, see below).
Not modelled: Pebble together with long reads (`projectFromLongRead`, Evidence R9-WP1 F767), reference sequences, `-coverage_mask` lower-casing.

## R10-WP1 addendum (A22-6, A22-7, A22-14; F800-F804)

| Test | Locks |
|---|---|
| `GenomeAssemblyAnalyzer_NonAsciiFold_R10WP1_Tests` (5: `PromerSymbol_KelvinSign_...`, `PromerFrameText_AsciiLowerFold_...`, `ShowAlignsMarkFold_LongS_...`, `CsMismatchFold_...`, `MiniprotEncode_AllBmpCharacters_...`) | the ASCII-only fold at PromerPrepro.cs `PromerSymbol`, Promer.cs reference/query text, ShowCoords.cs promer `Mark`, ReferenceMisassembly.cs cs mismatch, MiniprotIndex.cs `MiniprotEncode` (F802) |
| `SequenceAssembler_NonAsciiFold_R10WP1_Tests` (2) | Bowtie2Heuristic.cs `Bowtie2ReadSeed` and BayesHammer.cs read normalisation: lower case = upper case, a non-ASCII look-alike = N (F802) |
| `MiniprotNasw_Blosum62Delegation_R10WP1_Tests` (2) | all 484 cells of the miniprot `NsBlosum62` (now derived from `ProteinAligner.Score`) equal the previous literal table; the stop row/column override is unchanged (F803) |

The "Not modelled" lines above that name features with later F-entries carry a "superseded by" marker (F801). All existing oracle tests of the touched classes are unchanged.

### R10-WP2 (A22-3c): `velvetNodeContigs` default true (F812)
`SequenceAssembler_VelvetNodeContigs_Tests`: `AssembleDeBruijn_VelvetNodeContigs_ReportsTheNodesOfTheCasesThatMerged_ByDefault_AndTheOptionOffKeepsTheKmerRoute` (150 oracle cases through the default; `false` differs on >= 20), `AssembleDeBruijn_VelvetNodeContigs_IsTheDefault_AndWithoutAMergeBothRoutesAgree` (replaces `..._IsOptIn_...`; a lone read still assembles), `NodeContigs_AfterTourBusTipsAndCoverageCutoff_MatchTheCTranscription_500FurtherCases_R10` (`velvet_nodes_oracle_r10.jsonl.gz`, seed 20261215, 500 rows / 400 merged; direct `RunVelvetReadGraphNodeContigs` and the default pipeline). Re-based: `AssemblyDeBruijnFuzzTests.AssembleDeBruijn_RandomBubbleRemoval_OnlyRemovesKmers_AndIsDeterministic` and `..._ExplicitTourBus_NeverThrows_AndKeepsInputKmers` now pin `velvetNodeContigs: false` (their invariant "never invents k-mers" is the k-mer route's). MCP: `AssembleDeBruijnTests.AssembleDeBruijn_VelvetNodeContigs_DefaultIsVelvetsNodeGraph_OracleCase`. Evidence: `ASSEMBLY-DBG-001-Evidence.md` (R10-WP2).


## R10-WP8..WP10 tests (2026-12-15): real velvet / spades / idba_ud (F870-F899)

`SequenceAssembler_AssemblersRealBinary_R10WP8_Tests` (oracle `tools/review/oracles/B10/assemblers_real_oracle.py`, frozen `assemblers_real_oracle.jsonl.gz`): `Velvet_Contigs_EqualRealVelvetg` (16 assemblies, F880), `Velvet_UniqueReadEndStretch_IsNotAContig` (196-base contig of the 200-base genome, F880/F711), `IdbaUd_Contigs_EqualRealIdbaUd` (4, F890), `Spades_AssemblyGraphContigs_EqualRealBeforeRr` (4; the corpus also holds the real final contigs, which differ where PathExtend merges repeats - open A22-4, F870).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R10-WP8..WP10).
**Open (DOABLE):** SPAdes repeat resolution / PathExtend (F870, A22-4); `velvetNodeContigs = false` keeps its documented k-mer route (stretches seen once at a read end).


## R10-WP16..17 tests (2026-12-16): Velvet remainder against real velveth/velvetg 1.2.10 (F950-F959)

Oracle: `tools/review/oracles/B10/velvet_remainder_real_oracle.py` (real binaries, frozen `velvet_remainder_real_oracle.jsonl.gz`) and `tools/review/oracles/B10/velvet_mask_oracle.py` (independent Python transcription of `lowCoverageRegions` / the lower-case walk, frozen `velvet_mask_oracle.jsonl.gz`, additive embedded resources of `Seqeron.Genomics.Tests.csproj`).

| Test (`SequenceAssembler_VelvetRemainder_R10WP16_Tests`) | Asserts |
|---|---|
| `VelvethHashLength_MatchesRunC` (7 cases) | k > 31 -> 31, even k -> k-1 (`run.c`) (F950) |
| `EvenK_WithVelvethHashLength_EqualsRealVelvetg` | 12 real assemblies with an even hash length (k 14-32, no cut-off / 2 / auto) equal `AssembleDeBruijn(..., velvethHashLength: true)` (F950) |
| `LoneRead_IsNoContig_AsRealVelvetg` | 5 lone reads: real velvetg writes no contig, the default node route agrees, the k-mer route (`velvetNodeContigs: false`, no tip clipping) keeps it where the read is at least 2k - 1 long (F951) |
| `Pebble_Contigs_EqualRealVelvetg_IgnoringCase` | 24 paired assemblies (`-exp_cov auto -cov_cutoff 0 | auto`, `-ins_length`) equal real velvetg (F952; `-exp_cov auto` alone implies `-cov_cutoff auto`, so the oracle passes `-cov_cutoff 0` explicitly) |
| `CoverageMask_EqualsRealVelvetg_LetterCase` | the same 24 with `-coverage_mask 0/1/2/3/5`: every letter's case equal (>= 10 masked contigs) (F953) |
| `CoverageMask_Zero_KeepsUpperCase_AndNegativeThrows` | mask 0 = upper case; negative throws |
| `LowCoverageRegions_EqualPythonTranscription_400Cases`, `LowCoverageRegions_DegenerateInputs` | regions and case mask equal the Python walk, 400 random interval sets (340 with a region) (F953) |
| `LongReads_RockBand_EqualsRealVelvetg` | 30 `-long` assemblies (`-long_mult_cutoff` 1-3, `-long_cov_cutoff` none/1/2, `-cov_cutoff` 0/auto, exp_cov auto; 25 of the 30 differ from the same run without `-exp_cov`, so Rock Band / Pebble are active) (F954-F956) |
| `LongReadsWithPairsAndMask_EqualRealVelvetg_LetterCase` | 30 `-long` + (20 with) `-shortPaired` + `-coverage_mask` 0-2 assemblies, case included (F955-F957) |
| `LongRead_IsMarkersAndNoCoverage` | long reads add no node coverage, their marker lengths sum to at most the read's k-mer count |
| `LongReads_NeedVelvetGraph_AndValidateArguments` | long reads on the string model throw; invalid cut-offs throw; the old Rock Band path is unchanged **[Superseded (R16-WP19): the string model was retired in R21a (F1510); `velvetGraph: false` throws for every call]** |
| `LongCoverageCutoff_RemovesThinlyCoveredNodes` | `-long_cov_cutoff` removes nodes below it (every kept node >= cut-off), 0 keeps all |

MCP (`Seqeron.Mcp.Alignment.Tests.VelvetRemainderToolsTests`): `AssembleDeBruijn_VelvethHashLength_DecrementsEvenK`, `ResolveRepeatsWithLongReads_NodeGraph_DelegatesToCore_WithExpCovAuto`, `ResolveRepeatsWithReadPairs_LongReadsAndCoverageMask_DelegateToCore`. Fuzz: `AssemblyVelvetRemainderFuzzTests`. Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R10-WP16..17).
**Open (DOABLE):** `-reference` (reference sequences), `-longPaired` / `-ins_length_long` [done in R13, see below].

### R10-WP18 (F970-F971): IDBA-UD scaffolder reference quirks
`SequenceAssembler_ReferenceQuirks_R10WP18_Tests`: `ScaffoldIdba_ZeroInsertSd_DefaultLimit_StrictThrows` (sd = 0: default returns, `ThrowOnReferenceUndefinedNormalCdf` throws), `IdbaNormalCdf_Strict_ThrowsOnNaNInfAndHuge_FiniteValuesUnchanged`, `ScaffoldIdba_TrailingOddRead_IsIgnored`, `AssembleIdbaUd_Scaffolds_EqualRealIdbaUd_JitteredInserts` (real idba_ud 1.1.3 `scaffold.fa`, 3 cases), `AssembleIdbaUd_ZeroSd_RealBinaryCrashes_StrictModeThrows` (real exit -11 on 2 cases, embedded `idba_scaffold_real_oracle.jsonl.gz`). Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R10-WP18).

## R10-WP13..15 tests (2026-12-16): SPAdes paired stages (F920-F929)

Oracles: `tools/review/oracles/B10/spades_pairinfo_oracle.py` (independent transcription of `PairInfoCount`, frozen `spades_r11_pairinfo_oracle.jsonl.gz`: 20 assemblies, 28 libraries, 3450 raw points) and `tools/review/oracles/B10/spades_paired_real.py` (real spades 3.15.5 `--only-assembler`: `before_rr.fasta`, `final.lib_data`, `spades.log`; frozen `spades_r11_real_oracle.jsonl.gz`: 6 insert-size rows (7 libraries), 20 gap-closer rows, 1 driver row, 4 BayesHammer rows; reads are re-materialised from the genome + read starts/strands + substitutions).

| Test (`SequenceAssembler_DeBruijnSpadesR11_Tests`) | Asserts |
|---|---|
| `PairInfo_OracleRows_MatchTranscription` | contigs, edge set, edge length bound, per library: total / mapped / negative pairs, distinct edge pairs, usable flag, mean, deviation, median, MAD, quantiles, histogram and the complete raw paired index (first, second, distance, weight) equal the transcription on 20 assemblies / 28 libraries (multi-k, fr/rf/ff/rr) (F920-F922) |
| `PairInfo_RealBinaryRows_MatchInsertSizeBlockAndLogCounters` | `before_rr.fasta`, "Min edge length for estimation", insert size mean / deviation (6 digits), median, MAD, quantiles, the whole histogram of `final.lib_data`, "paired reads aligned to long edges" and "Edge pairs" of real spades 3.15.5 (6 assemblies, 7 libraries) (F920) |
| `GapCloser_RealBinaryRows_MatchBeforeRr` | 20 real assemblies (8 with two libraries, 3 multi-k, 18 with a filled gap): `AssembleDeBruijnSpades(..., library, additionalLibraries)` equals `before_rr.fasta` (F925) |
| `DriverIterationSettings_RowsWhereThePerKConfigurationDecidesTheContigs_MatchRealBinary` | the real row where the every-k model closes a gap at k = 21 that spades.py does not: default (`DriverIterationSettings` true) equals real, `false` differs (F926) |
| `DriverIterationSettings_SingleK_IsInsensitiveToTheFlag` | the last k is every k: the flag changes nothing for one k |
| `CorrectedPaired_RealBinaryRows_MatchTheFullSpadesPyPipeline` | 4 real `spades.py` runs WITHOUT `--only-assembler` (BayesHammer + spades-core): `AssembleDeBruijnSpadesCorrectedPaired` equals `before_rr.fasta` (F927) |
| `CorrectedPaired_ForwardsTheLibraryToTheAssembly` | the corrected pairs (left[i], right[i]) reach `AssembleDeBruijnSpades`; explicit pairs / unequal mates throw (F927) |
| `PairInfo_UniformInsertSize_EstimatesTheInsertSizeExactly` | hand-derived: 300-base fragments of a unique 1500-base genome, 100-base mates: mean 300, deviation 0, median 300, MAD 0, quantiles 300, histogram {300: n}, edge length bound 1479 = 1500 - k, raw weights sum to 2 x pairs |
| `PairInfo_FilterThresholdZero_KeepsEveryPoint_AndRawThresholdDropsRareEdgePairs` | `raw_filter_threshold` 0 keeps at least the weight of the default filter, every stored weight is positive |
| `PairInfo_NoPairOnALongEdge_IsNotUsable` | no pair on one edge: not usable, no estimate, empty raw index |
| `PairInfo_ReadsShorterThanK_AreMappedWithBwa_AndLeaveAnUnusableLibraryWithoutGraph` | a library of reads shorter than k is mapped with the BWA-mem mapper (R19a, F1452); without any (k+1)-mer the graph is empty and the library unusable |
| `PairInfo_Arguments_AreValidated`, `AssembleDeBruijnSpades_AdditionalLibraries_AreValidated` | null / even k / non-positive insert size / negative options / null or out-of-range library throw; empty reads and no library give empty results |

Fuzz (`AssemblySpadesPairInfoFuzzTests`, 2 tests, 80 + 25 random iterations): random libraries (1-3, orientations, junk reads, explicit pairs, random options) never throw except the documented `NotSupportedException` (unsupported driver combinations) and argument errors; the raw index is conjugate-symmetric, weights positive, histogram sums within the counted pairs, mean inside the histogram, quantiles ordered, results deterministic; a disabled gap closer ignores every library.

MCP (`Seqeron.Mcp.Alignment.Tests.SpadesAssemblyTests`): `AssembleDeBruijnSpades_Binding_AdditionalLibraries_AndDriverSettings_AreBound`, `EstimateSpadesPairInfo_Binding_DelegatesToCore`, the paired-library test now asserts `bayesHammer` + `pairedInsertSize` delegates to `AssembleDeBruijnSpadesCorrectedPaired` (it used to throw) and rejects a repeated mate / out-of-range index; `ToolRegistrationContractTests` lists `estimate_spades_pair_info`.

Older oracle rows (R5-R9, computed by `spades_oracle.py` with every-k gap closing / mismatch correction) pass `DriverIterationSettings = false` where they have more than one k.


## R13-WP1 tests (2026-12-16): SPAdes DistanceEstimation (F1000-F1019)

Oracles: `tools/review/oracles/B10/spades_de_oracle.py` (independent Python transcription of the stage; `synth` = 40 random graphs / libraries / raw indices, frozen `spades_r13_de_synth_oracle.jsonl.gz`; `cmprows` / `cmp` compare it with the log counters of the real binary) and the real spades 3.15.5 binary (`spades.py --only-assembler --checkpoints all`: `spades.log` counters + the saved `graph_pack_cl_*.prd` / `graph_pack_scf_*.prd`; 32 assemblies in `spades_r13_de_real.jsonl.gz`: modes rr (repeats), gap (coverage holes), ins (insert size / orientations), long (edges of 8000+ with chimeric pairs); written by `spades_paired_real.py` + `spades_de_oracle.py addsaves / genlong / packreal`).

| Test (`SequenceAssembler_DeBruijnSpadesR13_Tests`) | Asserts |
|---|---|
| `DistanceEstimation_SyntheticRows_MatchTranscription` | 40 rows: "library index size" before / after the clustered and the scaffolding filter, both "Paired info stats" passes, the final index size and every point (edges, distance, weight, variance) of the clustered and the scaffolding index equal the transcription (rows with FillMissing additions >= 8, with RemoveContradictional removals >= 2, with scaffolding points >= 20, with edges of 8000+ >= 8) |
| `DistanceEstimation_RealBinaryRows_MatchLogCountersAndSavedIndices` | 32 real assemblies (>= 28 libraries): the counters of `spades.log` and the saved clustered / scaffolding indices (the set of (gap, weight); weights only where FillMissing added nothing, see the Evidence deviation) equal the real binary's |
| `RawIndex_DistanceIsMeasuredWithPairedReadDistance_NotInsertSize` | F1000: mates of fragments of exactly the mean insert size on one edge give the raw distance 0 (not the read length) |
| `Chain_PointsNearThePathLength_ClusterAtTheGraphDistance` | hand-derived chain A -> B -> C (300, 100, 300): eleven points 395..405 of the pair (A, C) cluster at 400 = |A| + |B| with weight 11, plus the conjugate |
| `Chain_LightClusters_AreRemovedByTheWeightFilterUnlessThresholdIsZero` | weight 1 < 2 removed with the initial (e, e, 0, 0) points; threshold 0 keeps them (size = edges + 2) |
| `Chain_PointsFartherThanMaxDistanceFromEveryPathLength_AreNotAttached` | no path length within 2 x deviation of the raw points: nothing estimated |
| `Chain_ImproverAddsTheMissingPointOfTheSplitPath` | (A, C) at 400 implies (A, B) at 300 (common part of the paths); `ImprovePairedInfo = false` does not add it |
| `GapPairs_FillTheScaffoldingIndex_AndOnlyThem` | two edges without a path: nothing in the clustered index, one smoothed peak in the scaffolding index (and its conjugate); `ScaffoldingIndex = false` empties it |
| `UnusableLibraries_AreSkipped_AndInvalidOptionsRejected` | unusable library skipped, empty graph, null, negative options, an insert size below k + 2 runs (F5802) |
| `ConjugateSymmetry_AndDeterminism_OnTheSyntheticRows` | every point has its conjugate point (conj b, conj a, d - |a| + |b|) of the same weight; two runs equal |

Fuzz (`AssemblySpadesDistanceEstimationFuzzTests`, 2 tests): 120 random graphs / libraries / raw indices (loops, self-conjugate edges, edges up to 9000 k-mers): deterministic, conjugate-symmetric, `ClusteredIndexSize` = number of points, filter never grows the index, clustered weights >= threshold, the scaffolding / improver switches touch only their own index; 12 random paired read sets through the full pipeline never throw and agree with the pair info stage.

The raw-index oracle corpus `spades_r11_pairinfo_oracle.jsonl.gz` was regenerated for F1000 (`PairInfo_OracleRows_MatchTranscription`: only the `raw` field changed, all 28 libraries).

MCP (`Seqeron.Mcp.Alignment.Tests.SpadesAssemblyTests`): `EstimateSpadesDistances_Binding_DelegatesToCore` (options bound, validation, empty reads), `ToolRegistrationContractTests` (tool `estimate_spades_distances`).

## R13 tests (2026-12-16): Velvet `-reference`, `-longPaired`, `-max_coverage`, `-conserveLong` against real velveth/velvetg 1.2.10 (F1040-F1069)

Oracle: `tools/review/oracles/B10/velvet_reference_real_oracle.py` (real binaries; frozen `velvet_reference_real_oracle.jsonl.gz`: 112 `ref`, 12 `reflong`, 14 `longpaired`, 22 `options` assemblies, each with the real `Roadmaps` and `PreGraph` file). Defect F1068 (6-read repro `tools/review/oracles/B10/velvet_polyA_loop_repro.jsonl.gz`) was closed in R14c (F1190, below).

| Test (`SequenceAssembler_VelvetReference_R13_Tests`) | Asserts |
|---|---|
| `Corpus_HasTheDocumentedShape` | 112 / 12 / 14 / 22 rows |
| `RoadmapsAndPreGraph_EqualRealVelvet_ByteForByte` (4 cases: ref, reflong, longpaired, options) | the `Roadmaps` file (`printAnnotations` with the reference k-mer table, HSP anchoring, N masks) and the `PreGraph` file (reference pre-markers and their concatenation, tip protection, `SEQ` blocks) equal the real files byte for byte (F1040-F1042) |
| `Contigs_WithReferences_EqualRealVelvetg_LetterCaseIncluded` (ref, reflong) | 112 + 12 assemblies: contigs equal letter for letter (reference mappings and markers, guards of the cut-offs, `removeLowArcs`, `removeLowCoverageReferenceNodes`, `pathContainsReference`; zero-coverage reference regions are lower case) (F1043-F1045) |
| `Contigs_WithPairedLongReads_EqualRealVelvetg` | 14 `-longPaired` assemblies (`-ins_length_long` given in 11, estimated in 3; 2 with a reference, 5 with paired short reads) (F1060-F1064) |
| `Contigs_WithMaxCoverageAndConserveLong_EqualRealVelvetg` | 22 assemblies with `-max_coverage` and / or `-conserveLong` (F1065-F1067) |
| `ReferenceWithNRun_PolyAReadHitsTheNeverRecordedSlots_AsRealVelveth` | real files of a reference with a 10-N run and a read with a poly-A start: the read is cut at "reference 0", the real `PreGraph` has 0 nodes (F1041) |
| `PalindromicReference_LastGroupOfTheKmerTable_IsAsRealVelveth` | real files of a palindromic reference whose last k-mer pair looks unique (offset quirk) (F1041) |
| `PartlyCoveredReference_ContigWithMaskedEnd_IsTheRealVelvetgs` | reads over the first half of a 300-bp reference: the contig equals the real velvetg's, its uncovered end lower case (pre-nodes of a reference exist only where reads annotate it) (F1043-F1044) |
| `References_EmptyList_IsTheSameAsNone`, `References_OnTheOlderStringModel_Throw`, `LongReadLibrary_Validation`, `MaxCoverage_Negative_Throws_AndZeroKeepsOnlyUncoveredNodes` | argument contract (node graph only, odd k; pair indices; insert / 10 >= 1; negative / NaN cut-off) |

Fuzz (`AssemblyVelvetReferenceFuzzTests`): `References_NodeGraph_NeverThrows_IsDeterministic_AndContigsAreWellFormed` (3 x 25 seeds: exact / reverse-complement / diverged / partial / palindromic / N-run / poly-A / shorter-than-k references, poly-A reads, long reads and long pairs, `-max_coverage`, `-conserveLong`, masks), `CoverageMask_NeverChangesTheUpperCaseText_WithReferences`, `EmptyReferenceList_IsNoReference`, `DegenerateInputs_DoNotThrow`.
MCP (`Seqeron.Mcp.Alignment.Tests.VelvetReferenceToolsTests`): `References_Binding_EqualsRealVelvetg_AndDelegatesToCore`, `References_WithTheOlderModel_ThrowsArgumentException`, `LongPairs_MaxCoverage_ConserveLong_DelegateToCore`.
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R13-WP). Mutation check of the corpus (functions / quirks removed in turn, rows that then differ): see Evidence.
**Open (DOABLE):** none of `-sam` / `-bam`, `-strand_specific`, `-alignments`, `-amos_file`, `stats.txt` / `LastGraph` / `Graph2` (closed by R15b below; F1068, the multi-k driver, `-exportFiltered` and `-unused_reads` by R14c).

## R14c tests (2026-12-16): F1068 root cause (F1190), multi-k driver (F1191), `-exportFiltered` / `-unused_reads` (F1192)

Oracles (real velveth / velvetg 1.2.10): `velvet_polyA_loop_real_oracle.py` (51 assemblies), `velvet_multik_real_oracle.py` (40 calls on 20 `m,M,s` specs), `velvet_exports_real_oracle.py` (72 assemblies); frozen `.jsonl.gz` in `TestData/Assembly`.

| Test (`SequenceAssembler_VelvetPolyALoop_R14c_Tests`) | Asserts |
|---|---|
| `Corpus_HasTheDocumentedShape` | 51 rows, row 0 = the audit repro |
| `Contigs_EqualRealVelvetg_OnReadsThatStartWithAPolyAStretch` | contigs equal the real velvetg's on 51 assemblies (the repro, 40 variants the guarded port failed on, 10 it passed) |
| `AuditRepro_GivesTheRealSingleChimericContig` | 6 reads, k = 17: one 78-bp contig (real), not 64 + 59 |
| `MappingArrayChunkHeader_IsTheGlibcChunkSizeField` (4 cases), `MappingArrayChunkHeader_ExceedsEveryPathLength` (4 cases) | the value read at index -1 of the mapping array (817 for MAXREADLENGTH 100; glibc formula for the others); larger than every path length |
| `Fuzz_PolyAStartedReadSets_AreDeterministicAndWellFormed` (3 seeds x 40 sets) | deterministic, ACGT only, contigs at least 2k - 1 |

| Test (`SequenceAssembler_VelvetMultiK_R14c_Tests`) | Asserts |
|---|---|
| `Corpus_HasTheDocumentedShape` | 36 `ok` + 4 `error` calls, 18 distinct specs |
| `HashLengths_EqualTheDirectoriesOfTheRealVelveth` | `VelvethHashLengths(m, M, s)` = the directories real velveth created, in order |
| `HashLengths_WhereTheRealVelvethCreatesNoDirectory_Throw` | `m >= M` throws (velveth: "hashLengthMin < hashLengthMax is required") |
| `Contigs_OfEveryHashLength_EqualTheRealVelvetg` | per k, contigs equal the real velvetg's on `DIR_k` (more than 80 hash lengths) |
| `Driver_PerK_IsTheSingleKRun`, `HashLengths_Examples` (8), `HashLengths_Invalid_Throw` (6) | the driver equals the single-k run; the clipping / decrement / step rules; invalid input |
| `Fuzz_HashLengths_AreOddIncreasingAndBelowTheEnd` (3 seeds x 600 specs) | odd, <= 31, below min(M, 32), first = clipped m, constant step |

| Test (`SequenceAssembler_VelvetExports_R14c_Tests`) | Asserts |
|---|---|
| `Corpus_HasTheDocumentedShape` | 72 rows (>= 15 with low-, >= 7 with high-coverage files) |
| `ReadUsage_EqualsRealVelvetg` | "using u/n reads" and the ids of `UnusedReads.fa` equal on 72 assemblies |
| `FilteredContigs_EqualTheRealFiles` | `lowCoverageContigs.fa` / `highCoverageContigs.fa` sequences equal (orientation and removal order) |
| `Report_DoesNotChangeTheContigs`, `Report_NullIsTheDefault_AndEmptyInputGivesAnEmptyReport` | the report is a by-product |
| `Fuzz_ReadUsage_IsConsistent` (3 seeds x 15 sets) | used + unused = reads; ids ascending, unique, in range |

MCP (`Seqeron.Mcp.Alignment.Tests.VelvetMultiKToolsTests`, 8 tests): `kMax` / `kStep` delegate to the core and report the last hash length, no `HashLengths` for a single k, `kStep` without `kMax` / the older model / `kMax` not above the first hash length throw; `runReport` delegates to the core, is off by default, throws with `kMax` or the older model.
F1190 variants: the three Python-transcription corpora keep their guarded rows for the default (published text) and have `*_binary` twins recomputed by `tools/review/oracles/B10/refresh_tourbus_header_corpora.py` (11 of 300, 2 of 150, 2 of 150 rows changed); `ExplicitTourBus_NodesArcsMergesAndKmers_MatchTheCTranscription_300Cases`, `ReadOrderGraph_NodesArcOrderCoverageAndTourBus_MatchTheCTranscription_150Cases` and `ReadStarts_ThroughTheTourBus_ConcatenationAndClipping_MatchTheCTranscription_150Cases` run both (`binary` = opt-in `emulatePackagedVelvetgUnguardedRead`); the real-binary classes of R14c run the opt-in, and `AuditRepro_WithoutTheOptIn_IsThePublishedTextsResult` asserts the default (59 + 64 bp).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R14c).


## R15b tests (2026-12-16): `-strand_specific` (F1250), `-sam` / `-bam` (F1251), velvetg output files (F1252-F1254)

Oracle: the real velveth / velvetg 1.2.10 (+ samtools for the BAM text), `tools/review/oracles/B10/velvet_sam_strand_real_oracle.py` and `velvet_files_real_oracle.py`; frozen `velvet_sam_strand_real_oracle.jsonl.gz` (32 `strand`, 32 `sam` rows) and `velvet_files_real_oracle.jsonl.gz` (36 rows), loaded through `Helpers/OracleData.cs`.

| Test (`SequenceAssembler_VelvetSamStrand_R15b_Tests`) | Asserts |
|------|---------|
| `Corpus_HasTheDocumentedShape` | 32 + 32 rows; at least 12 paired and 8 reference `strand` rows; 200+ SAM records with a D / I CIGAR; the real Sequences files keep at most one M line per read |
| `StrandSpecific_RoadmapsAndPreGraph_EqualRealVelvet` | Roadmaps (header `double_strand` 0) and PreGraph byte for byte on 32/32 |
| `StrandSpecific_Contigs_EqualRealVelvet` | contigs of all 32 rows, the 6 rows with an A^k read start included (F1255 closed by F1480) |
| `StrandSpecific_DiffersFromDoubleStrandRoadmaps_OnPairedReads` | the flag changes the hashing (control) |
| `SamReader_EqualsTheRealSequencesFile`, `BamReader_EqualsTheRealSequencesFile_AndTheSamReader` | names, categories, sequences and `M` lines of `readSAMFile` / `readBAMFile` = the real Sequences file on 32/32 rows; the published (accumulating) mapping rule gives reads with several lines |
| `SamBam_RoadmapsAndPreGraph_EqualRealVelvet(false/true)` | Roadmaps (SAM and BAM) and PreGraph byte for byte, M lines feeding `getMostAppropriateHit`, last read of the set without mappings |
| `SamBam_Contigs_EqualRealVelvet(false/true)` | contigs of the whole run on SAM and BAM input = real velvetg |
| `SamMappings_AreNeeded_ByAtLeastOneRow` | dropping the M lines changes real Roadmaps |

| Test (`SequenceAssembler_VelvetFiles_R15b_Tests`) | Asserts |
|------|---------|
| `Corpus_HasTheDocumentedShape` | 36 rows; at least 4 two-library, 12 reference, 8 long-read rows |
| `StatsTxt_EqualsRealVelvetg`, `LastGraph_EqualsRealVelvetg`, `Graph2_EqualsRealVelvetg`, `AmosFile_EqualsRealVelvetg`, `ContigAlignments_EqualRealVelvetg` | each file byte for byte on 36/36 (alignments on the 12 reference rows) |
| `SequenceAssembler_VelvetPebble_Tests.AppendGap_OnThePositiveNode_..._TwinWithThymine` (changed) | `addBufferToDescriptor`: adenine on the node, thymine in front of the twin (was adenine on both) |

Fuzz (`AssemblyVelvetSamStrandFuzzTests`): `Reader_RandomSam_IsDeterministic_AndConsistent` (40 random SAM files, paired and single: deterministic, ACGTN only, pairs consecutive and odd-category, packaged rule = last published mapping), `StrandSpecific_RandomPairs_NeverThrows_AndIsDeterministic`, `FileTexts_RandomReads_AreWellFormed_AndDoNotChangeTheContigs`.
MCP (`Seqeron.Mcp.Alignment.Tests.VelvetSamStrandToolsTests`, 5 tests): `samLines`, `strandSpecific`, `exportFiles` delegate to the core; invalid combinations throw.
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R15b).

## R14 tests (2026-12-16): SPAdes edge-id numbering (F1160-F1169)

`SequenceAssembler_SpadesEdgeIdOrder_Tests` (Genomics.Tests): `Xxh3_64_MatchesLibxxhashVectors` (147 vectors of the system libxxhash, `xxh3_64_vectors.jsonl.gz`), `Xxh3_64_Rejects_UnsupportedLengths`, `Words_PackLowNucleotideInLowBits`, `Segment_IsMultiplyHighOfHash_AndSingleSegmentIsZero`, `InitialEdges_MatchIndependentTranscription_Ids2iPlusOffset` (48 rows, `spades_r14_edgeid_oracle.jsonl.gz`, segments 10 and 40; edge list and ids `2*i` equal the Python transcription whose ids equal the real GFA ids), `InitialEdges_FirstEdgeOfPairIsLargerStrand`, `KmerIndexOrder_ReproducesRealSpadesContigs_TipTiesAndPerfectLoops` (11 real spades 3.15.5 `before_rr.fasta` rows: the tip-tie rows of F1096 and 4 circular genomes; `spades_r14_tipties_real.jsonl.gz`; the sorted numbering must differ on at least one row), `Options_DefaultsAndValidation`, `KmerIndexOrder_SegmentCountChangesIdsNotTheEdgeSet`.
MCP (`Seqeron.Mcp.Alignment.Tests.SpadesEdgeIdOrderTests`): `KmerIndexEdgeOrder_DelegatesToCore_AndDefaultIsTheSpadesNumbering` (R15a: renamed from `..._AndDefaultIsUnchanged`; the default and `kmerIndexEdgeOrder: true` equal the core `KmerIndex`, `false` equals `SortedSequence`), `KmerIndexSegments_BelowOne_Throws`.
Oracles: `tools/review/oracles/B10/spades_edgeid_oracle.py` (`vectors`, `edges`, `verify` against the real binary, `gen`, `real`); `spades_tipties_real_oracle.py` (generator of the real rows).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R14). The default flip (F1167) and F1168 are done in R15a (below).

## R14a tests (2026-12-16): SPAdes RepeatResolution / PathExtend for paired-end libraries (F1120-F1159)

Oracles: `tools/review/oracles/B10/spades_pe_oracle.py` (independent Python transcription of the whole stage; `synth` = the 40 random graphs / libraries of `spades_r13_de_synth_oracle` with the clustered / scaffolding indices of the DistanceEstimation oracle, frozen `spades_r14_pe_oracle.jsonl.gz`; `pack` = real rows), `spades_ssw_oracle.py` (`gen` = 400 random alignment pairs, frozen `spades_r14_ssw_oracle.jsonl.gz`) and the real spades 3.15.5 binary (`spades_r14_pe_real.jsonl.gz`: 33 generated assemblies with the real `contigs.fasta`, `scaffolds.fasta` and the ids of the real graph; `spades_r13_de_real.jsonl.gz`: 32 rows with `contigs.fasta`).

| Test (`SequenceAssembler_DeBruijnSpadesR14_Tests`) | Asserts |
|---|---|
| `PathExtend_RealBinaryRows_FinalContigsAndScaffoldsEqual` | 33 real assemblies (12 coverage-gap, 6 repeat, 6 insert-size / orientation, 9 tandem repeat; >= 8 with N-filled scaffolds, >= 10 where contigs were joined, >= 3 with two libraries): with the edge ids of the real graph the canonical contig and scaffold sets and the contig order by length equal the real `contigs.fasta` / `scaffolds.fasta`; with the port's own ids at most 3 rows differ (the ties SPAdes breaks by its ids, F1124) |
| `PathExtend_RealBinaryRows_WithTheKmerIndexEdgeNumbering_NeedNoRemapping` | `SpadesEdgeIdOrder.KmerIndex` (F1160) gives SPAdes' ids: the tandem rows and every third other row equal the real files without remapping |
| `PathExtend_RealBinaryRowsOfTheDistanceEstimationCorpus_FinalContigsEqual` | gap, long-edge and a third of the repeat / insert-size rows of the R13 corpus (>= 18): final contig sets equal (>= 4 gap-joined) |
| `PathExtend_OracleRows_EqualPythonTranscription` | the 40 random graphs: contigs, scaffolds and every path (edges and gaps, up to strand) equal the transcription (>= 6 rows with N, >= 40 multi-edge paths, >= 8 paths with a non-zero gap) |
| `Ssw_RandomPairs_EqualPythonTranscription` | 400 random pairs: score, query / reference begin and end, number of matches equal (>= 300 aligned) |
| `Ssw_Known` (3 cases) | hand-derived: identical 10-mers (score 10, 0..9); a 9-base overlap after 5 unrelated bases; the 4-mer ACGT between unrelated flanks |
| `Ssw_NoSimilarity_ReturnsNull` | no positive local score and empty inputs give no alignment |
| `HammingGapAnalyzer_FindsThePlantedOverlap_ShortestSixIsNotPreferred` | a planted 12-base overlap gives -12; a poly-T edge gives the invalid description |
| `LaGapAnalyzer_FindsTheOverlap_OfTheLocalAlignment` (4 cases) | exact, one substitution, one insertion, one deletion in a 20-base overlap: -20, -20, -21, -19 with no trimming (hand-derived from the optimal local alignment and the identity / flank rules) |
| `LaGapAnalyzer_RejectsLowIdentityAndNoOverlap` | every third base changed (identity < 0.9) and an unrelated edge: invalid |
| `CompositeGapAnalyzer_FarGapsPass_NegativeGapWithoutOverlapIsRejected_NearGapGetsTheArtificialGap` | above the may-overlap threshold the gap is kept, no overlap gives `max(gap, 10)`, below `must_overlap` invalid |
| `DijkstraGapCloser_UniquePath_ClosesTheGapWithTheGraphEdges` | hand-derived: A -> B -> C with a non-final gap A..C: the unique path B is inserted, gaps 0; a final gap and a polisher bound below the path length leave the path alone |
| `DijkstraGapCloser_Bubble_KeepsTheGap_CommonPrefixIsInserted_BridgeEdgeIsInserted` | hand-derived: a bubble keeps the gap (no common prefix, no 300+ edge); A -> P -> {B1, B2} -> C inserts P and leaves the gap `max(k + 10, 20)` = 20; A -> {X1, X2} -> D (400) -> {Y1, Y2} -> C inserts the bridge D with gaps 20 and 30 |
| `ExtendSpadesPaths_Guards_AndEmptyInputs` | null guard, empty reads |
| `PathExtend_NoScaffolding_HasNoGaps_OnTheCoverageGapRows` | `Scaffolding = false` on the coverage-gap rows: no N, no gaps (they come only from the scaffolding extender there) |
| `PathExtend_ScaffoldingFindsTheOverlapOfAGappedGenome` | scaffolding joins the contigs of a coverage-gap row; without it they stay apart |

Fuzz (`AssemblySpadesPathExtendFuzzTests`, 2 tests): 10 random genomes (repeats, inverted repeats, holes) with one or two simulated libraries: deterministic, every canonical edge on a scaffold path, every contig a piece of a scaffold (either strand), gap-free paths spell the concatenation of their edges, no N in the contigs with or without scaffolding; 400 random SSW pairs: coordinates inside the sequences, score <= matches.

MCP (`Seqeron.Mcp.Alignment.Tests.SpadesAssemblyTests`): `EstimateSpadesPaths_Binding_DelegatesToCore` (options bound, validation, empty reads), `ToolRegistrationContractTests` (tool `estimate_spades_paths`).

Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R14a: sources, mutation of the corpora, declared deviations). **Open (DOABLE):** long-read / contig libraries and the other pipelines (F1131; mate-pair libraries and path filtration: R15c below).

## R15c tests (2026-12-16): PathExtend with hq-mate-pair libraries (F1280-F1288), path filtration (F1300)

Oracles: `tools/review/oracles/B10/spades_pe_oracle.py` (independent Python transcription of the mate-pair part; `synth_mp` = 30 random graphs with a paired-end library clustered by the DistanceEstimation oracle and one or two hq-mate-pair libraries with a random raw index, one without an insert size estimate; frozen `spades_r15c_mp_oracle.jsonl.gz`), `spades_mp_real.py` (generator + real spades 3.15.5 runner: `--hqmp1-*` libraries, fr / rf; 114 assemblies generated, 113 equal, 22 frozen in `spades_r15c_mp_real.jsonl.gz` with the real `contigs.fasta`, `scaffolds.fasta` and the unique-edge counters of `spades.log`), `spades_pe_variants_real.py` (spades-core re-run on a patched generated config: `path_cleaning_presets`; frozen `spades_r15c_filter_real.jsonl.gz`, 7 rows x 7 variants).

| Test (`SequenceAssembler_DeBruijnSpadesR15c_Tests`) | Asserts |
|------|---------|
| `MatePairs_RealBinaryRows_ContigsScaffoldsAndUniqueStoragesEqual_AndEveryKnobMatters` | 22 real rows (long / short / multi / tangle; fr and rf; one and two mate-pair libraries; k 21, 25, 33, 21+33): `before_rr`, `contigs.fasta`, `scaffolds.fasta` (sets and order by length), every unique-edge storage (cutoff, edges, length, total length) and the number of mate-pair extenders equal the real run, DistanceEstimation skips the mate-pair libraries; mutations change real rows (one storage series 15, no uniqueness analyser 2, polisher gap 0 22 of 22) |
| `MatePairs_RealBinaryRow_WithTheLibrariesAsPairedEnd_DiffersFromTheMatePairRun` | the same reads with the library declared paired-end: same insert size estimate, filtered raw index (fewer points), different scaffolds, no unique-edge storage |
| `MatePairs_OracleRows_EqualPythonTranscription` | 30 random graphs: contigs, scaffolds and the paths with their gaps equal the transcription; six knob changes (graph bonus 8, relative cutoff 20, uniqueness analyser 25, storage series 18, polisher gap 7, non-uniform variation 17 of 30 rows) change the same number of rows as in Python |
| `UniqueEdgeStorage_LongEdgesWithTheCoverageOfTheMedianOfTheLongEdges`, `_TheCoverageBoundsAreExclusive_AndTheLengthBoundIsInclusive`, `CoverageUniformity_TheMedianIsTheElementBeforeTheHalfLength_TheAnalyzerTakesTheNextOne` | hand-derived storages, strict coverage window, `>=` length, `coverages[i - 1]` against `coverages[i]`, uniformity fraction |
| `ExtensionChooser2015_UniqueNextEdge_GapFromTheMedianDistance_AndTheBackwardCheck`, `_TheGraphConnectedCandidateCountsTwice` | hand-derived: weight threshold 2, relative cutoff, gap = median distance - length, minimum k + 10, shortened by the edges after the last unique one, backward check, graph-connection bonus |
| `UsedUniqueStorage_AUniqueEdgeIsUsedOnce_AndARepeatedPrefixMarksTheCycle` | `TryUseEdge`: non-unique edges always added, a used unique edge refused, the cycle flag |
| `MatePairGapCloser_FollowsTheEdgesThatTheMatePairsOfTheLastUniqueEdgePrefer` | hand-derived: 5-fold preference, no preference keeps the gap, small / final gaps and a short polisher bound untouched, gap 0 when the inserted edges reach the target |
| `PathFiltration_LengthCutoff_...`, `_CleanPaths_EachOfTheThreeConditions`, `_DefaultCleansTheFinalPaths_OtherPresetsReturnTheirCopy`, `_RealBinaryRows_FinalContigsAndScaffoldsEqual` | `GetLengthCutoff`, the three conditions on isolated single-edge paths (cutoffs 125 / 155 / 145 at k = 5, RL = 100), the `default` / other preset semantics (every path removed: no scaffolds, contigs = canonical edges), 7 real rows x presets default / hard / soft / three synthetic ones equal (changed rows 1 / 0 / 0 / 3 / 2 / 2; three rows end with no path: contigs = edge sequences, no scaffolds) |
| `MateLibraries_WithoutAPairedEndLibrary_AreNotSupported_AndTheTypeIsValidated` | `NotSupportedException` (HasOnlyMP), unknown library type, option defaults |

Fuzz (`AssemblySpadesMatePairFuzzTests`): 6 random genomes (3-5 unique segments, repeats forward / reverse-complemented) with a paired-end and one or two hq-mate-pair libraries (fr / rf): deterministic, only the paired-end library is estimated, storages conjugate-symmetric with edges >= the cutoff and cutoffs decreasing to 500, every canonical edge on a scaffold path, contigs pieces of scaffolds, gap-free paths spell their edges.

MCP (`Seqeron.Mcp.Alignment.Tests.SpadesAssemblyTests`): `EstimateSpadesPaths_HighQualityMatePairs_DelegatesToCore` (library `type`, unique-edge storages, option binding, validation of `mate-pairs` and of a mate-pair library without paired-end library), `ToolRegistrationContractTests`.

Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R15c). **Open (DOABLE):** long-read / contig libraries, `use_coordinated_coverage`, strand-specific selection, a real row that pins SSW against Hamming, scaffold graph output (F1131).

## R15a tests (2026-12-16): default `KmerIndex` numbering, early tip clipper gate, regenerated oracle corpora (F1220-F1229)

Oracles: `tools/review/oracles/B10/spades_oracle.py` (now numbers the edges like `spades-core`; `SPADES_EDGE_ORDER=sorted` = the earlier numbering; `regen KIND OLD OUT` recomputes the expected values of the cases of an earlier corpus; `spades_covmodel_oracle.skew_pdf` replaces `scipy.stats.skewnorm.pdf` bit-identically); real spades 3.15.5 rows `spades_r15_earlytc_real.jsonl.gz` (11 rows: held-out seed 11 row c20 and 3-k / `25,41` / `21,33` rows of seeds 12 and 13, with `earlyTcKs` read from the real `spades.log`) and `spades_r15_driver_real.jsonl.gz` (9 rows of `spades_paired_real.py` seeds 15001 / 15002, `KS=21,33 ERR=0.01`, mode `gap`: rows where the every-k configuration differs from the real binary). The 13 corpora `spades_oracle`, `spades_r5_{oracle,parallel_big,extras,hec}_oracle`, `spades_r6_{mismatch,topology,red,ctc}_oracle`, `spades_r7_{cbr,rcc,mfec}_oracle`, `spades_r9_gapcloser_oracle` (2201 rows) are regenerated with `regen` (158 rows with a changed `expected`; `expectedNoRed` / `expectedNoCtc` of the R6 rows and `expectedNoGapCloser` of the R9 rows are recorded fields now); the sorted regeneration equals the committed corpora byte for byte except the 277 `gc` options of the early-clipper rows and one R9 `expectedNoLibrary`.

| Test | Asserts |
|---|---|
| `SequenceAssembler_DeBruijnSpadesR15a_Tests.GapCloserEnabledAt_FollowsSpadesPy_LastKAndKFrom55_EveryKWithoutTheDriver` | `[21,33,55,77]` -> false, false, true, true; `[21,33]` -> false, true; a single k is the last k; `DriverIterationSettings = false` -> every k; `GapCloser.Enabled = false` -> none |
| `..._EarlyTipClipper_IsOnByDefault_AndBuiltOnlyWhereTheGapCloserIsNot` | default true; early stage at `[21,33]` of `[21,33,55]`, at `[21]` of `[21,33]`, none for a single k, `[21,33]` of `[21,33,55,77]`; off with `EarlyTipClipper = false`; none without the driver settings and an enabled gap closer; every k when the gap closer is disabled |
| `..._RealSingleEndRuns_EarlyTipClipperStages_EqualTheSpadesLog_AndTheContigsEqualBeforeRr` | 11 real rows: the stage list equals the `PROCEDURE == Early tip clipping` blocks of the real log; default contigs equal `before_rr.fasta`; without the early clipper exactly one row (held-out `s11_c20`, F1168) differs |
| `..._DefaultEdgeNumbering_IsTheSpadesNumbering_OnTheOracleRows` | default = explicit `KmerIndex` on the 11 tip-tie rows; explicit `SortedSequence` differs on >= 1 |
| `..._KmerIndexNumbering_RejectsK128_ButSortedSequenceStillAssembles` | k = 129 throws with the default, assembles with `SortedSequence` |
| `SequenceAssembler_SpadesEdgeIdOrder_Tests.KmerIndexOrder_ReproducesRealSpadesContigs_TipTiesAndPerfectLoops` (changed) | the default equals the real contigs on 11/11 rows and equals the explicit `KmerIndex`; `SortedSequence` fails on >= 1 |
| `SequenceAssembler_SpadesEdgeIdOrder_Tests.Options_DefaultsAndValidation` (changed) | `EdgeIdOrder` default `KmerIndex` |
| `SequenceAssembler_DeBruijnSpadesR14_Tests.PathExtend_RealBinaryRows_FinalContigsAndScaffoldsEqual` (changed) | default numbering equal on 33/33 without remapping (F1225), `SortedSequence` in [rows - 3, rows - 1] |
| `SequenceAssembler_DeBruijnSpadesR14_Tests.PathExtend_RealBinaryRows_WithTheDefaultEdgeNumbering_NeedNoRemapping` (renamed) | tandem rows and every third row through `AssembleDeBruijnSpadesPathExtend` with default options equal the real files |
| `SequenceAssembler_DeBruijnSpadesR11_Tests.DriverIterationSettings_RowsWhereThePerKConfigurationDecidesTheContigs_MatchRealBinary` (re-pinned) | 10 rows (R11 + `spades_r15_driver_real`): default equals real 10/10, every-k differs on >= 9 |
| `SequenceAssembler_DeBruijnSpadesR9_Tests.AssembleDeBruijnSpades_PairedLibraryRows_MatchOracle` (changed) | `gap_closer_enable false` rows equal the recorded `expectedNoGapCloser` |
| `SequenceAssembler_DeBruijnSpadesR9_Tests.AssembleDeBruijnSpades_EarlyTipClipper_StaysOffWithAnEnabledGapCloser` (extended) | `SpadesEarlyTipClipperKs` empty for a single k, `[15]` with the gap closer disabled |
| `SequenceAssembler_DeBruijnSpadesR5_Tests` option mapping (changed) | rows with `gc.enabled = false` run with `GapCloser.Enabled = false` |

MCP (`Seqeron.Mcp.Alignment.Tests.SpadesEdgeIdOrderTests`) as above; `earlyTipClipper` default true (descriptions in `docs/mcp/tools/alignment/assemble_de_bruijn_spades.{md,mcp.json}`).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R15a).


## R16-WP1 (2026-12-16): D1 / A23-13 tests
`SequenceExtensions_ReverseComplementAcgt_R16WP1_Tests` (`ComplementAcgt_NonAcgtToA_EqualsSpadesAndIdbaHelpers_OnEveryChar`, `ComplementAcgt_PassThrough_EqualsVelvetGraphComplement_OnEveryChar`, `ReverseComplementAcgt_NonAcgtToN_EqualsPathExtendAndHammerHelpers`, `ReverseComplementAcgt_FoldCaseNonAcgtToA_EqualsVelvetAlignmentReaderHelper`, `ComplementAcgt_NonAsciiFold_LongSAndKelvinAreNeverACgtLetters`): the removed helpers are kept verbatim in the test and compared cell by cell. `SequenceAssembler_NonAsciiFold_R16WP1_Tests` (`BuscoMiniprotGenes_ProteinWithLongS_KeepsItAsUnknownResidue_NotS`, `BuscoMiniprotGenes_AsciiProtein_IsUpperCased`, `VelvetPebbleCanonicalMasked_LongSIsNotFoldedToS`, `EmbossMatrixName_LongSLookAlike_IsRejected_AsciiCaseStillAccepted`, `VelvetReferenceMask_AcgtOnlyFold_LowerCaseAcgtStillCounts`).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R16-WP1 addendum).

## R16-WP15 tests (2026-12-16): the Velvet leftovers (F1480-F1484; F1255 closed)

Oracle: the real velveth / velvetg 1.2.10 (+ samtools for the BAM text) and the real glibc 2.39 `qsort`: `tools/review/oracles/B10/velvet_strand_polya_real_oracle.py` (60 rows), `velvet_sam_limits_real_oracle.py` (32), `velvet_read_formats_real_oracle.py` (72), `velvet_sam_strand_refs_real_oracle.py` (40), `glibc_qsort_oracle.py` (120); frozen as `TestData/Assembly/*.jsonl.gz`, loaded through `OracleData`.

| Test (`SequenceAssembler_VelvetLeftovers_R16Wp15_Tests`) | Asserts |
|------|---------|
| `StrandPolyACorpus_HasTheDocumentedShape` | 60 rows, at least 45 paired (50), at least 20 with a k-mer in two pre-graph nodes (the case the first-of-group lookup decides) |
| `StrandPolyA_RoadmapsAndPreGraph_EqualRealVelvet` | Roadmaps and PreGraph byte for byte on 60/60 |
| `StrandPolyA_Contigs_EqualRealVelvetg(false/true)` | contigs of 60/60 real strand-specific assemblies, published text and packaged-binary emulation alike (F1480) |
| `StrandPolyA_MinimalReproduction_GivesTheRealContig` | the delta-debugged F1255 case (4 pairs, k = 17): one contig of 80 bp as real velvetg (old: 92 + 80) |
| `SamLimitsCorpus_HasTheDocumentedShape` | at least 6 SAM lines the real velveth dies on (SIGSEGV), 8 BAM records it aborts on (SIGABRT), 4 long CIGARs it accepts |
| `FixedBuffers_Emulation_MatchesTheRealOutcome` | `emulatePackagedFixedBuffers` throws exactly where the real binary dies (SAM line of 4999+ characters; BAM read 5000+ / CIGAR text 5000+) and reads the others as the real Sequences file (names, categories, sequences, M lines) (F1482) |
| `FixedBuffers_Default_ReadsTheLongRecords` | the default has no limit |
| `FixedBuffers_SamContinuationPiece_IsAHeaderWhenItStartsWithAt_AndACrashOtherwise` | the 4998 / 4999 character boundary; a continuation piece starting with `@` is a header (real velveth: exit 0) |
| `GlibcMergeSort_EqualsTheRealGlibcQsort_OnInconsistentComparators` | 120 inputs of the real libc `qsort` (ctypes): `compareRefCoords` and integer keys; LINQ `OrderBy` differs on at least one (F1484) |
| `StrandSpecificReferenceTable_EqualsTheRealSequencesFile` | 40 strand-specific `-sam` reference sets: M lines equal on the successful ones, the overlapping ones refused by both |
| `ReadFormatsCorpus_HasTheDocumentedShape`, `ReadFiles_SequencesFile_EqualsRealVelveth` | Sequences file byte for byte on 61 accepted calls (FastA multi-line / lower case / IUPAC / CRLF, FastQ, raw, raw.gz, gzip given to `-fasta`, `-fmtAuto`, `-separate`, `-interleaved`, several categories), the 10 refused calls throw, Roadmaps of the single-library calls equal (F1483) |
| `SequencesFileText_RoundTrips_ThroughImportReadSet`, `ReadSequencesFileText_IncludesTheHeaderInTheLengthLimit_AsTheCountingPassDoes` | `importReadSet` of the written text gives the reads, categories and pairs; the 32767 limit counts the header |
| `ReadFiles_RawSeparate_AndBzip2Auto_AreRefused`, `ReadFiles_InterleavedAndSeparatePairs_GiveTheSameReadOrderOfPairs` | raw `-separate`, bzip2, raw lines of 4999+ characters, right file too few / too many; interleaved = separate |
| `SequenceAssembler_VelvetSamStrand_R15b_Tests.StrandSpecific_Contigs_EqualRealVelvet` (changed) | no row is skipped any more: 32/32 |

Fuzz (`AssemblyVelvetLeftoversWp15FuzzTests`): `ReadFiles_RandomFasta_PlainAndGzipAndAuto_AgreeAndRoundTrip` (60 random files: plain = gzip = auto, ACGTN only, Sequences text round trip), `ReadFiles_RandomFastq_MatchesTheFastaOfTheSameReads`, `FixedBufferEmulation_RandomSam_ThrowsExactlyWhenALineIsTooLong`, `GlibcMergeSort_RandomInput_IsAPermutation_StableForConsistentComparators_AndDeterministic`.
MCP (`Seqeron.Mcp.Alignment.Tests.VelvetLeftoversToolsTests`, 4 tests): `readFiles` (fasta interleaved, `-separate` + auto) delegates to the core and equals the `pairs` route; invalid format / category / combinations throw; `emulatePackagedFixedBuffers` throws on a long SAM line and only when asked.
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R16-WP15).

## R16-WP10 tests (2026-12-20): `spades.py` driver options (F1390-F1397)

Oracle: real spades 3.15.5 (`spades_modes_real.py`, `spades_r16_modes_real.jsonl.gz`, 84 rows). Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R16-WP10).

| Test (`SequenceAssembler_SpadesDriverModes_R16WP10_Tests`) | Asserts |
|---|---|
| `AutoKSizes_FollowTheDriverRule` (12), `AutoKSizes_SingleCell_KeepsTheShortList` (3), `DriverKSizes_ExplicitList_...`, `EstimatedReadLength_...` | the rule table, the `k < RL` filter, sorting, the 10,000-read sample |
| `AutoK_RealRows_ChooseTheKDirectoriesOfTheBinary`, `AutoK_RealRows_AssembleLikeTheBinary`, `AutoK_NoReads_...` | `K*` directories of 26 rows (both modes), contigs = `before_rr.fasta`, too-short reads rejected |
| `Careful_RealRows_MatchTheBinary`, `Careful_RealRows_InitialCleaningHasNoTipClipperOrEcRemover` | 24 + 8 rows; the 8 rows separate the old and the new configuration |
| `Isolate_RealRows_MatchTheBinary_AndEqualCarefulOfTheGraph`, `Isolate_RejectsCareful_LikeSpadesPy` | isolate == careful == binary; error |
| `SingleCell_RealRows_MatchTheBinary` | `--sc` and `--sc --careful` on 24 rows (13 differ from default) |
| `CoverageCutoff_ParsesLikeTheDriver`, `CoverageCutoff_RealRows_MatchTheBinary` | parsing; off / auto / value on 16 rows |
| `DisableRr_RealRows_ContigsAreBeforeRr_AndThereAreNoScaffolds` | 10 rows; default keeps the resolution |
| Changed: `AssembleDeBruijnSpades_ArgumentValidation`, `PairInfo_Arguments_AreValidated`, MCP `SpadesAssemblyTests` null-`kSizes` asserts | null `kSizes` = `-k auto` (was an exception) |

Fuzz (`AssemblySpadesDriverModesFuzzTests`, 3): random reads with `-k auto` / modes / cutoffs (invariants, determinism, isolate = careful), `--disable-rr` equals the graph edges, `--sc` + mate-pair library and isolate + careful rejected. MCP (`SpadesDriverModesTests`, 5): omitted `kSizes`, `mode`, `coverageCutoff`, `disableRepeatResolution`, pair-info / distance presets delegate to the core.

## R18a tests (2026-12-21): SPAdes graph leftovers (F1400-F1403)

| Test (`SequenceAssembler_DeBruijnSpadesR18a_Tests`) | Asserts |
|---|---|
| `SelfConjugateHairpin_Row0_GraphEqualsRealBeforeRr_ContigsAndScaffoldsEqual` | real seed 103 `multi` row 7: `before_rr`, `contigs.fasta`, `scaffolds.fasta` equal; edge lengths 22, 22, 23, 23, 24, 300, 4545, 4612, 4916, 5141, 5398, 5600, 6001 (F1400) |
| `BloomCollisionRows_GraphAndPathExtendEqualRealBinary` (2 rows) | real seed 201 `long` row 3 and seed 202 `short` row 11: `before_rr`, `contigs.fasta`, `scaffolds.fasta`, "Edge pairs" and the clustered index size (68) equal (F1401/F1402) |
| `ExactCounterWould_DropTheCollidingPair_SoTheBloomFilterMatters` | the clustered index of the row changes when the raw filter is off |
| `Xxh3SeededEightBytes_EqualsTranscription` (6 vectors) | `XXH3_64bits_withSeed` of 8 bytes equals `spades_hash_oracle.py` (F1402) |
| `CountingBloomFilterAndHll_EqualTranscription` | Bloom lookups of 20 pairs and the HLL estimate of 120 pairs equal the transcription |
| `CountingBloomFilter_SaturatesAtThree_AndNeverUnderCounts` | 2-bit saturation, cell 0 guard |

Oracle corpora regenerated after F1400 (`spades_oracle.py regen`): `r5`, `r5_extras`, `r5_hec`, `r6_{ctc,mismatch,red,topology}`, `r7_{cbr,mfec,rcc}`, `r9_gapcloser`. Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R18a). **Open (DOABLE):** F1403 (id allocation parity), `use_coordinated_coverage`, SSW-vs-Hamming real row, scaffold graph output.

## R16-WP12 tests (2026-12-21): BayesHammer over several libraries, real spades.py with hammer (F1420-F1424)

`SequenceAssembler_BayesHammerLibrariesReal_R16WP12_Tests` (corpus `spades_hammer_libs_real.jsonl.gz`, 52 datasets of 2-3 libraries): `CorrectedReads_OfEveryLibrary_MatchRealHammer` (15602 reads: pairs, unpaired mates, single reads and the N padding equal the real corrected FASTQ of every library; at least 40 rows), `HammerPipeline_OfSeveralLibraries_MatchesRealBeforeRr` (52/52 `before_rr.fasta` of `spades.py` with hammer; hammer on != off in 40 rows, never equal to the `--only-assembler` output), `OnlyAssembler_OfSeveralLibraries_MatchesRealBeforeRrWithoutHammer` (52/52).
MCP `BayesHammerTests`: `AssembleSpades_BayesHammerDefault_FollowsTheDriver` (qualities given = hammer on, `false` = `--only-assembler`, FASTA = off), `AssembleSpades_SeveralLibraries_AreCorrectedJointly` (`additionalLibraries` + qualities equals `AssembleDeBruijnSpadesCorrectedLibraries`; a read in two libraries throws). Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R16-WP12).


## R19e tests (2026-12-21): ABySS 2.3.7 `ABYSS` k-mer assembler as a second de Bruijn oracle (F1740-F1744)

`SequenceAssembler_AbyssAssemblerReal_Tests` (corpus `abyss_assembler_real_oracle.jsonl.gz`, oracle `tools/review/oracles/B10/abyss_assembler_real_oracle.py`): `AssembleAbyss_MatchesRealAbyss_GeneratedReadSets_AllOptionCombinations` (150 generated read sets: plain/N/strand-specific/two-haplotype, k 11-64, random `-e -E -t -c --kc -b`; contigs and k-mer coverage equal, equal-coverage bubble ties accepted for at most 5 % of rows; corpus guard: >= 15 rows with popped bubbles, >= 15 with trimmed tips, >= 50 with erosion), `AssembleAbyss_MatchesRealAbysspe_Stage1Contigs_OnSingleEndAndPairedLibraries` (36 `abyss-pe` libraries, 12 paired, full scaffolding pipeline run; `x-1.fa` equals), `AssembleAbyss_ErrorFreeUnitigs_EqualAssembleDeBruijnTextbookGraph` (cleaning off = `AssembleDeBruijn(arcsFromReadAdjacencyOnly: false, no cleaning)`), `AssembleAbyss_SmallExample_EqualsRealBinaryOutput` (`>0 76 260`), `AssembleAbyss_ArgumentValidation`.
MCP `AbyssAssemblerToolTests`: `AssembleDeBruijn_EngineAbyss_MatchesRealBinary`, `AssembleDeBruijn_EngineAbyss_DefaultsErodeTheEndsOfLowCoverageData` (real binary: "no contigs assembled"), `AssembleDeBruijn_Engine_RejectsUnknownValue`. Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R19e).


## R19c tests (2026-12-21): Velvet read categories, order, bzip2, velvetg options (F1640-F1655)

`SequenceAssembler_VelvetR19c_Tests` (corpora `velvet_r19c_*_real_oracle.jsonl.gz`, runner `VelvetR19cRunner`): `Corpora_HaveTheDocumentedShape`, `LongReads_EqualRealVelvetg` (110/110), `LongPairedReads_EqualRealVelvetg` (110/110), `References_EqualRealVelvetg_ExceptOneOpenRow` (reference21), `ReadFileFormats_EqualRealVelvet` (110/110), `Bzip2ForkFlush_EqualRealVelvet` (110/110 incl. 8 "Irregular sequence file" refusals), `SamBamReads_EqualRealVelvet_ExceptNineOpenPairedRows`, `ReferenceBehindAnotherRead_IsAnOpenDifference` (5 equal rows frozen, 105 open), `RockBandRoutes_NodeRouteEqualsRealVelvetg_StringRouteDoesNot` (20/20 vs <= 2/20, no default flipped), `EvenHashLength_IsDecremented_AsRealVelveth` (86 rows), `ReadFiles_AcceptTheCategoriesLongLongPairedReference`, `Bzip2_DecodesStreamsOfTheRealBzip2` (2 cases), `Bzip2_DecodesEveryBzip2FileOfTheCorpora_AndRefusesDamage`, `ReadOrder_IsValidated_AndALateReferenceIsOnlyASequence`. Changed: `SequenceAssembler_VelvetLeftovers_R16Wp15_Tests.ReadFiles_RawSeparate_AndATruncatedBzip2Auto_AreRefused`.
MCP `VelvetR19cToolsTests`: `ReadFiles_ReferenceShortAndLong_DelegateToTheCoreInCommandLineOrder`, `ReadFiles_LongPairedFile_FormsTheLongReadLibrary`, `ReadFiles_Bzip2AutoFile_IsDecoded_AndTheForkFlushIsOptIn`, `ReadFiles_WholeReadSetCategories_RefuseConflictingParameters`; changed `VelvetLeftoversToolsTests.ReadFiles_InvalidInput_IsRefused`.
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R19c).


## R20d tests (2026-12-21): the open Velvet rows closed, evidence rows (F1990-F1993, F2010-F2011)

`SequenceAssembler_VelvetR19c_Tests` (changed): `References_EqualRealVelvetg` (110/110, was "except reference21"), `SamBamReads_EqualRealVelvet` (110/110, was "except nine paired rows"), `ReferenceBehindAnotherRead_EqualsRealVelvet` (110/110, was 5/110), `LateReference_StopsTheHashing_ButTheReadsBehindItAreThreaded` (160 reads, a late reference, a long read behind it: contigs equal the run without it, `long_nb` 1 against 0), `UnpairedReadOfLibrary2_CountsForLibrary2` (40 unpaired reads: `short2_nb` up, `short1_nb` down, bad index refused).
`SequenceAssembler_VelvetR20d_Tests` (corpora `velvet_r20d_*_real_oracle.jsonl.gz`, runner `VelvetR19cRunner`): `Corpora_HaveTheDocumentedShape`, `SeveralReferenceSequences_EqualRealVelvetg` (151/151 incl. the 26-read minimal `reference21min`), `LateReferences_EqualRealVelvetg` (110/110), `SamBamReads_EqualRealVelvetg` (160/160), `EvenHashLengths_EqualRealVelvetg` (230/230), `RockBandRoutes_NodeRouteEqualsRealVelvetg_StringRouteMostlyDoesNot` (node 236 / 240, string 13 / 240; evidence only).
MCP `VelvetR19cToolsTests` unchanged (`readFiles` documentation of the late reference updated). Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R20d).


## R19a tests (2026-12-21): SPAdes contig libraries and the BWA-MEM mapper behind `--mp` (F1430-F1479)

| Test (`BwaMem_R19a_Tests`, corpus `bwa_mem_real.jsonl`, oracle `bwa_mem_real_oracle.py` = real `bwa mem -a -Y`) | Asserts |
|---|---|
| `RealBinaryRows_AllAlignmentsAndMapqEqual` | 3,090 reads of 21 reference sets: reference, position, span, strand, query interval, `AS`, primary / secondary of every record equal after the `mem_reg2sam` filter; MAPQ of the first record equal; corpus guards (>= 150 reads with secondary, >= 150 with supplementary records, >= 1,000 reverse strand, >= 50 unmapped) |
| `EveryKnobChangesTheRegionsOfRealRows` (5 cases) | min seed length 25, band width 5, Z-drop 1, no third seeding round, mismatch penalty 2 each change the regions of at least one real read (the option is exercised) |
| `Lrand48_MatchesGlibc` | glibc `lrand48` (unseeded: 0, 2116118, 89401895, 379337186, 782977366; `srand48(11)`: 1609868485, 1074594562, 470884846; `libc.so.6` values) |
| `Hash64_MatchesUtilsH` | `hash_64` of `utils.h` for 0, 1, 2, 123456789 (64-bit wrap-around transcription) |
| `KswExtend_HandCheckedCases_EqualTheNaiveDp` | six cases (exact, mismatch, 2-base deletion, insertion, ragged end, divergent tail): score, query / target end, global score and its target end of `ksw_extend2` = `bwa_mem_ksw_naive.py` |
| `KswGlobalAndLocalScores_HandCheckedCases` | `ksw_global2` (5, 5) and `ksw_align2` (8, 5) values derived by hand and by the naive DP |
| `ScoreMatrix_IsTheBwaFillScmat` | the 5 x 5 matrix |
| `Align_ExactForwardAndReverseReads_ReportTheirPosition` | forward / reverse exact reads: score = length, `Locate`, no seed below 19 bases, MAPQ 60 |
| `Mapq_UsesTheIntegerCoefficientFactorOfMemOptT` | `mapQ_coef_fac` int (3): score 40 / length 100 gives 32 (55 with 3.91), short regions, `sub`, `sub_n` and `frac_rep` terms |

| Test (`SequenceAssembler_DeBruijnSpadesR19a_Tests`; corpora `spades_r19a_longlib_real.jsonl` (26 rows), `spades_r19a_mpbwa_real.jsonl` (21 rows)) | Asserts |
|---|---|
| `PreprocessContig_BreaksAtRunsOfTenN_AndTurnsOtherNIntoA` | `support.break_scaffolds(file, 10, 'A')`: break at 10 N, run of 9 stays (as A), single N -> A, leading / trailing break without empty piece, three pieces, case folding |
| `TrustedContigs_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual_AndEveryKnobMatters` | 26 real rows (exact, subst, holes, nrun, conflict, multi; both strands, one or two paired-end libraries, k lists up to two values): `before_rr`, `contigs.fasta`, `scaffolds.fasta` (set and length order), the unique-edge storages (cut-off, quantity, length, total) of the log, two storages per row, library index after the paired libraries; guards: rows joined, rows the contig library changes, rc contigs, N runs, substituted contigs; knobs (weight priority, unique-edge priority, filtering, `max_repeat_length`, minimal significant overlap, scaffolding) change real rows |
| `ContigLibraries_UntrustedAndSingleCell_AreRejected` | `NotSupportedException` for untrusted contigs and `mode sc`; unknown type |
| `TrustedContigs_ReachTheGraph_WithoutCoverage_AndAreMappedOnTheFinalGraph` | the mapped paths follow the final graph (adjacent edges share the vertex) |
| `MatePairs_RealBinaryRows_BeforeRrContigsScaffoldsInsertSizesAndStoragesEqual` | 21 real `--mp` rows (rf / fr, 1-2 mate libraries, k up to 55, mate reads of 36-150 bases, 4 rows with reads shorter than k + 1): `before_rr`, contigs, scaffolds, insert size mean / deviation per library, unique-edge storages; the same reads declared `hq-mate-pairs` give another result on >= 10 rows |
| `TrustedContigsChooser_HandDerivedWeights_EveryParameterDecides` | toy graph (k = 3, A -> B | C; paths [A, B] x2, [A, C]): weights, `weight_priority`, `filtering`, `unique_edge_priority` (also through `SignificantlyDiffWeights`), `min_significant_overlap`, gap value and gap sequence of a candidate derived by hand |
| `LongReadsLibConnectionCondition_HandDerivedWeightsAndMedianGap` | first unique edge after A on two paths = weight 2, `min_read_count`, median gap = length of the skipped edge + the gap before the target (3 + 5) |
| `PairedEnd_ReadsShorterThanK_AreMappedWithBwa_InsteadOfThrowing` | a paired-end library of 40-base reads with k = 55 is mapped by the BWA mapper (`ChooseProperMapper`), insert size 300 +- 15 |

MCP `SpadesAssemblyTests` (`Seqeron.Mcp.Alignment.Tests`): `EstimateSpadesPairInfo_Binding_DelegatesToCore` (library of reads shorter than k now returns an unusable library), `EstimateSpadesPaths_*` (`mate-pairs` type delegates to the core, unknown type throws), `EstimateSpadesPairInfo_ContigLibraries_BindsAndMapsTheContigs` (trusted contigs map, type parsing, untrusted / pacbio rejected, paths storages, distances).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R19a). **Open (DOABLE):** F1434 (`GAligner`: `--pacbio` / `--nanopore` / `--sanger` / `--untrusted-contigs`, `HybridGapCloser`), F1454 (`canonical_edges` order for BWA ties, `--mp` without paired-end library, CIGAR output).


## R20a tests (2026-12-21): the SPAdes edge ids (F1403) and the long-read aligner hand-off (F1434)

| Test (`SequenceAssembler_DeBruijnSpadesR20a_Tests`; corpus `spades_r20a_edgeids_real.jsonl`, 35 rows of the real spades 3.15.5, oracle `tools/review/oracles/B10/spades_edgeids_real.py`) | Asserts |
|---|---|
| `FinalEdgeIds_RealBinaryRows_EqualTheGfaSegmentIds` | `SpadesFinalEdgeIds` (the final graph of the last k with the real `EdgeId::int_id()` = map index + 3) equals the segment names of `assembly_graph_after_simplification.gfa` on every edge of every row (long / short / tangle genomes, k lists 21 .. 21,33,55, read errors 0 - 0.4 %, one paired-end library with the gap closer); corpus guards: at least 25 rows whose real ids are not the compact 3, 5, 7, ..., at least 8 rows with several k |
| `GapCloserChain_IsMergedByOneMergePath_Row3132` | seed 3132 (`tangle`, k = 25): the gap closer's new edge and its two neighbours are merged by one `MergePath` (`CompressAllVertices`, `Compressor::CompressWithoutChecks`): final id 31, not 33 |
| `BloomFilterCounters_RealBinaryRows_EqualTheLog_AndRow3250DependsOnTheIds` | `Edge pairs` and `Start filtering; library index size` of every corpus row equal the real log; row 3250 (`short`, k = 21): index size 62 (the ids of before F1403 gave 64: the counting Bloom filter hashes the ids) |

Oracle numbers outside the corpus (private scans, not stored): ids equal on 120 further generated assemblies (seeds 301-340, three modes) and on 210 assemblies of seeds 1-70; the old allocation differed on 35 of the first 60; counters of 200 `--hqmp` assemblies (seeds 201, 202) equal.
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R20a). **Open (DOABLE):** F1434 (`GAligner` and `HybridGapCloser`, hand-off file `docs/Validation/review-2026-09/B10-R20a-galigner-handoff.md`).

## R21a addendum (F1510-F1514): the default flips A23-11 a/b and the deletion of the unitig-string models (D4, D5)

API (caller-visible): `AssembleDeBruijn(..., velvethHashLength = true)` (was false; MCP `assemble_de_bruijn.velvethHashLength` default true), `ResolveRepeatsWithReadPairs` / `ResolveRepeatsWithLibraries(..., velvethHashLength = true)` (MCP `resolve_repeats_with_read_pairs`), `ResolveRepeatsWithLongReads(..., velvetGraph = true, velvethHashLength = true)` (MCP `resolve_repeats_with_long_reads`: `velvetNodeGraph` and `velvethHashLength` default true). `velvetGraph: false` / `velvetNodeGraph: false` throw `ArgumentException` (the models are deleted). New internal `ApplyVelvethHashLength` (`VelvethHashLength`, except that k = 2 stays 2). Deleted: `PebbleGraph`, `RockBandGraph`, `RbMarker`, `BuildUnitigNodes`, `DescribeUnitigs`, `ConcatenateOneToOneChains`, `CanonicalContigs`, `EstimateExpectedCoverage`, `PebbleReadMarkers`. `AssembleDeBruijnFromKmerComposition` and `AssembleDeBruijnMultiK` pin `velvethHashLength: false` (textbook / multi-k drivers use k as given).

New tests (`Unit/Alignment/SequenceAssembler_DefaultFlips_R21a_Tests`, 10 cases): `AssembleDeBruijn_DefaultHashLength_IsVelvethsKmer` x 5 (k 20, 18, 21, 40, 32), `AssembleDeBruijn_KEqualsTwo_IsKept_AsTheNodeModelCannotHoldHashLengthOne`, `AssembleDeBruijn_ExplicitFalse_KeepsTheRequestedKmer`, `Pebble_DefaultHashLength_DecrementsEvenK_ExplicitFalseThrows`, `RockBand_DefaultRoute_IsTheNodeGraph_AndTakesExpCovAuto`, `RetiredStringModels_AreUnreachable` (also asserts by reflection that `RockBandGraph` and `PebbleGraph` no longer exist). MCP (`Seqeron.Mcp.Alignment.Tests/DefaultFlipsR21aToolsTests`): defaults of the three tools reach the core (`assemble_de_bruijn` k 20 = k 19, `resolve_repeats_with_long_reads` default = `velvetNodeGraph: true`, `-exp_cov auto`, `velvetNodeGraph: false` throws, `resolve_repeats_with_read_pairs` k 16 = k 15).

Real-binary gates now run the new defaults (no argument): `SequenceAssembler_VelvetRemainder_R10WP16_Tests.EvenK_DefaultHashLength_EqualsRealVelvetg` (12/12 even-k assemblies, F950 / F1511), `SequenceAssembler_VelvetR19c_Tests.RockBandDefaultRoute_EqualsRealVelvetg` (20/20), `SequenceAssembler_VelvetR20d_Tests.RockBandDefaultRoute_EqualsRealVelvetg` (236/240 in the route harness, 240/240 in the full runner), `EvenHashLengths_EqualRealVelvetg` (230/230) and the R19c even-k test (86/86); `VelvetR19cRunner.RockBandRoutes` returns (DefaultRoute, NodeRoute, NumericOptions).

Migrated / removed tests (all tests of the deleted models; the invariants that do not depend on the model were kept and run on the node graph):
- `SequenceAssembler_Pebble_Tests` (`ResolveRepeats_MatchesIndependentOracle` removed; `CorrectPairs_JoinGenomeThroughRepeat`, `NoPairs_ReturnsUnitigs`, `MinPairCountAboveEvidence_KeepsRepeatUnresolved` now on the node graph, all pass with the corpus values unchanged), `SequenceAssembler_RockBand_Tests` (`MatchesIndependentOracle_AllCases` removed; `NoLongReads_IsThePebbleRunOfTheShortReads`, `MultiplicityCutoffAboveSupport_BridgesNothing_AndOnlyPebbleRemains` re-stated for the node graph), `SequenceAssembler_PebbleExtensions_Tests` (the three oracle tests `SingleReadConnections_MatchOracle`, `ScaffoldingJumps_MatchOracle`, `TwoLibraries_MateAndOrientation_MatchOracle` removed; `Scaffolding_JoinsAcrossACoverageHole_WithNGap` asserts the flank invariant on all rows but 119, on which the real velvetg also returns non-substring flanks), `SequenceAssembler_PebbleVelvetResidual_Tests` (read-marker, estimated-coverage and `correctGraphLocally` oracle tests of the deleted model removed), `SequenceAssembler_GraphCleaning_Tests` (`LongCoverageCutoff_MatchesIndependentOracle` removed; `CleanGraph_Pebble_WithoutPairs_EqualsTheCleanedUnitigs` now compares the node-graph Pebble with `AssembleDeBruijn` node contigs, 120/120; `CleanGraph_RockBand_NoLongReads_EqualsThePebbleRunOfTheCleanedGraph`), `SequenceAssembler_VelvetPebble_Tests` (the two earlier-model tests removed), `AssemblyPebbleFuzzTests` (even k decremented), `SequenceAssembler_VelvetReference_R13_Tests` / `_VelvetRemainder_R10WP16_Tests` (the string-model throws became the retirement / hash-length checks), MCP `ResolveRepeatsWithReadPairsTests.NodeGraphOption_IsTheOnlyModel_FalseThrows_EvenKIsDecrementedAsVelvethDoes`.
- Tests that locked the old `AssembleDeBruijn` default now pass `velvethHashLength: false` (k-mer model with k as given): `AssemblyDeBruijnFuzzTests` (the `SingleStrand` helper and the cleaning / bubble tests), `AssemblyReadPairsMultiKFuzzTests`, `AssemblyIdbaFuzzTests`, and the test classes listed in the Evidence R21a addendum.
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R21a).

## R16-WP19 addendum (C3, C4): MCP value test for `assemble_de_bruijn_multik`, test file split

`Seqeron.Mcp.Alignment.Tests.McpValueTestsR22a.AssembleDeBruijnMultiK_RepeatGenome_MatchesIdbaUdKmerSetOracle`: a 160-base genome with a 14-base repeat, 47 error-free forward reads of 40 bases every 3 bases, `includeReverseComplement: false`, `readAdjacencyEdges: false`, `correctReads: false`; the expected contigs of k = [9] (4 contigs), [9, 15] (3) and [9, 15, 21] (the genome in one contig) are the output of oracle `tools/review/oracles/B10/mcp_value_oracle_r22a.py` (reuses the independent oracles; sequences from a 31-bit LCG that the C# test re-implements) = `multik_oracle.multik` (node-centric IDBA-UD k-mer-set transcription). The binding is thereby checked against numbers, not against the core call.
C4 (no behaviour change): `SequenceAssembler_AssembleDeBruijn_Tests` (cleaning and bubble regions -> `_Cleaning.cs`), `AssemblyDeBruijnFuzzTests` (broad-fuzz region -> `_BroadFuzz.cs`) and `AssemblyProperties` (SCAFFOLD / STATS / TRIM regions -> `_ScaffoldStatsTrim.cs`) are partial classes over the same class names; test names and filters are unchanged.


## R22b tests (2026-12-22): SPAdes leftovers (F1840-F1847; real spades 3.15.5 as oracle)

| Test (`SequenceAssembler_DeBruijnSpadesR22b_Tests`; corpus, oracle script in `tools/review/oracles/B10/`) | Asserts |
|---|---|
| `CoordinatedCoverage_RealBinaryRows_ContigsAndScaffoldsEqual_AndTheOptionChangesRows` (`spades_r22b_coord_real`, 105 rows, `spades_coord_real.py`) | `ExtendSpadesPaths` without and with `UseCoordinatedCoverage` equals the real `contigs.fasta` / `scaffolds.fasta` of the base run and of the patched `use_coordinated_coverage true` run (strand-canonical sorted sequences); at least 40 rows where the option changes the real output |
| `CoordinatedCoverage_Defaults_AreThoseOfPeParamsInfo` | false / 300 / 0.5 / 1000 |
| `GapJoiner_SswAgainstHamming_RealBinaryRows_ScaffoldsEqual_AndTheJoinersDiffer` (`spades_r22b_gapjoin_real`, 100 rows, `spades_gapjoin_real.py`) | port with the SSW joiner = real base run, port with `UseLocalAlignmentGapJoiner = false` = real `use_la_gap_joiner false` run (contigs and scaffolds); at least 30 rows where the real scaffolds differ between the joiners |
| `SingleCell_WithHqMatePairs_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual` (`spades_r22b_scmp_real`, 100 rows, `spades_sc_mp_real.py`: `spades.py --sc --only-assembler`, 1 paired-end + 1 hq-mate-pair library) | `AssembleDeBruijnSpadesPathExtend(mode: SingleCell)` equals the real before_rr, contigs and scaffolds on every row; no unique-edge storage |
| `SingleCell_WithTrustedContigs_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual` (`spades_r22b_sclong_real`, 100 rows, `spades_longlib_real.py` with `SPADES_EXTRA=--sc`: exact / subst / holes / nrun / conflict / multi) | the same for a trusted-contig library; at least 10 rows where the library changes the contigs |
| `PhredOffset_OnlyErrorCorrection_TmpDir_RealBinaryRows` (`spades_r22b_hammer_modes_real`, 100 cases, `spades_hammer_modes_real.py`) | `CorrectReadsBayesHammerLibraries` with offset 33 (Phred+33 reads), 64 and "determined" (Phred+64), 40 (Phred+40) gives the real corrected reads (sha256 of the sorted reads); the real `--only-error-correction` run has the same reads and no `K*` directory / contigs; the real `--tmp-dir` run the same reads and before_rr; a wrong offset changes the correction on at least 10 rows |
| `MatePairsAlone_AreRejectedLikeSpadesPy_AndOtherCombinationsAreNot` | the 6 recorded rejection runs (`--mp` alone exits 255 with the `spades.py` text; `--hqmp` alone, `--mp` + `-s`, `--mp` + `--pe` and `--phred-offset 40` exit 0; `--only-error-correction` with `--only-assembler` exits with its own text); the port throws `ArgumentException` with that text for `AssembleDeBruijnSpadesPathExtend` / `AssembleDeBruijnSpades` over a library set whose only reads are `--mp`, and accepts an `--mp` library next to unpaired reads, an hq-mate-pair or a paired-end library |
| `ThreadChunks_RealBinary_T1AgainstT16_ImproverCountersEqual_AndOnlyTheEdgeIdsDiffer` (`spades_r22b_threads_real`, 110 rows, `spades_threads_real.py`) | improver counters equal on all rows; at most 2 rows differ in content, and those have another clustered-index size; the port (10 segments) equals the real `-t 1` run on the content row and 8 order-only rows; **F1845 open**: with 160 segments the port still gives the `-t 1` result on the content row (asserted `Is.Not.EqualTo` the real `-t 16` contigs, so a fix flips it) |
| `RemoveContradictional_CraftedGraphs_MatchTranscription` (`spades_r22b_de_contra_oracle`, 110 synthetic rows that fire the remover, `spades_de_oracle.py synth`) | `EstimateSpadesDistances` equals the independent transcription: improver counters of both passes (each pass removes at least one point on some rows, 554 contradictional points in total), clustered index size and points, scaffolding index |
| `CoverageLoopEstimator_ZeroFlankingCoverage_ReportsNoLoop_LikeTheCastOfInfinity`, `CoverageLoopEstimator_NonZeroFlankingCoverage_CountsTheCycles` | crafted loop graph: average 0 -> 0 (the `(size_t)` cast of inf), average 10 with coverage 30 / 20 -> round(max(0, min(3 - 1, 2))) = 2 |

Changed tests: `SequenceAssembler_DeBruijnSpadesR19a_Tests.ContigLibraries_Untrusted_AreRejected_AndSingleCellTrustedIsAccepted` (was `..._UntrustedAndSingleCell_AreRejected`: `--sc` with a trusted-contig library is now accepted, untrusted still `NotSupportedException`), MCP `SpadesDriverModesTests.PathExtendTool_DisableRepeatResolution_AndSingleCellPreset` (`mode: sc` with an hq-mate-pair library now equals the core result and has no storages instead of throwing).
Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R22b). **Open (DOABLE):** F1288 scaffold-graph output, B21 `amb_de`, B22 loop-traverser vertex order, `GAligner` (hand-off file `B10-R20a-galigner-handoff.md` unchanged).

## R24a (2026-12-23): Velvet repeat-resolution defaults = velvetg (F2200-F2205)

| Test (`SequenceAssembler_VelvetDefaults_R24a_Tests`; oracle `velvet_default_real_oracle.py`, real velveth/velvetg 1.2.10) | Asserts |
|---|---|
| `Defaults_EqualRealVelvetg_LetterCase` (pairs 100, long 80, single 80, polya 60) | contigs equal the real `contigs.fa`, letter case included, with no option beyond the velvetg command's |
| `Corpus_DiscriminatesTheOldDefaults` | 320 rows, `-exp_cov auto` and numeric, masked contigs present |

MCP: `VelvetDefaultsR24aToolsTests` (`LongReads_Default_CleansTheGraph_AsVelvetg_RawGraphIsExplicit`, `ReadPairs_Defaults_BindToTheCoreDefaults`); `VelvetMultiKToolsTests.EmulatePackagedVelvetg_IsTheDefault_PublishedTextIsExplicit`.

F2206: the route gate passes `-min_pair_count` (`minPairCount`), 240/240. Unit: `ResolveRepeats_ErrorFreeLongReads_AllContigsAreGenomeSubstrings` now expects the one non-substring case 93 that real velvetg writes too.

Changed: `velvetGraph: false` throw assertions removed with the parameter; `RockBandDefaultRoute_EqualsRealVelvetg` (R20d) 240/240; raw-graph transcription tests pass the old mode explicitly. Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R24a).


## R25c (2026-12-23): BWA-MEM SAM output and paired-end `mem` (F2370-F2378)

| Test (`BwaMem_SamPaired_Tests`; oracle `bwa_mem_sam_real_oracle.py`, real bwa 0.7.17) | Asserts |
|---|---|
| `SingleEnd_AllSamFields_MatchRealBwaMem` | every SAM line of >= 10,000 reads equals the real binary; supplementary, secondary, unmapped, XA, SA, hard clips, indels present |
| `SingleEnd_ReadTypes_LongReads_MatchRealBwaMem` | the same for long reads with `-x pacbio / ont2d / intractg` |
| `PairedEnd_AllSamFields_MatchRealBwaMem` | the same for >= 3,000 pairs, several batches |
| `PairedEnd_MateRescue_IsExercised_AndSwitchingItOffChangesRecords` | with `-S` more than 100 records of more than 20 rows leave the real output |
| `PairedEnd_InsertSizeStatistics_OfAnExactLibrary` | hand-derived `mem_pestat` values (mean 303.5, std sqrt(899/12), bounds 251-356), flags 99 / 147, TLEN, MC |
| `ReadTypes_MatchScoreScaling_AndInputChecks` | `-x` / `-A` parameter values, input errors, `@RG` / `@SQ` header, unmapped record |
| MCP `BwaMemToolTests` (3) | `bwa_mem` equals the library single-end, paired flags / insert mean / RG, invalid input |

## R25b: Velvet binary sequence store (F2360-F2364)

| Test | Checks |
|------|--------|
| `SequenceAssembler_VelvetBinaryReal_R25b_Tests.Write_EqualsRealCnyUnifiedSeqAndNames_AndReadReturnsTheReadsOfTheTextFile` | 177 real `velveth -create_binary` outputs and their read back |
| `...RealVelvetg_GivesTheSameAssemblyFromBinaryAndTextReads_ExceptWhenTheTextFileIsForkFlushed` | recorded real velvetg equality |
| `...Read_RefusesForeignUnfinishedAndDamagedFiles` | `importCnyReadSet` refusals |
| `R25bToolsTests.ResolveRepeats_CreateBinary_AndCnyReadFile_GiveTheContigsOfTheTextReads` | MCP wrapper |

## R24b tests (2026-12-23): SPAdes single-read repeat resolution and reads with N (F2220-F2223; real spades 3.15.5 as oracle)

| Test (`SequenceAssembler_DeBruijnSpadesR24b_Tests`; corpus, oracle `tools/review/oracles/B10/spades_single_real.py`) | Asserts |
|---|---|
| `SingleReadRepeatResolution_RealBinaryRows_ContigsAndScaffoldsEqual` | 253 rows `-s`, `-1 -2 -s`, `--hqmp -s`, with and without `--only-assembler`: `contigs.fasta` / `scaffolds.fasta`; the only difference is seed 1197 (graph stage) |
| `ReadsWithN_RealBinaryRows_ContigsAndScaffoldsEqual` | 122 rows with N / IUPAC / lowercase, single, mixed and paired: all equal |
| `SingleReads_SpanningARepeat_ResolveIt_AndDisableRepeatResolutionKeepsTheGraphEdges` | spanned repeat gives the genome; `disableRepeatResolution` the graph edges |
| `SingleReads_WithoutRepeat_ReturnTheContig_NotAnEmptyResult` | no silent empty result without libraries |
| `PairedLibraryWithoutInsertSizeAndNoSingleReads_ReturnsBeforeRepeatResolution` | no valid library and no single read: contigs = `before_rr`, no scaffolds |
| `MatePairsOnly_RepeatResolutionIsNotPorted_DisableRepeatResolutionAssembles` | explicit `NotSupportedException` |
| `LongestValidRead_IsTheLongestAcgtStretch`, `ReadsWithN_AssembleLikeTheirLongestStretches` | F2221 |

Changed expectations: `AssembleDeBruijnSpades` returns `contigs.fasta` by default, so the tests that compare with `before_rr.fasta` or the graph-stage transcription pass `disableRepeatResolution: true` (R4-R22 SPAdes classes, `BayesHammerLibrariesReal`, `AssemblersRealBinary`, MCP `SpadesAssemblyTests`).

## R26c (2026-12-23): the rest of `bwa mem` (F2480-F2486)

| Test | Checks |
|------|--------|
| `BwaMem_AltIndex_Tests.AltContigs_EveryHeaderAndRecordLine_MatchesRealBwaMem` | ALT contigs, single / paired / `-p`, `-j`, `pa`, `XA` with ALT hits, `AH:*`: 170 real runs, 5,213 records; index read from `bwa index` files and built in memory |
| `BwaMem_AltIndex_Tests.SmartPairing_EveryRecordLine_MatchesRealBwaMem` | `-p`: 60 real runs, 2,407 records; pairs split by `-K` batches, repeated names |
| `BwaMem_AltIndex_Tests.HeaderCommentAndIndexVariants_MatchRealBwaMem` | `-H`, `-R`, `-V`, `-C`, `.64` / `bwtsw` indexes, `bwt2sa -i`: 110 real runs, header lines and 1,035 records |
| `BwaMem_AltIndex_Tests.ParseAltFile_ReadsTheFirstFieldAsBwaDoes` | the reader of `bns_restore` (`@` lines, CRLF, unterminated last field) |
| `BwaMem_AltIndex_Tests.ApiAndLoadErrors` | names / lengths after `Load`, comment normalisation, corrupted or missing files |
| `BwaMemToolTests.AltContig_SmartPairing_AndHeaderOptions_AreThoseOfTheLibrary` (MCP) | `altContigs` / `altFile` / `ignoreAlt`, `pa:f:0.950` = 95/100, `headerLines`, `referenceCommentTag`, `smartPairing` |
| `BwaMemToolTests.IndexPrefix_ReadsTheFilesOfBwaIndex` (MCP) | `indexPrefix` on files written by `bwa index` 0.7.17 |

## R26a tests (2026-12-23): SPAdes long reads and untrusted contigs (F2400-F2405; real spades 3.15.5 as oracle)

| Test | Asserts |
|---|---|
| `SequenceAssembler_DeBruijnSpadesR26a_Tests.GAlignerLibraries_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual` | 27 real rows: `--pacbio`, `--nanopore`, `--sanger`, `--untrusted-contigs`, `--trusted-contigs` mixes, `--sc`, `--isolate`: `before_rr`, `contigs`, `scaffolds` equal; the libraries change the result in at least 18 rows |
| `...PoaConsensus_HandDerivedCases` | `ConsensusCore` POA: chain, majority, tie keeps the first read, negative tail cut, empty input rejected |
| `...FixingWrapper_NonNucleotidesBecomeTheNucleotideOfTheirPositionModulo4` | read preprocessing of the long-read libraries |
| `...LongLibrariesWithoutReads_AreRefusedAsBySpadesPy` | `ArgumentException` with the `spades.py` text |
| `...SingleEndReadsWithPacBio_ALibraryOfReadsShorterThanKChangesNothing` | no alignment below k |
| `SpadesAssemblyTests.EstimateSpadesPairInfo_*` (MCP) | the five library types are delegated and named back; `weight`; unknown type rejected |

Changed expectations: `SequenceAssembler_DeBruijnSpadesR19a_Tests.ContigLibraries_UntrustedAndSingleCell_AreAccepted_UnknownTypeIsRejected` (was `..._Untrusted_AreRejected_...`: `NotSupportedException` removed). Evidence: `docs/Evidence/ASSEMBLY-DBG-001-Evidence.md` (R26a).

## R27a tests (2026-12-25): mismatch corrector, mate-pair-only datasets, single-read libraries, vertex order (F2500-F2519)

| Test | Asserts |
|---|---|
| `SequenceAssembler_DeBruijnSpadesR27a_Tests.Corrector_RealSpadesCorrectorCoreRows_CorrectedContigsEqual` | 90 real `spades-corrector-core` rows |
| `...Careful_RealSpadesRows_FinalContigsAndScaffoldsEqual` | real `spades.py --careful` final files |
| `...MatePairOnlyDatasets_AndSeveralSingleReadLibraries_RealSpadesRows_ContigsAndScaffoldsEqual` | `--hqmp` only, two `--hqmp`, `--mp` + `--hqmp`, `--s1 --s2`, `-1 -2 --s1` |
| `...MismatchCorrection_ScansTheStrandTheReferenceMeetsFirst_TwoCloseSnps` | seed 1197 |
| `...Corrector_SubstitutionInsertionAndDeletionInAContig_AreRepairedFromTheReads`, `...Corrector_WithoutAlignedReads_KeepsTheContig_AndValidatesArguments`, `...Insertions_IterationOrder_IsTheLibstdcxxUnorderedMapOrder`, `...SingleReadLibrary_Validation` | hand cases, arguments, `unordered_map` order printed by g++ |
| `R27aSpadesToolsTests.*` (MCP) | single libraries without `pairedInsertSize`, `careful`, missing `readIndices` |

Changed expectations: spades-core oracle tests of R5, R6, R7, R9, R16 and `SequenceAssembler_DeBruijnSpades_Tests` pass `mismatchCorrection: false` for their `careful` rows; R15c / R24b mate-pair-only tests assert results instead of `NotSupportedException`; R24b single-read corpus has no miss; MCP `EstimateSpadesPaths_HighQualityMatePairs_DelegatesToCore` likewise.

## R28a tests (`SequenceAssembler_AbyssPeBloom_Tests`)

| Test | Checks |
|------|--------|
| `AssembleAbyssBloomDbg_MatchesRealAbyssBloomDbg` | 14 real `abyss-bloom-dbg` runs, FASTA byte for byte |

Also regenerated (R27a, strand rule of MismatchCorrection, `spades_oracle.py`): `spades_r6_mismatch_oracle` (row 98, equal to the real binary), `spades_r6_ctc_oracle` (row 189), `spades_r7_cbr_oracle` (row 62; `fires` of row 14).

## R30a tests (2026-12-25): SPAdes leftovers (F2700-F2709; real spades 3.15.5 as oracle)

| Test | Checks |
|------|--------|
| `SequenceAssembler_DeBruijnSpadesR30a_Tests.BeforeRr_RealBinaryRows_FormerMisses_AreEqual` | 9 real rows: the former `before_rr` misses (F2700-F2702, F2705) |
| `...CorrectedCareful_RealBinaryRows_ContigsAreEqual` | 12 real `--careful` rows with BayesHammer (F2703, F2704) |
| `...AmbiguousPairInfoFilter_RealBinaryRows_ContigsAndScaffoldsEqualWithTheSwitchOnAndOff` | 10 real rows, `amb_de` on and off (F2706) |
| `...ScaffoldGraph_RealBinaryRows_DataAndDotFilesAreEqual` | 17 real rows, `scaffold_graph.data` and `.dot` byte for byte (F2709) |
| `...VertexIdOrder_RealBinaryGapRows_FinalEdgeIdsEqualTheGfaSegmentIds` | 9 real gap-closer rows: edge ids equal the GFA segment ids (F2707) |
| `...ComplexBulgeRemover_RealBinaryRows_ContigsEqualWithTheSwitchOnAndOff` | 17 real rows with `cbr.enabled`, on and off (F2707) |
| `...Erfc_EqualsBoostBitForBit`, `...Zeta_EqualsBoostBitForBit`, `...SkewNormalPdf_EqualsBoostBitForBit` | vectors of `boost::math` |
| `R30aSpadesToolsTests.*` (MCP) | `scaffoldGraph`, `ambiguousPairInfoFilter`, `systemNloptStopRule` forwarded |

Changed expectations: `SpadesKmerCoverageHistogram_TwoRecordsPerCanonicalKPlusOneMer` (palindrome counted twice, F2700); nine transcription corpora regenerated (50 rows, F2700, F2701, F2707).

## R32d additions (MCP)

| Test | Asserts |
|------|---------|
| `VelvethNoHash_WritesTheSequencesFile` | `Sequences` text / binary without hashing |
| `EstimateIdbaInsertDistance_EqualsTheCoreMethod_FragmentLength300` | tool = core, known fragment length |
| `AssembleDeBruijnSpades_WithQualitiesAndInsertSize_IsAssembleDeBruijnSpadesCorrectedPaired` | the existing tool covers the paired corrected route |

## R32a tests (2026-12-25): BayesHammer against the real spades-hammer (F2800-F2803)

Oracle: `tools/review/oracles/B10/spades_r32a_hammer_reads_real.py` (installed spades 3.15.5, `--only-error-correction -t 1`): 12 datasets `spades_r32a_hammer_reads_real.jsonl.gz` and 2 rows with quality lines (Phred+33 and +64) `spades_r32a_hammer_fastq_real.jsonl.gz`.

| Test (`SequenceAssembler_BayesHammerR32a_Tests`) | Asserts |
|---|---|
| `CorrectedReads_RealBinaryRows_AreIdentical_AndTheAscendingOrderDiffers` | the N-padded corrected reads of every file equal the real ones with the default k-mer numbering; the ascending order differs on at least 8 rows (F2800) |
| `Trim_KeepsABadRightTailOfAtMostTwiceTheLeftTrim` (6 cases) | `Read::trimLeftRight`: after a left trim of L bases a bad right tail of at most 2L bases stays (F2801) |
| `CorrectedFastq_RealBinaryRows_ReadsAndQualitiesAreIdentical` | sequences and quality lines of the corrected FASTQ files, `--phred-offset` 33 and 64 (F2802) |
| `UnknownKmerOrder_Throws` | an undefined `BayesHammerKmerOrder` is rejected |

`SequenceAssembler_DeBruijnSpadesR30a_Tests.CorrectedCareful_RealBinaryRows_ContigsAreEqual` now also holds the former misses 120, 135, 148, 151; `TrimmedEnds_AreRemoved_AndNonAcgtIsN` asserts the reference trimming. `bayeshammer_oracle.py` (143 rows) carries the same numbering and trimming. MCP: `CorrectReadsBayesHammer_Binding_KmerOrderAndFastq`.

## R33d tests (2026-12-25): SPAdes incoming-edge order (F3120-F3122)

| Test (`SequenceAssembler_SpadesIncomingOrder_Tests`) | Asserts |
|---|---|
| `IncomingEdges_AreOrderedByConjugateId_OutgoingEdgesById` | incoming by conjugate id (2, 3, 1 for ids 1, 2, 3 with conjugates 13, 11, 12), outgoing by id (`graph_core.hpp`) |
| `ProcessPaths_EqualDistanceAndCoverage_VisitsPathsInConjugateIdOrder` | equal-distance, equal-coverage paths are reported in the conjugate order |

## R33c tests (2026-12-25): bwa aln / samse / sampe, bwa index files, FASTA / FASTQ / BAM input, @PG (F3080-F3084)

| Test | Asserts |
|---|---|
| `BwaAln_Tests.IndexAlnSamseSampe_MatchRealBwaByteForByte` | 54 frozen cases of the real bwa 0.7.17 (of 56; 2 where bwa itself fails): `.amb .ann .bwt .pac .sa` and `.sai` byte for byte, every SAM and header line unchanged |
| `BwaAln_Tests.AlignAlnSamse_WritesTheOptionalFieldsOfBwa_AndCanOmitThem` | hand row: tags of `samse`, `@PG` with and without `CL`, `OmitOptionalFields`, `OmitProgramLine` |
| `BwaAln_Tests.ReadReads_ReadsFastaAndGzipFastq_AndRefusesOtherFiles` | canonical parsers, gzip, comment kept, non-FASTX refused |
| `BwaAln_Tests.Sampe_RefusesPairsWithDifferentNamesOrCounts_AndForeignSai` | error paths |
| `BwaAlnToolTests` (MCP) | `bwa_index`, `bwa_aln` single / paired, file inputs of `bwa_mem` and `bwa_bwasw` |

## R34a tests (2026-12-26): spades.py --plasmid (F3200-F3204)

| Test | Asserts |
|---|---|
| `SequenceAssembler_DeBruijnSpadesR34a_Tests.Plasmid_RealBinaryRows_HeadersSequencesAndOrderEqual` | real `spades.py --plasmid` rows (`spades_r34a_plasmid_real.jsonl.gz`): headers, sequences and order of `contigs.fasta` / `scaffolds.fasta`, k list |
| `SequenceAssembler_DeBruijnSpadesR34a_Tests` rule tests | plasmid k list; a closed circle below 150000 is kept while a linear chromosome is removed; component ranking; `Plasmid` mode of `AssembleDeBruijnSpades` equals the named result; default mode unchanged and without component ids |
| `SpadesPlasmidTests` (MCP) | `mode: plasmid`, `componentId`, `name`, `chromosomeCoverage`; omitted outside the mode |



## R34b - metaSPAdes (`SpadesAssemblyMode.Meta`, F3300-F3309)

Fixture: `SequenceAssembler_SpadesMeta_R34b_Tests` (+ `R34bSpadesMetaToolsTests` in the MCP project).

| ID | Case | Expectation |
|----|------|-------------|
| META-07 | rows `fork900`, `fork903` (edge above 8000, 200 bp repeat, two continuations) | meta preset `MaxRepeatLength` = `int.MaxValue` (no `RemoveContradictional`); with 8000 passed explicitly the contigs differ from real (F3630) |
| META-08 | rows `skipped2031`, `skipped2038`, `skipped2042`, `skipped2038_singles` (`spades_r36_meta_real.jsonl.gz`: first repeat resolution without a usable library) | all four stage outputs equal; the skip is reported; `KeepPreliminarySettings = false` gives other contigs; `fork900` reports no skip (F4051) |
| META-09 | `spades_r36_incoming_order_real.jsonl.gz` (`--sc`, a graph where incoming-edge order decides) | contigs equal to the real ones (F3120) |
| META-01 | 18 real-output rows (assembler, `--disable-rr`, `-s`, `--pacbio`, full pipeline with BayesHammer) | `before_rr`, `first_pe_contigs`, `contigs`, `scaffolds` equal as canonical multisets (hammer row: contigs; disable-rr: no first phase) |
| META-02 | `AssembleDeBruijnSpades(mode: Meta)` | the real `contigs.fasta` |
| META-03 | reads of 250 bases | k list 21,33,55 |
| META-04 | no / two paired libraries, careful, mismatch correction, cov-cutoff, trusted contigs | `ArgumentException` |
| META-05 | presets of simplification, pair info, path extension | the values of `meta_mode.info`; Default mode unchanged |
| META-06 | MCP `mode: meta` | equals the core; meta pair-info defaults apply; refusals surface |

## R34d: BayesHammer singleton filter (F3600)

`Unit/Alignment/SequenceAssembler_BayesHammerSingletonFilter_R34d_Tests.cs`, corpus `spades_r34d_hammer_filter_real.jsonl.gz` (real `spades-hammer` 3.15.5, 9 datasets, 4 of them over-filling the filter).

| ID | Test | Invariant |
|---|---|---|
| R34d-1 | `DefaultFilter_EqualsRealHammer_ReadsAndIndexedKmers` | default filter: corrected FASTQ records and indexed k-mer count equal the real tool |
| R34d-2 | `ExactFilter_IsTheOptInOldMode_AndDiffersFromRealHammer` | `Exact` is opt-in; its k-mer count differs from the real one on every row |
| R34d-3 | `CountingQuotientFilter_AtLowLoad_CountsEveryFingerprintExactly` | counts 1-600 per fingerprint (every counter encoding), absent keys 0, only `qbits + 8` bits used |


## R34c: rnaSPAdes (`SpadesAssemblyMode.Rna`, F3450-F3459)

Fixture: `Unit/Alignment/SequenceAssembler_SpadesRna_R34c_Tests.cs` (+ `R34cSpadesRnaToolsTests` in the MCP project), corpus `spades_r34c_rna_real.jsonl.gz` (real `spades.py --rna -t 1` 3.15.5).

| ID | Test | Invariant |
|---|---|---|
| RNA-01 | `Transcripts_EqualRealRnaSpades` (16 rows) | k list, names, sequences, strand and order of `transcripts`, soft and hard filtered files equal the real tool: paired, poly-A, 50 / 76 / 150 bp, single-end, `--ss fr/rf`, PacBio, Nanopore, fl-rna, trusted, untrusted, and the four defect rows |
| RNA-02 | `BeforeRepeatResolution_EqualsRealRnaSpades` | the graph edges equal `before_rr.fasta` (strand included) |
| RNA-03 | `RnaMode_OfTheAssemblyMethod_ReturnsTheTranscriptSequences` | `mode: Rna` of `AssembleDeBruijnSpades` |
| RNA-04 | `AutoKSizes_FollowTheReadLength`, `ReadLength_IsTheSmallestOfTheFiles` | `rna_k_values` / `get_reads_length` |
| RNA-05 | `RnaMode_RefusesWhatSpadesRefuses` | `--careful`, mate pairs, `--sanger`, `--fl-rna` outside RNA, unknown strand value |
| RNA-06 | `DefaultMode_IsNotChangedByTheRnaOptions` | default presets keep the old values |
| RNA-07 | MCP `assemble_spades_rna`, `mode: rna` | equals the core; no BayesHammer; refusals surface |

## R35a addendum (F3700-F3705): graph and edge index after MismatchCorrection, all modes

Tests (`Unit/Alignment/SequenceAssembler_SpadesCorrectedGraph_R35a_Tests`; corpus `spades_r35a_real.jsonl.gz`, apt spades 3.15.5 `-t 1`, `tools/review/oracles/B10/spades_r35a_real.py`; default and `--sc`, every case with corrected nucleotides):

| ID | Test | Check |
|----|------|-------|
| COR-01 | `PathExtend_AfterMismatchCorrection_EqualsSpades` | pairs aligned to long edges, `contigs.fasta`, `scaffolds.fasta` equal the binary |
| COR-02 | `CorrectedGraph_EdgeIds_EqualSpades` | edge ids and sequences equal `assembly_graph_after_simplification.gfa` |

## Audit round 16 addendum (F3900-F3902)

Tests (`Unit/Alignment/SequenceAssembler_SpadesCoverageAbort_F3900_Tests`; MCP `SpadesCoverageAbortToolsTests`; corpus `spades_coverage_abort_real.jsonl.gz`, apt spades 3.15.5).

| ID | Test | Check |
|----|------|-------|
| ABT-01 | `RealBinary_AbortsAndContigs_AreReproduced` | throws exactly where the binary aborts, otherwise equal contigs |
| ABT-02 | `EveryAssemblyEntry_Aborts_AtTenCopies_NotAtEleven` | contigs, pair info, distances, paths; boundary 10 / 11 |
| ABT-03 | `SuppliedBounds_ReplaceTheModel_UnlessTheCutoffNeedsIt`, `ModelQuery_KeepsReportingNotFitted` | both bounds skip the model; a cut-off or one bound does not; `--sc` has no model |
| ABT-04 | `ExplicitK_NotSmallerThanTheReadLength_IsDroppedByTheDriver` | `generateK`; `DriverIterationSettings` false keeps the list |
| ABT-05 | `TwoStepStages_DefaultToTheModeOfThePairInfo` (default, meta, rna, sc) | no-options stages equal the mode presets |
| ABT-06 | `EverySpadesTool_ReportsTheAbort` | MCP tools fail with the SPAdes message |

## B10 p11: spades.py --rnaviral, --truseq, --metaplasmid, --metaviral (F4400-F4459)

Test class `SequenceAssembler_SpadesViralModes_F4400_Tests`; oracle apt `spades` 3.15.5 `-t 1`.

| ID | Test | Check |
|----|------|-------|
| F44-01 | `KListAndStageOutputs_EqualRealRnaViralSpades` | k list, before_rr, contigs, scaffolds of every frozen `--rnaviral` run |
| F44-02 | `RnaViralAutoKSizes_PrependsTheSmallKs`, `RnaViral_RefusesCarefulAndCoverageCutoff` | `generateK_for_rnaviral`; `spades.py` refusals |
| F44-03 | `KListAndStageOutputs_EqualRealTruseqSpades`, `TruseqAutoKSizes_AreTheListsOfTruseqMode` | assembly stages of `--truseq` (incl. `--careful`, `--disable-rr`, single-end) |
| F44-04 | `TruseqCorpus_SeparatesTheModeFromTheDefaultPipeline` | the corpus is not reproduced by the default pipeline |
| F44-05 | `ContigRecords_EqualRealMetaPlasmidAndMetaViralSpades` | before_rr and every contigs.fasta record (name, sequence) |

## B10 p13: spades.py --custom-hmms, --corona, --bio (F4500-F4507)

Test class `SequenceAssembler_SpadesHmm_F4500_Tests` (+ MCP `AssembleSpadesHmmTests`); oracle apt `spades` 3.15.5 `-t 1` with `hmmbuild` profiles.

| ID | Test | Checks |
|----|------|--------|
| F45-01 | `Outputs_EqualRealSpades` (21 rows) | raw contigs / scaffolds, hmm_statistics, gene_clusters, domain graph |
| F45-02 | `Translate_IsAaTranslate_StopsAreXAndNonAcgtReadsAsA` | `aa::translate` |
| F45-03 | `Matcher_ReadsFilesAndDirectoriesAsTheReference_AndRefusesEmptyInput` | file selection of `--custom-hmms`, gzip, refusals |
| F45-04 | `NoReads_GivesEmptyOutputs_AndBadOptionsAreRefused` | empty outputs, option validation |

## B10 p15: query files, DNA profiles, bgc_in_gfa, unreseeded generator, edge ids (F4520-F4524)

Test class `SequenceAssembler_SpadesHmmQueries_F4521_Tests` (+ MCP `AssembleSpadesHmmTests.QuerySequences_EqualRealSpades`); oracles apt `spades` 3.15.5 `-t 1` and HMMER 3.4 `hmmbuild --singlemx`.

| Id | Test | What it pins |
|----|------|--------------|
| F452-01 | `Outputs_EqualRealSpades` (22 rows) | contigs, scaffolds, statistics, gene clusters, DOT and `bgc_in_gfa` of `.aa`, `.fa`/`.fna`, DNA profiles, mixed directories and tandem domains; `rng` rows 21-23 fail under a re-seeding search |
| F452-02 | `BuildFromSequence_EqualsHmmbuildSingleMx` (150 queries) | emissions, transitions, mu, tau, lambda |
| F452-03 | `BuildFromSequence_RefusesWhatHmmerCannotBuild` | empty, gap, `*`, non-alphabet letter, gap probabilities |
| F452-04 | `QueryFasta_IsReadAsEaselReadsIt` | names, blanks, malformed records |
| F452-05 | `FromPath_ChoosesByExtensionAsDomainMatcher` | `.aa` / `.fa` / `.fna` / `.gz` selection, `.fasta` not listed |
| F452-06 | `NucleotideProfiles_NeedTheOptIn_AndTakeOneCutoffValue` | DNA profile opt-in, single GA value |
| F45-01 (extended) | `SequenceAssembler_SpadesHmm_F4500_Tests` rows `corona_132`, `corona_139` | edge ids of the `Edge order` text (F4520) |

## F4700 - `--careful` in the HMM path; contig libraries in the main pipeline (B10 R39)

| ID | Test | Expectation |
|----|------|-------------|
| F470-01 | `SequenceAssembler_SpadesCarefulLibs_F4700_Tests.HmmCareful_*` (12 rows: default, sc, plasmid) | `raw_contigs` / `raw_scaffolds` corrected, `misc/assembled_*` with `mismatchCorrection: false`, `gene_clusters` of the uncorrected assembly |
| F470-02 | `ContigLibraries_ThroughTheMainPipeline_EqualRealSpades` (20 rows: trusted, untrusted, pacbio, nanopore, sanger x careful x disable-rr) | `contigs.fasta` |
| F470-03 | `Refusals_EqualSpadesPy` | no reads; careful in isolate / meta / rnaviral / rna |
| F470-04 | `AssemblyToolsR39Tests`, `AssembleSpadesHmmTests.CarefulAndTypedLibraries_EqualRealSpades` (MCP) | the new tool parameters |
| F470-05 | `StdioStreamTests` (Analysis server) | stdout carries only JSON-RPC |

## F4800 - output files of `spades.py` (B10 R40)

| ID | Test | Expectation |
|----|------|-------------|
| F480-01 | `SequenceAssembler_SpadesOutputFiles_F4800_Tests.OutputFiles_EqualRealSpadesByteForByte_AndTheResultIsUnchanged` (57 rows) | same file names, every file equal; `Contigs` and statistics equal without `outputFiles`; `SpadesFiles` null without it |
| F480-02 | `Corpus_CoversCorrectedScaffoldsGapsAndEveryFile` | corpus holds corrected scaffolds and N gaps |
| F480-03 | `NoReadsOrNoKStage_WritesNoFiles` | no reads / no k < read length: no files |
| F480-04 | `IsolateThroughTheBayesHammerEntryPoints_KeepsContigLibrariesAndRefusesTheCorrector` | contig libraries reach the assembly; `--mismatch-correction` refused |
| F480-05 | `SpadesOutputFilesToolsTests` (MCP) | `outputFiles` returns the real files and scaffolds; without it the JSON has neither key |

## F5100 - SPAdes completeness

| ID | Test | Expectation |
|----|------|-------------|
| F510-01 | `SequenceAssembler_SpadesCompleteness_F5100_Tests.OutputFiles_EqualRealSpades` (28 rows) | same file names, every file equal to the real run (`domain_graph.dot` up to path numbers and line order) |
| F510-02 | `RnaEntry_WithStrandAndOutputFiles_EqualsRealSpades` | dedicated RNA entry returns the same files; none without `outputFiles` |
| F510-03 | `Meta_RefusesASecondFurtherLibrary_AsSpadesCore` | two further libraries: `ArgumentException` |
| F510-04 | `MergedReads_DoNotCountInTheEstimatedReadLength`, `MergedReads_LibraryValidation` | read lengths ignore merged reads; refused inputs |
| F510-05 | `Corrector_DoesNotAlignMergedReads`, `BayesHammer_KeepsMergedReadsApart` | merged reads do not vote; corrected merged reads stay separate |
| F510-06 | `R43SpadesCompletenessToolsTests`, `AssembleSpadesHmmOutputFilesTests` (MCP) | merged, large-genome, RNA / HMM output files and `correct_spades_contigs` equal the real runs |

## F5300 - SPAdes run options (`--assembly-graph`, `--read-cov-threshold`, `--series-analysis`)

| ID | Test | Expected |
|----|------|----------|
| F5300-01 | `SequenceAssembler_SpadesRunOptions_F5300_Tests.AssemblyGraphInput_MatchesSpades` (24 rows) | every file of the real run (metaplasmid / metaviral: record set); no `before_rr.fasta` record |
| F5300-02 | `...AssemblyGraphInput_RefusesWhatSpadesRefuses` (5 rows) | no links, mixed overlaps, even k, other k; the general entry refuses a graph in the plain modes |
| F5301-01 | `...ReadCoverageThreshold_MatchesSpades` (13 rows) | every output file equal; each row differs from the run without the option |
| F5301-02 | `...ReadCoverageThreshold_ZeroIsOffAndNegativeIsRefused` | 0 = no filter; negative throws |
| F5302-01 | `...SeriesAnalysis_MatchesSpades` (8 rows) | `edges_sqn`, `edges_mpl`, `edge_fragments_mpl` byte for byte, index round trip through `Write` / `Read` |
| F5302-02 | `...KmerProfiles_ReadTheIndexWrittenByTheOracleScript`, `...KmerProfiles_CombineFollowsTheCounterRules` | independent index is read; -s / -m / strand / uint16 rules |
| F5300-03 | `R44SpadesRunOptionsToolsTests`, `AssembleSpadesHmmGraphInputTests` (MCP) | tool results equal the real files; refusals |

## F5500 - state carried through `--metaplasmid` and `--assembly-graph`

| ID | Test | Expected |
|----|------|----------|
| F5500-01 | `SequenceAssembler_SpadesGraphState_F5500_Tests.MetaPlasmid_AfterEdgeRemovalRounds_MatchesSpades` (seeds 3 plain and graph, 16 graph) | the record set of the real run: edge ids reused by merges carry their own length in the paired index |
| F5501-01 | the same test (seed 11, graph) | no record: the cutoff is the chromosome coverage of the small-component filter |
| F5502-01 | `...AssemblyGraphInput_DefaultMode_LibraryCoverageIsZeroAsInSpades` (HMM seed 14) | contigs, scaffolds, paths, graphs and `hmm_statistics.txt` of the real run |

## F5600 - thresholds on (near-)degenerate coverage histograms

Rows `spades_f5600_real.jsonl.gz`: apt `spades` 3.15.5 `-t 1 --only-assembler` (`tools/review/oracles/B10/spades_p27_real.py freeze`). All 9 tests fail on the previous code.

| ID | Test | Expected |
|----|------|----------|
| F5600-01 | `SequenceAssembler_SpadesThresholds_F5600_Tests.RealBinaryRows_DefaultOptions_ResultFilesAreByteIdentical` (`repro_f1`, `mg_g4`, `mg_d3`) | mean 10 one ULP below `activation_cov`: every result file of the real run |
| F5600-02 | `...FittedMeanOneUlpBelowActivationCoverage_IsNotLessThanIt` | mean = `BitDecrement(10.0)`, EC bound 10 as logged |
| F5601-01 | `...RealBinaryRows_DefaultOptions_ResultFilesAreByteIdentical` (`repro_f2`, `mg_v_fxt100`, `mg_di`, `mg_v_fxmass`) | flat likelihoods, default options: every result file of the real run |
| F5601-02 | `...FlatLikelihood_DefaultIsTheNloptOfTheBinary_BundledStaysExplicit` | default `System27`: EC bound 3 as logged; explicit `Bundled`: 4 |

## F5700 / F5701 - velvetg with two libraries and the bubble options

`SequenceAssembler_VelvetOptions_F5700_Tests` (real `velvetg` 1.2.10 rows).

| ID | Test | Expected |
|----|------|----------|
| F5700-01 | `TwoPairedLibraries_EqualVelvetg` (8 rows) | contigs of the binary; library 2 judged with library 1's insert length |
| F5701-01 | `BubbleOptions_EqualVelvetg` (31 rows) | contigs with and without the three options |
| F5701-02 | `...LongReadEntryPoint_EqualsVelvetg`, `...PairEntryPointAndMultiKDriver_PassThemOn` | every entry point passes the options on |
| F5701-03 | `BubbleOptions_ValuesVelvetgRejects_Throw` | negative length / gap count, divergence outside [0, 1] |
| F5701-04 | `Binding_BubbleOptions_ReachTheCore` (MCP) | tool parameters reach the core |

## F5800-F5803 - repeated (k+1)-mers in the gap closer index; VERIFYs of the release binary

`SequenceAssembler_SpadesSgaAudit22_F5800_Tests`, rows `spades_f5800_real.jsonl.gz` from apt `spades` 3.15.5 `-t 1 --only-assembler` (`tools/review/oracles/B10/spades_p29_real.py freeze <dir>`). All eight result files of each run are compared. All rows fail on the previous code.

| ID | Test | Expected |
|----|------|----------|
| F5800 | `GapCloserIndex_KPlusOneMerMetTwice_IsNotIndexed` (`--sc -k 33`, 22 pairs) | the repeated (k+1)-mer is not found, as in `EdgeIndex` |
| F5801 | `PairedLibrary_KNotAboveMinimalIntersection_ClosesNoGapAndDoesNotThrow` (k = 5, 7, 9) | files of the real run |
| F5802 | `PairedLibrary_InsertSizeNotAboveKPlusTwo_IsEstimatedWithWrappedBounds` (4 rows) | files of the real run |
| F5803 | `ConfigurationValuesExcludedByVerify_RunAsInReleaseSpades` (both early gap closers, `red` x 2, `rcc` x 2, `mfec` x 2, `--configs-dir`) | files of the real run |

The R6 / R7 / R9 / R13 validation tests and the gap closer, DistanceEstimation, PathExtend and MCP tests that expected an exception for a `VERIFY` now expect the run to complete.

## F5900 - dataset-YAML libraries of `spades.py` (B10 P30)

Oracle: apt spades 3.15.5 (`-t 1`), `tools/review/oracles/B10/spades_p30_yaml_libs_real.py` -> `TestData/Assembly/spades_p30_yaml_libs_real.jsonl.gz` (36 datasets).

| ID | Test | Expectation |
|----|------|-------------|
| F5900-01 | `SequenceAssembler_SpadesYamlLibs_F5900_Tests.YamlLibraries_EqualRealSpades` (`repeat_*`, `gap_*`) | `contigs.fasta` with a `tslr` / `path-extend-contigs` library: default, `--sc`, `--meta`, `--plasmid`, `--disable-rr`, coverage gap |
| F5900-02 | `...YamlLibraries_EqualRealSpades` (`hammer_tslr`, `merged_single_hammer`) | BayesHammer corrects `tslr` reads and the merged reads of a `single` library |
| F5900-03 | `...YamlLibraries_EqualRealSpades` (`merged_*`, `mp_*`) | merged reads in every library type; `--mp` single reads do not build the graph |
| F5900-04 | `...Refusals_EqualRealSpades` | merged-only construction libraries, `--rna` with the two types, `--meta` with two long-read libraries, hammer with `path-extend-contigs` |
| F5900-05 | `...Scaffolds_EqualRealSpades` | `scaffolds.fasta` |
| F5900-06 | `...AutoKReadLength_EqualsSpadesLog` | "Reads length" of `spades.py`: `--mp` and merged reads not read |
| F5900-07 | `SpadesYamlLibsMcpTests` | MCP `assemble_de_bruijn_spades`: types `tslr` / `path-extend-contigs`, `single` with merged reads, refusals |

## F6100-F6103 - insert-length values of `velvetg`

`SequenceAssembler_VelvetInsertValues_F6100_Tests`, rows `velvet_insert_values_f6100_real.jsonl.gz` (apt velvetg 1.2.10).

| ID | Test | Expected |
|----|------|----------|
| F6100 | `DeviationWithoutInsertLength_EqualsVelvetg` (6 rows) | contigs of `-ins_length_sd` alone; every row differs from the run without it |
| F6101-F6102 | `ZeroAndTinyInsertValues_EqualVelvetg` (11 rows) | 0, deviation 0, insert / 10 = 0: contigs of the binary (NaN distances, int32 overflow) |
| F6103 | `UncheckedLongLibraryValues_EqualVelvetg` (3 rows) | negative `-ins_length_long[_sd]` |

The argument tests that expected 0 to throw (`PebbleVelvetResidual`, `Pebble`, `PebbleExtensions`, `VelvetReference_R13`, MCP `ResolveRepeatsPebbleExtensions`) now expect negative / NaN values to throw and 0 to run, as the binary does.

## F6200: tslr reads with N (B10 P33)

- `SequenceAssembler_SpadesYamlLibs_F5900_Tests.TslrReadsWithN_EqualRealSpades` (21 rows of spades.py 3.15.5): no gap is recorded when the filling holds N.

## B10 R49 (p36): IDBA-UD record order and strand

- `SequenceAssembler_IdbaOrder_R49_Tests` (oracle `tools/review/oracles/B10/idba_ud_order_real_oracle.py`, frozen `idba_ud_order_real_oracle.jsonl.gz`, 94 real idba_ud 1.1.3 runs):
  `AssembleIdbaUd_ContigsAndScaffolds_EqualRealIdbaUd_OrderAndStrand` (`contig.fa` and every `scaffold*.fa` level as ordered lists), `AssembleDeBruijnMultiK_ContigGraph_TrailingNonAcgtIsTrimmedAsShortSequenceDoes`.
- `SequenceAssembler_IdbaContigGraph_Tests` / `SequenceAssembler_IdbaScaffold_R6WP2_Tests`: final contigs are now compared directly (order and strand), no longer strand-folded and sorted.
- MCP `AssemblyStatsTests.AssemblyStats_Schema_ValidatesCorrectly`: no contigs give `assembledReads` 0.

## P38: degenerate SPAdes input

- `SequenceAssembler_SpadesInputValidation_P38_Tests`: no (k+1)-mer, no A/C/G/T (per library), RNA graph without edges, skipped repeat resolution, every path filtered out, corrector library validation.
- `SpadesFuzzAbort.NoKmers`: the three random-read SPAdes fuzz tests assert the k-mer error where no read has k + 1 consecutive A/C/G/T.
- MCP `P38SpadesInputValidationToolsTests`: null / invalid libraries and the placeholder reads give `ArgumentException`.

## B10 P39 addendum: unequal mate counts, negative sample counts

| ID | Case | Expected | Test |
|----|------|----------|------|
| P39-6 | odd number of reads, paired library without explicit pairs (de Bruijn, rna, series) | ArgumentException "Unequal number of read-pairs" | `SpadesUnequalMatesTests` |
| P39-7 | odd number of reads, explicit pairs | accepted | `OddReads_WithExplicitPairs_AreAccepted` |
| P39-8 | negative sampleKmerCounts count | ArgumentException | `SeriesAnalysis_NegativeSampleCount_IsRejected` |

## B10 P40: Bloom filter branch search on an explicit stack

| ID | Test | Expected (source) |
|----|------|-------------------|
| P40-D1 | `SequenceAssembler_AbyssRecursion_P40_Tests.BloomDbg_SaturatedFilter_EqualsRealBinaryWithLargeStack` | 92 contigs, SHA-256 of real `abyss-bloom-dbg` with a 1 GB stack (with 8 MB it segfaults); run on a 256 KB thread |

## P41: recursion depth and ABySS graph input

- `SequenceAssembler_Recursion_P41_Tests`: on a 256 KB thread, transitive reduction over a 20,000-contig path, a 100,000-link containment chain, two 4,000 nt anchored cutadapt adapters and the SPAdes plausible-path walk with `TtcPlausibilityLength` 10,000,000 complete (each was an uncatchable stack overflow). The rewrites give identical output to the recursive versions on random inputs (20,000 link graphs, 500 edit environments, 5,000 containment forests).
- A header or record with fields missing (`>`, `VT a`, `S a`) in a graph given to the ABySS graph tools is an `ArgumentException` (was `IndexOutOfRangeException`).
