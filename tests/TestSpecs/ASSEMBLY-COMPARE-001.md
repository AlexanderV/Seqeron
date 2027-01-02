# Test Specification: ASSEMBLY-COMPARE-001

**Test Unit ID:** ASSEMBLY-COMPARE-001
**Area:** Assembly
**Algorithm:** Assembly comparison (Mash k-mer sets) and syntenic blocks (nucmer MUMs + mgaps)
**Algorithm doc:** [docs/algorithms/Assembly/Assembly_Comparison.md](../../docs/algorithms/Assembly/Assembly_Comparison.md)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect (B10 sweep U4)
**Last Updated:** 2026-11-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | Reference | Accessed |
|---|--------|---------------|-----------|----------|
| 1 | Mash (Ondov et al. 2016): J, D = −(1/k)ln(2J/(1+J)), canonical ACGT-only k-mers, boundary rules (via `KmerAnalyzer`) | 1 | doi:10.1186/s13059-016-0997-x | – |
| 2 | Containment index (Koslicki & Zabeti 2019; sourmash) via `KmerAnalyzer.ContainmentIndex` | 1 | – | – |
| 3 | MUMmer 4 `mgaps` (`src/tigr/mgaps.cc`, `include/mummer/mgaps.hh`) | 3 (reference implementation) | raw.githubusercontent.com/mummer4/mummer/master | 2026-11-25 |
| 4 | nucmer usage (defaults −l 20, −c 65, −g 90, −d 0.12, −D 5, `--mumreference`); MUMmer 3 manual; **MUMmer 4 `nucmer_cmdline.yaggo`, `nucmer_main.cc`, `nucmer.hpp`, `nucmer.cc`, `nucmer_ori.pl` (R1-WP13: option → mgaps mapping, pooled reference, `append_cluster`)** | 2/3 | mummer.sourceforge.net/manual; raw.githubusercontent.com/mummer4/mummer/master | 2026-12-03 |
| 6 | Mash `Command.cpp` (`kmer` default 21, 1..32) | 3 | raw.githubusercontent.com/marbl/Mash/master | 2026-12-03 |
| 5 | Delcher et al. 2002 (NAR 30:2478), Marçais et al. 2018 (dnadiff) — model only | 1 | – | – |

### 1.2 Key Evidence Points

1. Mash compares exact (or sketched) canonical k-mer sets; windows with a non-ACGT symbol are not k-mers; identical sets → D 0, disjoint → D 1.
2. nucmer anchors are maximal unique matches (unique in the reference by default), found on both query strands; anchors are clustered by mgaps (Filter_Matches, union-find on gap ≤ maxGap and diagonal difference ≤ max(fixed, factor·gap), best-chain extraction) and kept when the summed anchor length ≥ the minimum cluster score.
3. dnadiff aligned bases / identity / breakpoints come from alignments; they are not defined for k-mer sets.

### 1.3 Documented Corner Cases

- Both sets empty: J undefined → 0, Mash D 0 (shared = union).
- Sequence shorter than k contributes no k-mer; k-mers never span contigs.
- A repeat in the reference is not an anchor (`--mumreference`); N and IUPAC codes never match.
- Blocks bridge short inversions when diagonals agree on both sides and the gap ≤ maxGap.

### 1.4 Known Failure Modes / Pitfalls

1. Averaging two containment fractions is not an identity (old `SequenceIdentity`); breakpoint counts were constants.
2. Spacing anchors every k bases and splitting on a sign flip is not a published clustering.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CompareAssemblies(asm1, asm2, name1, name2, kmerSize=21)` | GenomeAssemblyAnalyzer | Canonical (Mash model) | `KmerAnalyzer.DistinctKmers(Canonical, AcgtOnly)`, `MashDistanceFromJaccard` |
| `FindSyntenicBlocks(asm1, asm2, minBlockSize=65, kmerSize=20, maxGap=90, diagonalFactor=0.12, diagonalDifference=5, uniqueInBoth=false)` | GenomeAssemblyAnalyzer | Canonical (nucmer front end) | suffix-tree MUMs + `MgapsClusterer` port |
| MCP `compare_assemblies`, `find_syntenic_blocks_assemblies` | ChromosomeTools | Wrapper | delegate |

---

## 3. Invariants

| ID | Invariant | Evidence |
|----|-----------|----------|
| INV-1 | 0 ≤ J, C1, C2 ≤ 1; shared ≤ min(|K1|,|K2|); C1·|K1| = C2·|K2| = shared | Source 1, 2 |
| INV-2 | CompareAssemblies is strand-insensitive (RC of an assembly gives J = 1) | Source 1 |
| INV-3 | Block coordinates are 0-based inclusive; Start ≤ End; IsInverted ⇔ match with the RC query strand | Source 3 |
| INV-4 | Result equals the oracle (brute-force MUM definition + mgaps port) | Sources 3, 4 |

---

## 4. Test Cases (`GenomeAssemblyAnalyzer_AssemblyCompare_Tests`, MCP `CompareAssembliesTests`, `FindSyntenicBlocksAssembliesTests`, MutationKillers3/4/6, `GenomeAssemblyAnalyzerTests`)

| ID | Test Case | Expected | Test |
|----|-----------|----------|------|
| M1 | 12 oracle fixtures (600/600 offline) | counts, J, D, containment, every block | `CompareAssemblies_AndSyntenicBlocks_MatchOracle` |
| M2 | ACGTACGT vs ACGTAAAA, k 4 | shared 2, J 1/3, D ln2/4 | `CompareAssemblies_MashFormula_PartialOverlap`, MCP `…PartialOverlap_ReportsMashValues` |
| M3 | Strand / pooling / non-ACGT / empty / validation | see test names | `CompareAssemblies_IsStrandInsensitive`, `…ContigsArePooled…`, `…NonAcgtWindowsAreSkipped`, `…EmptySets…`, `…Validation` |
| M4 | Planted inversion, rearrangement, unrelated | 3 / 2 / 0 blocks with strands | `FindSyntenicBlocks_PlantedInversion…`, `…Rearrangement…`, `…Unrelated…` |
| M5 | Reference repeat, N, gap > maxGap, minBlockSize | oracle values | `…ReferenceRepeatIsNotAnAnchor`, `…SingleMismatchSymbol…`, `…GapBeyondMaxGap…`, `…MinBlockSize…` |
| M6 | Identical sequences | one block over the whole sequence | MutationKillers3 `…CollinearBlock…`, `GenomeAssemblyAnalyzerTests.FindSyntenicBlocks_IdenticalSequences_FindsBlock`, MCP identical |

## R1-WP1 addendum (2026-11-25): ASCII fold, span unit lookup, `IsValidDna` (A15-7, A11-6)

`GenomeAssemblyAnalyzer`: five `ToUpperInvariant` folds -> `SequenceCase.ToUpperAscii`; `FindRepetitiveRegions` unit counts via `KmerEnumerator` + span lookup (new private `UnitCounts`); private `IsAcgt` deleted -> `IsValidDna` (identical on the upper-cased input). New tests in `Unit/Chromosome/GenomeAssemblyAnalyzer_AsciiFold_Tests.cs`: `FindRepetitiveRegions_NonAsciiLetter_ActsAsNonAcgtSymbol` (U+017F, U+0130 vs N), `FindRepetitiveRegions_LowerCase_EqualsUpperCase`, `EstimateCompletenessFromKmers_LongSAndS_AreDistinctKmers`, `EstimateCompletenessFromKmers_Canonical_NonAsciiKmer_RejectedAsNotAcgt`, `FindMarkerHits_NonAsciiMarkerBase_FullLengthHitFound`, `FindMarkerHits_LowerCaseMarkerAndAssembly_FullIdentity`, `FindSyntenicBlocks_NonAsciiQueryLetter_ActsAsNonAcgt`, `CalculateLocalQuality_NonAsciiLetter_ExcludedFromGc`.


## R1-WP13 addendum (2026-12-03): nucmer defaults, pooled reference, kmerSize wiring (A13-1, A13-2, A13-7)

Defaults flipped to nucmer's (`minBlockSize` 65 = `-c`, `kmerSize` 20 = `-l`); nucmer indexes all reference records as one text (uniqueness over the whole reference set, clustering on pooled coordinates, chain cut per record afterwards, `Simple_Adj` trim). `CompareAssemblies` k = 21 kept (Mash default). MCP title/description/docs updated.

| ID | Test Case | Expected | Test |
|----|-----------|----------|------|
| W1 | defaults are nucmer's (150-bp blocks found without options) | 3 blocks = explicit 65/20 | `FindSyntenicBlocks_DefaultsAreNucmerDefaults_C65_L20`, MCP `FindSyntenicBlocksAssemblies_Defaults_AreNucmerDefaults` |
| W2 | `kmerSize` = minimum MUM length | l 29/30 block, l 31 none | `FindSyntenicBlocks_KmerSizeIsTheMinimumMumLength` |
| W3 | reference uniqueness is pooled | A in r0 and r1 → no block | `FindSyntenicBlocks_ReferenceRecordsArePooled_UniquenessIsOverTheWholeReference` |
| W4 | cluster spanning records cut per record after the −c test | 2 blocks of 50; none when apart | `FindSyntenicBlocks_ClusterSpanningRecords_IsCutPerRecord_AfterTheMinimumScore` |

The 12 `OracleCases` fixtures are unchanged under the updated oracle. Binary parity (TRF / mgaps): `docs/Validation/review-2026-09/R1-WP13-binaries-handoff.md` (superseded by `docs/Validation/review-2026-09/B10-binaries-handoff.md`, one container for all binaries) (not executed).

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`GenomeAssemblyAnalyzer_AssemblyCompare_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_AssemblyCompare_Tests.cs`, 19 test methods): `CompareAssemblies_AndSyntenicBlocks_MatchOracle`, `CompareAssemblies_MashFormula_PartialOverlap`, `CompareAssemblies_IsStrandInsensitive`, `CompareAssemblies_ContigsArePooled_AndKmersDoNotSpanContigs`, `CompareAssemblies_NonAcgtWindowsAreSkipped`, `CompareAssemblies_EmptySets_AreIdenticalForMash`, `CompareAssemblies_Validation`, `FindSyntenicBlocks_PlantedInversion_ReportsInvertedMiddleBlock`, `FindSyntenicBlocks_Rearrangement_TwoColinearBlocks`, `FindSyntenicBlocks_Unrelated_NoBlocks`, `FindSyntenicBlocks_ReferenceRepeatIsNotAnAnchor`, `FindSyntenicBlocks_SingleMismatchSymbol_DoesNotBreakBlock`, `FindSyntenicBlocks_GapBeyondMaxGap_SplitsBlock`, `FindSyntenicBlocks_MinBlockSize_FiltersShortClusters`, `FindSyntenicBlocks_DefaultsAreNucmerDefaults_C65_L20`, `FindSyntenicBlocks_KmerSizeIsTheMinimumMumLength`, `FindSyntenicBlocks_ReferenceRecordsArePooled_UniquenessIsOverTheWholeReference`, `FindSyntenicBlocks_ClusterSpanningRecords_IsCutPerRecord_AfterTheMinimumScore`, `FindSyntenicBlocks_Validation`

**`GenomeAssemblyAnalyzer_MutationKillers3_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_MutationKillers3_Tests.cs`, 5 test methods): `CompareAssemblies_IdenticalAndDisjoint`, `FindSyntenicBlocks_CollinearBlockBetweenIdenticalSequences`, `FindSuspiciousRegions_PolyA_ExactRegionAndReason`, `AssessCompleteness_DuplicatedMarker_CountsBothCopies`, `FindTandemRepeats_SubstitutedCopy_IsAlignedByTrf`


## R1-WP26 addendum (2026-12-04): QUAST reference-based evaluation (A14-1)

`AnalyzeReferenceAlignments` / `AnalyzeAssemblyAgainstReference` / `FindReferenceAlignments` (new partial file `GenomeAssemblyAnalyzer.ReferenceMisassembly.cs`). Oracle: `tools/review/oracles/B10/quast_misassembly_oracle.py` (220 random cases, `QuastOracleCases.cs`), hand-derivable cases, MCP `evaluate_assembly_reference`.

| ID | Test Case | Expected | Test |
|----|-----------|----------|------|
| Q1 | relocation / inversion / translocation / local / indel / scaffold gap classes | counts per class | `GenomeAssemblyAnalyzer_QuastMisassembly_Tests`: `Relocation_…`, `Inversion_…`, `Translocation_…`, `LocalMisassembly_…`, `ShortInconsistency_…`, `ScaffoldGap_…` (2) |
| Q2 | circular reference wrap-around distance | linear: relocation; circular: local, one block | `CircularReference_WrapAroundDistance_IsNotExtensive` |
| Q3 | NA50 vs assembly length, NGA50 vs reference length | 600/1 and 0 (QUAST None) | `NA50_UsesAssemblyLength_NGA50_UsesReferenceLength` |
| Q4 | filters, genome size without N, duplication ratio | 94.9 % dropped, 900/900, ratio 2 | `Filters_…`, `GenomeSize_ExcludesReferenceNs`, `Duplication_…` |
| Q5 | oracle parity, 220 random cases (21 fields) | equal | `OracleCases_MatchQuastPortOn220RandomCases` |
| Q6 | end-to-end nucmer blocks → relocation / inversion | 1 class each | `EndToEnd_NucmerBlocks_…`, `EndToEnd_InvertedBlock_…` |
| Q7 | validation, empty assembly, fuzz invariants | throws / zeros / invariants | `Validation_BadInputs_Throw`, `EmptyAssembly_ReportsZeros`, `AssemblyQuastMisassemblyFuzzTests` |
| Q8 | MCP wrapper | delegates | Mcp.Chromosome `EvaluateAssemblyReferenceTests` (3) |

## R1-WP24 addendum (2026-12-04): nucmer anchor extension and delta-filter (A13-3, A13-4)

Methods: `GenomeAssemblyAnalyzer.NucmerAlign`, `DeltaFilter` (`GenomeAssemblyAnalyzer.AnchorExtension.cs`), `FindReferenceAlignments` / `AnalyzeAssemblyAgainstReference` (`extend`). MCP: `nucmer_align_assemblies`, `delta_filter_alignments`, `evaluate_assembly_reference` (`extend`). Oracle: `tools/review/oracles/B10/nucmer_extend_oracle.py` (rows `TestData/Assembly/nucmer_extend_oracle.jsonl.gz`, `delta_filter_oracle.jsonl.gz`).

| ID | Test Case | Expected | Test |
|----|-----------|----------|------|
| X1 | 14 planted single-cluster cases | coordinates, errors, similarity errors, delta, total equal oracle | `NucmerAlign_OracleRows_MatchTranscribedExtension` |
| X2 | identical / single substitution / 3-bp deletion / RC query | identity 100; 1 error, identity 599/600; 3 positive deltas; reverse `(1,400,400,1)` | `NucmerAlign_IdenticalSequences_…`, `…_SingleSubstitutionBetweenAnchors_…`, `…_DeletionInQuery_…`, `…_ReverseComplementQuery_…` |
| X3 | extension vs `--noextend`, invalid options, fuzz (independent recount of errors/end from delta) | extension covers more; throws; recount equals | `…_ExtensionReachesPastMums_…`, `…_InvalidOptions_Throw`, `…_Fuzz_RecountedErrorsMatchReported_AndBoundsHold` |
| X4 | 24 delta-filter cases (-i -l -u -q -r, -o, -e; libc `rand()`) | kept alignments and order equal oracle | `DeltaFilter_OracleRows_MatchTranscribedFilter` |
| X5 | -i/-l, -q, -m, -g, -u, invalid options | hand-derived keeps | `DeltaFilter_MinIdentityAndLength_AreFilters`, `…_QueryLis_…`, `…_GlobalLis_DropsTranslocatedAlignment`, `…_Unique_…`, `…_InvalidOptions_Throw` |
| X6 | QUAST wiring | `extend: true` identity < 100 and `MinIdentity` effective; default unchanged (100) | `FindReferenceAlignments_Extend_CarriesRealIdentity_DefaultKeeps100`, `AnalyzeAssemblyAgainstReference_Extend_MinIdentityRejectsLowIdentityBlocks` |
| X7 | MCP wrappers | delegate, validate, registration list | Mcp.Chromosome `NucmerAlignAssembliesTests` (4), `ToolRegistrationContractTests` |

## R1-WP25 addendum (2026-12-04): dnadiff statistics and Mash sketch comparison (A13-5, A13-6)

Methods: `GenomeAssemblyAnalyzer.Dnadiff`, `FormatDelta` (`GenomeAssemblyAnalyzer.Dnadiff.cs`), `CompareAssembliesMinHash` (`GenomeAssemblyAnalyzer.MinHashSketch.cs`; sketch pipeline = `KmerAnalyzer.CreateMinHashSketch` / `CompareMinHashSketches`). MCP: `dnadiff_assemblies`, `compare_assemblies_minhash`. Oracles: `tools/review/oracles/B10/dnadiff_oracle.py` (+ `dnadiff_cases_gen.py`; rows `TestData/Assembly/dnadiff_oracle.jsonl.gz`), `minhash_assembly_oracle.py` (pip mmh3; rows `minhash_assembly_oracle.jsonl.gz`).

| ID | Test Case | Expected | Test |
|----|-----------|----------|------|
| D1 | 13 random multi-record cases (SNP/indel, inversion, relocation, tandem and distant duplication, insertion, translocation, RC and unaligned records) | every report field, delta text, cover flags and every show-diff row equal oracle | `GenomeAssemblyAnalyzer_Dnadiff_Tests.Report_MatchesIndependentDnadiffOracle` (13) |
| D2 | oracle rows exercise BRK, GAP, INV, JMP, DUP, SEQ | all six types present | `OracleCases_CoverEveryShowDiffFeatureType` |
| D3 | identical / one substitution / 1-base deletion and insertion / unaligned records / empty | 100 %, 0 SNP; 1 good SNP `XY`; indels `X.` / `.T`; unaligned lists; zero report | `IdenticalAssemblies_…`, `SingleSubstitution_…`, `SingleBaseDeletionAndInsertion_…`, `UnrelatedRecords_…`, `EmptyAssemblies_…` |
| D4 | validation, delta writer, determinism | throws; MUMmer layout; stable | `InputValidation`, `FormatDelta_WritesMummerLayout`, `Report_IsDeterministic` |
| M1 | 24 random two-assembly sketches (k 8-31, s 30-1000, seed 42/7) | length, sketch sizes, x, denominator, J, D equal mmh3 oracle | `GenomeAssemblyAnalyzer_AssemblyMinHash_Tests.Sketch_MatchesMmh3Oracle` (24) |
| M2 | MurmurHash3_x64_128 vectors | equal mmh3 | `MurmurHash3_MatchesMmh3Vectors` |
| M3 | identical, strand/order invariance, disjoint, exact-vs-sketch tolerance, validation, exact stays default | D 0 / 0 / 1; estimate within 5 sigma; throws | `IdenticalAssemblies_…`, `StrandAndContigOrder_…`, `DisjointAssemblies_…`, `SketchEstimate_TracksExactJaccard_…`, `InputValidation`, `ExactComparisonRemainsDefault_SketchIsOptIn` |
| W1 | MCP wrappers | delegate, validate, registration list | Mcp.Chromosome `DnadiffMinHashToolsTests` (4), `ToolRegistrationContractTests` |



## R2-WP2 addendum (2026-12-04)

Duplication sweep F270-F274: new tests are listed in the R2-WP2 addendum of `ASSEMBLY-DBG-001.md`; existing expectations unchanged.


## R2-WP5 tests (2026-12-04)

QUAST ambiguity usage / speed-up: see "R2-WP5 tests" in `ASSEMBLY-COMPLETE-001.md` (`GenomeAssemblyAnalyzer_QuastAmbiguity_Tests`, `AssemblyQuastAmbiguityFuzzTests`).

## R3-WP3 tests (2026-12-04)

A20-4 (`extend` default true): `GenomeAssemblyAnalyzer_NucmerExtension_Tests.FindReferenceAlignments_DefaultExtendsWithRealIdentity_NoExtendKeeps100`, `AnalyzeAssemblyAgainstReference_Extend_MinIdentityRejectsLowIdentityBlocks` (default == extend: true, default MinIdentity 95 effective); MCP `EvaluateAssemblyReferenceTests.EvaluateAssemblyReference_DefaultExtend_EqualsLibraryNucmerWithExtension`. Tests sourced for MUM-cluster blocks (`GenomeAssemblyAnalyzer_QuastMisassembly_Tests` end-to-end, MCP `..._NoAlignments_UsesNucmerBlocks`) pass `extend: false`.

## R3-WP4b addendum (A20-15a, F381): nucmer -f / -r
`NucmerOptions.ForwardOnly` / `ReverseOnly` (MCP `forwardOnly` / `reverseOnly`). Tests: `NucmerAlign_ForwardOnly_ReverseOnly_MatchTheStrandOracle` (12 rows of `nucmer_strand_oracle.py`: -f = forward record, -r = reverse record of the single-cluster extension transcription), `NucmerAlign_DefaultStrands_ReportBothStrandsOfTheQuery`, `NucmerAlign_ForwardAndReverseConflict_Throws`; MCP `NucmerAlign_ForwardOnlyReverseOnly_RestrictTheQueryStrand`.


## R4-WP3 addendum (F491, F493)
`GenomeAssemblyAnalyzer_NonAsciiFold_R4WP3_Tests`: `IupacComplementLower_AllBmpCharacters_EqualTheLiteralTigrincTable`, `IupacComplementLower_UStaysU_NStaysN_NonAsciiUnchanged`. MCP Chromosome: `FindReferenceAlignments_Binding_SubstringAlignsWithQuastCoordinates`, `FindReferenceAlignments_Binding_ReverseStrandAndNoExtend`.


## R4-WP6 tests (2026-12-05, F520-F523)

show-snps (A21-27a): `GenomeAssemblyAnalyzer_ShowSnps_Tests` - `OracleCases_EqualPythonTranscription_AllFlagSets` (170 rows x 6 flag sets of `show_snps_oracle.py`: text of -C -T -H / -q -l -x 3 / -I -x 2 -T / -r -T -l -x 1 / -q -C -I -x 5 -H / default), `Substitution_Record_PositionsBufferDistanceCoverage`, `Deletion_And_Insertion_Records_FollowDeltaSign`, `IupacCompatible_And_NWildcard_AreNoSnp_ButIncompatibleIs`, `ReverseQuery_PositionsAreForwardCoordinates_FrameMinusOne`, `SecondAlignment_MakesConflictCounters_AndDashC_DropsThem`, `Context_SurroundsRecords_AndMarksSequenceEnds`, `SortByQuery_ReordersRecords_AndBufferUsesQueryPositions`, `Invalid_Input_Throws`; the Dnadiff tests (13 oracle cases) stay green with `DnadiffSnps` delegating to `ShowSnps`.

QUAST counts and modes (A21-27b, A21-28): `GenomeAssemblyAnalyzer_QuastEdits_Tests` - `OracleCases_EqualPythonPort_AllKinds` (800 rows of `quast_misassembly_oracle.py genwp6`: 160 each snps / large / frag / sv / feat; every misassembly, N50, mismatch, indel, per-100-kbp, N, feature, SV, TE, fragmented field and the GFF), `SingleAlignment_CountsMismatchInsertionDeletion_FromDelta`, `AlignmentWithoutDelta_ContributesNoCounts_AndReportsUnavailable`, `LocalMisassemblyStretch_IsCountedAsMismatchesAndIndel_NotAsMisassembly`, `LargePreset_HasTheSourcedValues`, `Fragmented_TranslocationBetweenFragmentEnds_IsNoMisassembly`, `StructuralVariationBed_MatchedRelocation_IsNotCounted`, `Features_FullAndPartial_AndGffFormat`, `MisassemblyGff_Format_MatchesGff3Entry`, `MinContig_RemovesShortContigs_BeforeTheAnalysis`, `FindReferenceAlignments_PassesTheDelta_SoCountsComeFromTheRealAlignment`. Fuzz: `AssemblyQuastEditsFuzzTests` (600 planted alignments: QUAST counts = `ShowSnps` records; 300 random option sets never throw). MCP Chromosome: `ShowSnpsQuastModesToolsTests` (4), `QuastThresholdForwardingTests.Norm` extended for the new list fields, `ToolRegistrationContractTests` (+ `show_snps_assemblies`).

## R4-WP11a addendum (2026-12-05): nucmer `--maxmatch`, SAM, promer prepro, dnadiff `.report` (A21-39, A21-40, F553-F556)

`GenomeAssemblyAnalyzer_NucmerMaxMatchSam_Tests`: `FindNucmerAnchors_AllMatchTypes_MatchBruteForceOracle_120Cases` (360 comparisons), `FindNucmerAnchors_MatchTypesAreNested`, `NucmerAlign_MaxMatch_AlignsBothCopiesOfARepeat_DefaultDoesNot`, `NucmerOptions_MaxMatchAndMum_Conflict`, `FormatNucmerSam_MatchesOracle_70Documents`, `NucmerAlignSam_EndToEnd_CigarAndTagsAreConsistentWithTheAlignment`, `FormatNucmerSam_Arguments`. `GenomeAssemblyAnalyzer_DnadiffReportText_Tests`: `FormatDnadiffReport_MatchesOracle_30Reports`, `FormatDnadiffReport_HandBuiltGolden_Sections`, `FormatDnadiffReport_PrintfRounding_IsHalfEvenOnTheExactBinaryValue`, `FormatDnadiffReport_EmptyQueryWithReference_DiesLikePerl`, `FormatDnadiffReport_EndToEnd_FromDnadiff`. `GenomeAssemblyAnalyzer_PromerPrepro_Tests`: `FormatPromerPrepro_MatchesOracle_130Documents`, `PromerTranslate_HandWorked_AllSixFrames`, `PromerMaskFrame_FollowsPreproMasking`, `FormatPromerPrepro_Layout_AndValidation`. MCP (`NucmerSamDnadiffReportToolsTests`): `NucmerAlign_MaxMatch_AlignsRepeatCopies_AndConflictsWithMum`, `NucmerAlign_SamFormat_ReturnsLibrarySam_AndValidates`, `Dnadiff_ReportText_DelegatesToFormatter`, `FitGenomeScope_TransformExp_IsForwarded_AndValidated`. Remaining (not ported): the protein `mummer`, `mgaps` in amino-acid space, `postpro` and the `PROMER` delta of promer.

## R4-WP11c addendum (2026-12-05): promer protein match finder, mgaps in amino-acid space, postpro, PROMER delta (A21-39, F630-F635)

`GenomeAssemblyAnalyzer_PromerAlign_Tests`: `FindPromerAnchors_MatchOracle_AllMatchTypes` (160 cases, > 5000 anchors), `FindPromerClusters_MatchOracle` (> 1800 clusters), `PromerAlign_MatchesOracle_AlignmentsAndDeltaText` (1945 alignments: every coordinate, error count, delta value and the delta text; > 1000 with indels, > 1200 on a reverse frame), `PromerAlign_FrameRecoveredFromCoordinates_EqualsClusterFrame`, `PromerAlign_HandWorked_SingleExactProtein_ForwardAndReverse` (hand-checked spans 1..78, 2..76, 78..1; PROMER sign convention), `FormatPromerClusters_Layout`, `PromerOptions_AreValidated`. Oracle `tools/review/oracles/B10/promer_oracle.py` (160 cases embedded as `TestData/Assembly/promer_oracle.jsonl.gz`; `python3 promer_oracle.py selfcheck` verifies BLOSUM45/62 against Biopython and notes that MUMmer's BLOSUM80 differs from NCBI's). Fuzz: `AssemblyPromerFuzzTests.RandomInputs_NeverThrow_AndKeepFormatInvariants` (150 random inputs). MCP: `PromerToolsTests` (3: `promer_align_assemblies`, `promer_clusters_assemblies`, `promer_anchors_assemblies`, `promer_prepro` delegate to the analyzer and validate options).

## R7-WP3 addendum (2026-12-05): show-coords / show-aligns of nucmer and promer deltas (F720-F723)

`GenomeAssemblyAnalyzer_ShowCoords_Tests`: `ShowCoords_MatchesOracle_AllSwitches` (206 documents of `show_coords_oracle.py`: -b -B -c -d -g -G -H -I -k -l -L -o -q -r -T -w and the amino-acid extension, text and warnings), `ShowAligns_MatchesOracle_NucmerAndPromer` (160 documents: -q -r -w -m -x -c, text and warnings), `ParseDeltaFile_ComputesIdentitySimilarityStop_AsDeltaAlignmentRead`, `ShowCoords_Default_PrintsHeaderAndRows`, `ShowCoords_Brief_MergesOverlappingAlignmentsRegardlessOfStrand`, `ShowCoords_IdentityAndLengthCutoffs_AndTabular`, `ShowCoords_Btab_UsesQueryFirstColumnsAndDate`, `ShowCoords_OptionConflicts_ReportTheSourceWarnings`, `ShowCoords_InvalidInput_Throws`, `ShowCoords_Promer_ComputesFramesAndKeepsNucleotideCoordinates_AminoAcidOption`, `CFixed_RoundsTheExactBinaryValueHalfToEven_AsPrintf`, `ShowAligns_Nucmer_RendersMismatchAndIndelMarks`, `ShowAligns_ErrorsAreReported`. Fuzz `AssemblyShowCoordsFuzzTests`: `Nucmer_Delta_RoundTrips_AndDisplaysReconcile` ('^' columns = Errors, alignments = BEGIN blocks), `Promer_Delta_RoundTrips_AndFramesMatch`, `RandomDeltaText_NeverCrashesWithAnythingButDocumentedExceptions`. MCP `ShowCoordsToolsTests`: `ShowCoords_DelegatesWithOptions`, `ShowCoords_InvalidInput_ThrowsArgumentException`, `ShowAligns_DelegatesAndValidates`.


## R10-WP1 addendum (F802)

`GenomeAssemblyAnalyzer_NonAsciiFold_R10WP1_Tests` locks the ASCII-only fold in `ShowAligns` (promer `Mark`), `PromerSymbol`, the promer text and the QUAST cs-mismatch count; see ASSEMBLY-DBG-001 R10-WP1 addendum.


## R10-WP11 tests (2026-12-15): real nucmer 3.23 (F903)

`SequenceAssembler_AssemblersRealBinary_R10WP8_Tests.Nucmer_DeltaFile_EqualsRealNucmer` (8 cases of `assemblers_real_oracle.jsonl.gz`: 7 byte-identical, 1 differing by one duplicated alignment block = the MUMmer 4.0.1 `isShadowedCluster` index-0 quirk of the port vs 3.23). Evidence: `docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md` (R10-WP11).

## R10-WP18 tests (2026-12-16): F984

`SequenceAssembler_AssemblersRealBinary_R10WP8_Tests.Nucmer_DeltaFile_Mummer323ShadowScan_EqualsRealNucmerOnAllCases` (`NucmerOptions.ShadowScanIncludesFirstAlignment = true`: the delta file equals real nucmer 3.23 on all 8 cases); `Nucmer_DeltaFile_EqualsRealNucmer` keeps pinning the 4.0.1 default (7 identical, 1 with the duplicate block). Evidence: `docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md` (R10-WP18).

## R16-WP2 tests (2026-12-16): F1330-F1333

`GenomeAssemblyAnalyzer_StdSortTieOrder_R16WP2_Tests`: `NucmerDeltaFilterShowDiff_ClusterTies_MatchRealBinaries` (40 rows of `nucmer_real_oracle.jsonl.gz`: real nucmer 3.23 delta, `delta-filter -m -1 -q -r -g`, `show-diff -rH / -qH`; 31 rows with more than 16 alignments), `LibstdcxxSort_SmallRanges_AreStable_AndLargeRanges_AreSortedPermutations` (400 fuzz sizes), `LibstdcxxSort_LargeTiedRange_DiffersFromStableOrder`; `GenomeAssemblyAnalyzer_PromerAlign_Tests.PromerAlign_ClusterTieOrder_MatchesRealPromerBinary` (40 rows of `promer_real_oracle.jsonl.gz`, > 16 clusters in 35+ rows); the 160-row `promer_oracle.jsonl.gz` is regenerated with the libstdc++ sort (10 rows changed, all 160 equal the staged real promer); `SequenceAssembler_IdbaContigGraph_Tests.LibstdcxxSort_MatchesGccStdSort_OnRecordedOutputs` (g++ recorded outputs). Evidence: `docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md` (R16-WP2).

## R16-WP3 tests (2026-12-20): F1340-F1345

`GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests` (7 tests, real MUMmer 3.23 outputs, corpora `mummer_suite_{nucopts,tools,dnadiff,mgaps}_real_oracle.jsonl.gz` from `mummer_suite_real_oracle.py`): `NucmerOptionMatrix_Delta_MatchesRealBinary` (60 cases: `--mum/--maxmatch/--mumreference`, `-l -c -g -d -D -b`, `-f/-r`, `--noextend --nooptimize --nosimplify --banded`), `ShowCoordsOptionMatrix_MatchesRealBinary` (40 deltas x 37 switch sets: `-r -q -c -l -T -H -B -I -L -o -d -b -g -w` and combinations, stdout and stderr warnings), `ShowSnpsOptionMatrix_MatchesRealBinary` (`-C -T -r -q -l -x -I -H`), `DeltaFilterOptionMatrix_MatchesRealBinary` (`-i -l -u -o -q -r -g -m -1` and combinations), `ShowAlignsOptionMatrix_MatchesRealBinary` (`-w -r -q -x`, error path; `Mummer323Layout`), `DnadiffFileSet_MatchesRealBinary` (50 cases: .report .1delta .mdelta .1coords .mcoords .snps .qdiff .rdiff .unref .unqry), `MummerAnchors_And_MgapsClusters_MatchRealBinaries` (200 rows: `mummer -mum|-mumreference|-maxmatch -b` anchors and `mgaps` cluster extents). Fuzz: `AssemblyMummerSuiteFuzzTests`. MCP: `ShowAligns_Mummer323Layout_DelegatesToTheOption`.


## R19c tests (2026-12-21): promer deltas and the show-tiling corpus (F1670-F1673)

`GenomeAssemblyAnalyzer_PromerToolsReal_R19c_Tests` (corpora `mummer_r19c_{promertools,tiling}_real_oracle.jsonl.gz`, oracle `mummer_r19c_real_oracle.py`): `Corpora_HaveTheDocumentedShape`, `ShowCoords_OnPromerDeltas_MatchesRealBinary` (3989 runs), `ShowSnps_OnPromerDeltas_IsNotModelled_OpenDifference` and `ShowAligns_OnPromerDeltas_IsNotModelled_OpenDifference` (both replaced in R20b by `..._MatchesRealBinary`), `ShowTiling_Corpus_FollowsTheDocumentedPlacementRule_OfTheDefaultOutput`. The three replay methods of `GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests` (`ReplayShowCoords` / `ReplayShowSnps` / `ReplayShowAligns`) are shared; the R16-WP3 tests call them with the nucmer corpus unchanged.
Evidence: `docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md` (R19c).

## R20b tests (2026-12-21): promer show-snps / show-aligns, show-tiling (F1870-F1879)

`GenomeAssemblyAnalyzer_PromerToolsReal_R19c_Tests` (now 11 tests; corpora `mummer_r19c_{promertools,tiling}_real_oracle.jsonl.gz` and the fresh `mummer_r20b_{promertools,tiling,random}_real_oracle.jsonl.gz`, oracles `mummer_r19c_real_oracle.py` seeds 2001 / 2002 and `mummer_r20b_random_oracle.py`; all outputs of the apt MUMmer 3.23 binaries):
- `ShowSnps_OnPromerDeltas_MatchesRealBinary` (1200 runs; replaces `ShowSnps_OnPromerDeltas_IsNotModelled_OpenDifference`): amino acid substitutions, frames, `-r -q -C -I -l -T -H -x`, tie order of equal records.
- `ShowAligns_OnPromerDeltas_MatchesRealBinary` (512 runs; replaces `ShowAligns_OnPromerDeltas_IsNotModelled_OpenDifference`): reference / match / query line of the 3.23 layout, BLOSUM45/62/80.
- `ShowTiling_OnNucmerDeltas_MatchesRealBinary` (5920 runs: `-a -c -x -g -i -l -v -V` and the `-p -t -u` files) and `ShowTiling_OnPromerDeltas_MatchesRealBinary` (3700 runs; syntenic-extent coverage, unlimited `-g`).
- `FreshRealRuns_R20b_MatchRealBinary`: 11100 nucmer and 4440 promer show-tiling runs, 4835 show-coords, 1440 show-snps and 584 show-aligns runs of fresh cases (never used for the fit).
- `ShowTiling_RandomRepeats_ReproducesTheRealRun_ForTheSeedOfItsStartSecond`: 240 real `-R` runs (`-R`, `-R -a`, `-R -V 40`, `-R -g -1` with `-p` / `-t`); the glibc generator seeded with a second of the recorded window reproduces stdout and both files.
- `Corpora_HaveTheDocumentedShape`, `ShowCoords_OnPromerDeltas_MatchesRealBinary`, `ShowTiling_Corpus_FollowsTheDocumentedPlacementRule_OfTheDefaultOutput` unchanged.
`GenomeAssemblyAnalyzer_ShowSnps_Tests.OracleCases_EqualPythonTranscription_AllFlagSets`: the python transcription `show_snps_oracle.py` orders the final records with the libstdc++ `std::sort` port (`libstdcxx_sort.py`); `show_snps_oracle.jsonl.gz` regenerated (`gen 1 170`, 4 cases change: ss40, ss44, ss52, ss133, only the order of records equal in all four sort keys). The R16-WP3 replay `ReplayShowSnps` sets `ShowSnpsOptions.Promer` from the delta header. MCP (`Seqeron.Mcp.Chromosome.Tests.ShowTilingToolTests`, 5 tests): `ShowTiling_DelegatesAndReturnsTheRealOutput`, `ShowTiling_Options_AreForwarded` (`-a`, `-i 99.5` with `-u` / `-t` contents and `-x`, from real runs), `ShowTiling_PseudoMolecule_IsReturnedWithQuerySequences` (real `-p`), `ShowTiling_InvalidInput_ThrowsArgumentException`, `ShowSnps_PromerDeltaText_ReportsAminoAcidSubstitutions` (real promer `show-snps -T`).
Evidence: `docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md` (R20b).

## R16-WP19 addendum (C3): MCP value test for `compare_assemblies_minhash`

`Seqeron.Mcp.Chromosome.Tests.McpValueTestsR22a.CompareAssembliesMinHash_MatchesMmh3MashOracle` (2 cases): 600-base LCG sequence against a copy with every 40th base substituted plus a 100-base novel tail, k = 15 / s = 100 (lengths 600 / 700, 100 / 100 hashes, 47 shared of 100, Jaccard 0.47, Mash distance 0.029809186967248835) and k = 11 / s = 50 (24 of 50, 0.48, 0.039351280208752615). Oracle: oracle `tools/review/oracles/B10/mcp_value_oracle_r22a.py` (reuses the independent oracles; sequences from a 31-bit LCG that the C# test re-implements) on top of `minhash_assembly_oracle.py` (pip mmh3 = MurmurHash3_x64_128 as Mash `hash.cpp`, Mash `CommandDistance` merge).

## R33a addendum (2026-12-25): metaQUAST with supplied references

- `GenomeAssemblyAnalyzer_MetaQuast_Tests`: `AnalyzeReferencesAlignments_MatchesMetaQuastPort` (160 cases: combined report, events, partition, per-reference reports and counts, matrix, not aligned), `TwoGenomesInOneContig_IsAnInterspeciesTranslocation_OneGenomeTwoSequences_IsNot`, `PartiallyUnalignedContig_IsAPossibleMisassembly_OfTheReferenceItAligns`, `AnalyzeAssemblyAgainstReferences_Nucmer_FindsTheChimera_AndUsesAllAmbiguousAlignments`, `References_AreValidated`, `SequenceNames_AreCorrectedAndMadeUnique`.
- MCP (`MetaQuastAndNucmerAnchorToolsTests`): `EvaluateAssemblyMetaQuast_ForwardsToTheLibrary`, `NucmerAlignAssemblies_IncludeAnchors_ReturnsTheLibraryAnchors`, `EvaluateAssemblyReference_SerializesTheMisassemblyGff`.
- Evidence: `docs/Evidence/ASSEMBLY-COMPARE-001-Evidence.md` (R33a).

## B10 P31: delta-filter input checks

- `GenomeAssemblyAnalyzer_InputValidation_Tests.DeltaFilter_AlignmentPastDeclaredLength_RejectedOnlyByMinUnique`, `DeltaFilter_CoordinateBelowOne_ArgumentException`.

## B10 P39 addendum: QUAST option bounds and array-argument validation

| ID | Case | Expected | Test |
|----|------|----------|------|
| P39-1 | ambiguityScore given | usage all (also 0.99); keepAmbiguityUsage keeps usage | `QuastOptionBoundsTests.AmbiguityScore_Given_ForcesUsageAll_AsQuast` |
| P39-2 | ambiguityScore outside [0.8, 1] | ArgumentOutOfRangeException | `AmbiguityScore_OutsideQuastRange_IsRejected`, `_RangeEnds_AreAccepted` |
| P39-3 | minIdentity / local / extensive bounds | as options_parser.py | `IdentityAndMisassemblySizes_FollowQuastBounds` |
| P39-4 | large with explicit extensive 1000 | kept | `LargePreset_DoesNotOverrideExplicitValues` |
| P39-5 | null item / null record field in any array argument of a Chromosome tool | ArgumentException naming it | `NullArrayItemTests` (every tool, by reflection) |

## P41: metaQUAST --ambiguity-score

- `evaluate_assembly_metaquast` takes `ambiguityScore` (metaquast.py passes it to every quast.py run, which then uses all equally good alignments) and `keepAmbiguityUsage`. Tests: `EvaluateAssemblyMetaQuast_AmbiguityScore_DecidesWhichGenomesGetTheContig`, `MetaQuastAmbiguityScoreCorpusTests` (400 cases).
