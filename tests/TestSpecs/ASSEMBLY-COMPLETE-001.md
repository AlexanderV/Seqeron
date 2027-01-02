# Test Specification: ASSEMBLY-COMPLETE-001

**Test Unit ID:** ASSEMBLY-COMPLETE-001
**Area:** Assembly
**Algorithm:** Assembly completeness — BUSCO-like marker-gene classification and k-mer spectrum evaluation (Merqury completeness / QV, GenomeScope error rate / genome size)
**Algorithm doc:** [docs/algorithms/Assembly/Assembly_Completeness.md](../../docs/algorithms/Assembly/Assembly_Completeness.md)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect (B10 sweep U2)
**Last Updated:** 2026-11-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Simão et al. 2015 BUSCO; Manni et al. 2021 BUSCO v5 — `busco_tools/hmmer.py` (`_sort_matches`, `_get_busco_percentages`, `record_results`) | 3 (reference implementation) | 10.1093/bioinformatics/btv351; https://gitlab.com/ezlab/busco/-/raw/master/src/busco/busco_tools/hmmer.py | 2026-11-25 |
| 2 | Huang & Li 2023 compleasm — `compleasm.py` v0.2.6 (`pass_tids`, `record_1st_gene_label`, `get_region_clusters`) and main | 3 | 10.1093/bioinformatics/btad595; https://raw.githubusercontent.com/huangnengCSU/compleasm/v0.2.6/compleasm.py | 2026-11-25 |
| 3 | Rhie et al. 2020 Merqury — `eval/qv.sh`, `eval/spectra-cn.sh`, `build/filt.sh`, `HistToPloidyDepth.java` | 3 | 10.1186/s13059-020-02134-9; https://raw.githubusercontent.com/marbl/merqury/master/ | 2026-11-25 |
| 4 | Vurture et al. 2017 GenomeScope — `genomescope.R` (`error_rate` uniroot, `total_len`) | 3 | 10.1093/bioinformatics/btx153; https://raw.githubusercontent.com/schatzlab/genomescope/master/genomescope.R | 2026-11-25 |
| 5 | BLAST+ defaults (megablast word_size 28, blastn task 11; blastn reward 2 / penalty −3 / gap 5,2 = `SequenceAligner.BlastDna`) | 2 | BLAST+ User Manual | 2026-11-25 |
| 7 | NCBI blast_stat.c (`blastn_values_2_3`, `BLAST_ComputeLengthAdjustment`), Karlin & Altschul 1990; NCBI BLAST+ 2.12.0 blastn run | 3 | https://raw.githubusercontent.com/ncbi/ncbi-cxx-toolkit-public/master/src/algo/blast/core/blast_stat.c | 2026-12-03 |
| 6 | Biopython 1.88 `PairwiseAligner` (local), scipy 1.18.1 `brentq` | 3 | pip-installed | 2026-11-25 |

### 1.2 Key Evidence Points

1. BUSCO classes Complete (= Single-copy + Duplicated), Fragmented, Missing; every percentage is over n; summary `C:x%[S:x%,D:x%],F:x%,M:x%,n:N` with `round(·, 1)` (source 1).
2. compleasm (aligned-fraction mode): valid hit = mapped rate ≥ min_length_percent (0.6) OR identity ≥ min_identity; complete = mapped rate ≥ min_complete (0.9); several complete hits → Duplicated on different contigs or > 1 overlap cluster (half-open, abutting merges) (source 2).
3. Merqury: solid = count > filt, filt = first histogram valley of `kmerHistToPloidyDepth`; completeness = |asm ∩ solid| / |solid|; QV = −10·log10(1 − (1 − ASM_ONLY/TOTAL)^(1/k)) with ASM_ONLY counted against all read k-mers (source 3).
4. GenomeScope: read error rate = root of Σ C(k,i)x^i(1−x)^(k−i)·T = E, i.e. 1 − (1 − E/T)^(1/k); genome size = (T − E)/(2·kcov) (source 4).

### 1.3 Documented Corner Cases

- Marker on the reverse strand → '-' hit, forward marker coordinates.
- Abutting complete copies on one contig → Single (compleasm cluster merge); spaced copies → Duplicated.
- Marker shorter than the seed word (default 28) → seeded by its whole length (exact occurrence required).
- Diverged marker (no exact 28-mer) → Missing at the default seed; anchored with `seedWordSize` 11 and judged by E-value.
- Histogram with a zero-slope plateau before the rise → no valley, filt 0 (Merqury); histogram rising from its first line → filt = second depth − 1.
- No assembly-only k-mer → QV +∞ (MCP null); assembly shorter than k → QV/E NaN (Merqury "asm has no kmers").
- No assembly → completeness NaN (MCP null).

### 1.4 Known Failure Modes / Pitfalls

1. Forward-strand-only marker search (old) misses reverse-strand genes.
2. D% relative to C instead of n (old).
3. Per-distinct-k-mer singleton fraction reported as a per-base error rate (old).
4. Including error k-mers in the genome-size numerator (old).
5. Percent evaluated as count·100/n instead of BUSCO's count/n·100 changes `round(·,1)` at ties (199/2000).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `AssessCompleteness(assembly, markerGenes, identityThreshold = 0.9, coverageThreshold = 0.9, minLengthFraction = 0.6, seedWordSize = 28, maxEValue = null)` | GenomeAssemblyAnalyzer | Canonical | compleasm classification, BUSCO percentages |
| `FindMarkerHits(marker, assembly, seedWordSize = 28, maxEValue = null)` | GenomeAssemblyAnalyzer | Canonical | Seeded SW-Gotoh (`SequenceAligner.LocalAlignAffine`, `BlastDna`); hits carry `BitScore`/`EValue` |
| `BlastStatistics.GetBlastnGappedParameters` / `ComputeLengthAdjustment` / `EValue` / `BitScore` | BlastStatistics (Alignment) | Canonical | NCBI blastn Karlin-Altschul statistics |
| `KmerEnumerator.Position` | Core | Additive | positional seed index |
| `CompletenessResult.BuscoNotation` / `SingleCopyPercent` / `FragmentedPercent` / `MissingPercent` | GenomeAssemblyAnalyzer | Derived | BUSCO `record_results` |
| `EstimateCompletenessFromKmers(spectrum, assembly?, expectedCoverage = 0, canonical = true)` | GenomeAssemblyAnalyzer | Canonical | Merqury + GenomeScope; assembly k-mers via `KmerAnalyzer.CountKmers(AcgtOnly, Canonical)` |
| `EstimateCompletenessFromKmers(spectrum, expectedCoverage = 0)` | GenomeAssemblyAnalyzer | Legacy tuple | Delegates; completeness NaN |
| MCP `assess_completeness`, `estimate_completeness_from_kmers` | ChromosomeTools | Wrapper | Delegate |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | S + D + F + M = n; C = S + D; all percentages = class / n · 100 | Yes | Source 1 |
| INV-2 | Hit coverage = (MarkerEnd − MarkerStart + 1)/m ∈ (0, 1]; identity ∈ [0, 1]; 0 ≤ Start ≤ End < contig length | Yes | Source 2 |
| INV-3 | 0 ≤ completeness ≤ 1; AssemblySolidKmers ≤ SolidKmers; ASM_ONLY ≤ TOTAL | Yes | Source 3 |
| INV-4 | ErrorRate = 1 − (1 − E/T)^(1/k) equals GenomeScope's uniroot (|Δ| ≤ 2.3e-16) | Yes | Source 4, oracle |
| INV-5 | Solid k-mers have count > filt, error k-mers count ≤ filt | Yes | Source 3 |

---

## 4. Test Cases

### 4.1 MUST Tests

| ID | Test Case | Expected Outcome | Test |
|----|-----------|------------------|------|
| M1 | 13 oracle scenarios (strands, duplicates, tandem, fragments, indel, substitutions, lower case/N) — hits and class | Evidence table | `GenomeAssemblyAnalyzer_Completeness_Tests.FindMarkerHits_AndClassification_MatchOracle` |
| M2 | Reverse-strand coordinates | c1 − 100–202, marker 97–199, 102/103, 103/300 | `FindMarkerHits_ReverseStrand_ReportsForwardCoordinates` |
| M3 | Seed limit (substitution every 20 bp) | Missing | `AssessCompleteness_SeedRequirement_DivergedMarkerWithoutExactWordIsMissing` |
| M4 | Short marker (< 28 bp) | exact hit, Single | `AssessCompleteness_ShortMarker_IsSeededByItsWholeLength` |
| M5 | compleasm pass filter / inclusive thresholds | Fragmented / Missing / Fragmented / Single | `AssessCompleteness_Thresholds_FollowCompleasmPassFilter` |
| M6 | BUSCO percentages over n (multi-marker) | S1 D1 F1 M1, D% 25, notation | `AssessCompleteness_MultiMarker_BuscoPercentagesOverN`; MCP `AssessCompleteness_DuplicatedAndMissing_BuscoPercentagesOverN` |
| M7 | BUSCO notation rounding | 4 oracle strings | `BuscoNotation_MatchesBuscoOneLineSummary` (4) |
| M8 | Validation (both methods) | ArgumentNull / ArgumentOutOfRange / Argument | `AssessCompleteness_InvalidArguments_Throw`, `EstimateCompletenessFromKmers_InvalidArguments_Throw`; MCP `*_Schema_ValidatesCorrectly` |
| M9 | Merqury filt / GenomeScope error & size / Merqury completeness & QV | valley table row 1 | `EstimateCompletenessFromKmers_MerqurySolidThreshold_GenomeScopeErrorAndSize_MerquryCompletenessAndQv`; MCP `EstimateCompletenessFromKmers_WithAssembly_MerquryCompletenessAndQv` |
| M10 | canonical = false | 1/12, QV 4.3175 | `EstimateCompletenessFromKmers_NonCanonical_CountsAssemblyForwardOnly` |
| M11 | expectedCoverage override, no assembly | size 15, completeness NaN | `EstimateCompletenessFromKmers_ExpectedCoverage_OverridesPeak`; MCP `EstimateCompletenessFromKmers_SpectrumOnly_ErrorRateAndSize_NoCompleteness` |
| M12 | Merqury quirks (plateau, rising start) | filt 0 / 2 | `EstimateCompletenessFromKmers_MerquryQuirks_PlateauAndRisingStart` |
| M13 | QV +∞ / NaN | | `EstimateCompletenessFromKmers_NoAssemblyOnlyKmers_QvIsInfinite` |
| M15 | Seed word 11 anchors the diverged marker; E-value/bit score = NCBI blastn (3.38e-138, 474) | hit 100–399, E 3.3818422313752646e-138 | `FindMarkerHits_SeedWord11_AnchorsDivergedMarker_WithBlastnEValue` |
| M16 | `maxEValue` filter | 1e-100 keeps, 1e-200 drops (FindMarkerHits + AssessCompleteness) | `FindMarkerHits_MaxEValue_DiscardsHitsAboveCutoff` |
| M17 | Exact-hit E-value = table formula; seed words 31–1000 (no 2-bit limit) identical hit | | `FindMarkerHits_ExactHit_EValueMatchesFormulaAndSurvivesBlastnDefaultCutoff`, `FindMarkerHits_SeedWordLongerThanTwoBitLimit_FindsSameHit` |
| M18 | Seed option validation | ArgumentOutOfRange (word < 4, E <= 0/NaN) | `FindMarkerHits_InvalidSeedOptions_Throw`; MCP `AssessCompleteness_Schema_ValidatesCorrectly` |
| M19 | BlastStatistics: table row, oracle E/bits/ℓ (4 cases), odd-score round-down, unsupported scoring | oracle `--table` | `BlastStatistics_Tests` (4 tests, 7 cases) |
| M20 | MCP forwards seedWordSize / maxEValue | Missing -> Single -> Missing | MCP `AssessCompleteness_SeedWordSizeAndMaxEValue_AreForwarded` |
| M21 | `KmerEnumerator.Position` | 0,1,2,3,4 | `PerformanceExtensionsTests.KmerEnumerator_Position_IsStartOfCurrent` |
| M14 | Random cross-check | oracle 400/400 (both); naive reference 400 + planted copies 150 | Fuzz `AssemblyCompletenessFuzzTests` (2) |

### 4.2 SHOULD Tests

| ID | Test Case | Expected Outcome | Test |
|----|-----------|------------------|------|
| S1 | Legacy tuple overload values | {4,4,2,1}: error 0, size 3; 1:100/30:1000 6-mers: error 5.5448e-4, size 1000 | `GenomeAssemblyAnalyzer_MutationKillers2_Tests.EstimateCompletenessFromKmers_PeakErrorAndSize`, `GenomeAssemblyAnalyzerTests.EstimateCompletenessFromKmers_ValidSpectrum_ReturnsEstimates` |
| S2 | One-line histogram, expected coverage half-even | size 2; round(5.5) = 6 | `GenomeAssemblyAnalyzer_MutationKillers4_Tests.EstimateCompletenessFromKmers_AllSingletons_AndExpectedCoverage` |
| S3 | Periodic self-RC marker stays single-copy | Single | MCP `AssessCompleteness_MarkerPresent_ReportsComplete` |

### 4.3 COULD Tests

| ID | Test Case | Expected Outcome | Test |
|----|-----------|------------------|------|
| C1 | Empty marker list | n 0, notation all 0.0 | `AssessCompleteness_InvalidArguments_Throw` |

---

## 5. Audit of Existing Tests

| Test | Status | Action |
|------|--------|--------|
| `GenomeAssemblyAnalyzer_MutationKillers2_Tests.EstimateCompletenessFromKmers_PeakErrorAndSize` | Locked singleton-ratio error 0.25, size 2, completeness 1 (unsourced) | Corrected to oracle: error 0, size 3, completeness NaN |
| `GenomeAssemblyAnalyzer_MutationKillers4_Tests.EstimateCompletenessFromKmers_AllSingletons_AndExpectedCoverage` | Locked (0, 1.0, 0) and size 5 (integer division) | Corrected: (NaN, 0, 2), size round(5.5) = 6 |
| `GenomeAssemblyAnalyzerTests.EstimateCompletenessFromKmers_ValidSpectrum_ReturnsEstimates` | Non-DNA k-mers of mixed length; weak bounds | Real 6-mers; exact oracle values |
| `GenomeAssemblyAnalyzer_MutationKillers2_Tests.AssessCompleteness_CompleteAndMissingMarkers` | "Absent" G80 is found on the reverse strand (C40) | Absent marker (GT)40 |
| `GenomeAssemblyAnalyzer_MutationKillers3/4/6` completeness tests, `GenomeAssemblyAnalyzerTests.AssessCompleteness_*` | Consistent with sources (D% equal for n = C) | Kept |
| MCP `EstimateCompletenessFromKmersTests` | Mixed-length pseudo k-mers, completeness 1 without assembly | Rewritten with oracle values |

## R1-WP1 addendum (2026-11-25): ASCII fold, span unit lookup, `IsValidDna` (A15-7, A11-6)

`GenomeAssemblyAnalyzer`: five `ToUpperInvariant` folds -> `SequenceCase.ToUpperAscii`; `FindRepetitiveRegions` unit counts via `KmerEnumerator` + span lookup (new private `UnitCounts`); private `IsAcgt` deleted -> `IsValidDna` (identical on the upper-cased input). New tests in `Unit/Chromosome/GenomeAssemblyAnalyzer_AsciiFold_Tests.cs`: `FindRepetitiveRegions_NonAsciiLetter_ActsAsNonAcgtSymbol` (U+017F, U+0130 vs N), `FindRepetitiveRegions_LowerCase_EqualsUpperCase`, `EstimateCompletenessFromKmers_LongSAndS_AreDistinctKmers`, `EstimateCompletenessFromKmers_Canonical_NonAsciiKmer_RejectedAsNotAcgt`, `FindMarkerHits_NonAsciiMarkerBase_FullLengthHitFound`, `FindMarkerHits_LowerCaseMarkerAndAssembly_FullIdentity`, `FindSyntenicBlocks_NonAsciiQueryLetter_ActsAsNonAcgt`, `CalculateLocalQuality_NonAsciiLetter_ExcludedFromGc`.

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP `AssemblyUtilityToolsTests` (Chromosome): `FindMarkerHits_Binding_ForwardHitGeometry`, `FindMarkerHits_Binding_ReverseStrandKeepsForwardSequenceCoordinates`, `FindMarkerHits_SeedWordSizeAndMaxEValue_AreForwarded`, `FindMarkerHits_Schema_ValidatesCorrectly`. Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`AssemblyCompletenessFuzzTests`** (`Fuzzing/AssemblyCompletenessFuzzTests.cs`, 2 test methods): `EstimateCompletenessFromKmers_RandomReadSets_MatchNaiveMerquryGenomeScopeReference`, `AssessCompleteness_PlantedExactCopies_HaveTheirConstructedBuscoClass`

**`GenomeAssemblyAnalyzer_Completeness_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_Completeness_Tests.cs`, 19 test methods): `FindMarkerHits_AndClassification_MatchOracle`, `FindMarkerHits_ReverseStrand_ReportsForwardCoordinates`, `AssessCompleteness_SeedRequirement_DivergedMarkerWithoutExactWordIsMissing`, `AssessCompleteness_ShortMarker_IsSeededByItsWholeLength`, `FindMarkerHits_SeedWord11_AnchorsDivergedMarker_WithBlastnEValue`, `FindMarkerHits_MaxEValue_DiscardsHitsAboveCutoff`, `FindMarkerHits_ExactHit_EValueMatchesFormulaAndSurvivesBlastnDefaultCutoff`, `FindMarkerHits_SeedWordLongerThanTwoBitLimit_FindsSameHit`, `FindMarkerHits_InvalidSeedOptions_Throw`, `AssessCompleteness_Thresholds_FollowCompleasmPassFilter`, `AssessCompleteness_MultiMarker_BuscoPercentagesOverN`, `BuscoNotation_MatchesBuscoOneLineSummary`, `AssessCompleteness_InvalidArguments_Throw`, `EstimateCompletenessFromKmers_MerqurySolidThreshold_GenomeScopeErrorAndSize_MerquryCompletenessAndQv`, `EstimateCompletenessFromKmers_NonCanonical_CountsAssemblyForwardOnly`, `EstimateCompletenessFromKmers_ExpectedCoverage_OverridesPeak`, `EstimateCompletenessFromKmers_MerquryQuirks_PlateauAndRisingStart`, `EstimateCompletenessFromKmers_NoAssemblyOnlyKmers_QvIsInfinite`, `EstimateCompletenessFromKmers_InvalidArguments_Throw`

**`GenomeAssemblyAnalyzer_MutationKillers2_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_MutationKillers2_Tests.cs`, 7 test methods): `AnalyzeScaffolds_SplitsContigsAndGapsWithExactSums`, `EstimateCompletenessFromKmers_PeakErrorAndSize`, `FindTandemRepeats_PerfectDinucleotideRepeat`, `CalculateLocalQuality_ExactWindowMetrics`, `AssessCompleteness_CompleteAndMissingMarkers`, `FindRepetitiveRegions_DetectsHighCopyKmerRun`, `FindSuspiciousRegions_FlagsLowComplexityHomopolymer`

**`GenomeAssemblyAnalyzer_MutationKillers4_Tests`** (`Unit/Chromosome/GenomeAssemblyAnalyzer_MutationKillers4_Tests.cs`, 6 test methods): `CompareAssemblies_PartialOverlap_ExactFractions`, `AssessCompleteness_PartialCoverage_IsFragmented`, `ExtractContigs_LengthBoundaryIsInclusive`, `EstimateCompletenessFromKmers_AllSingletons_AndExpectedCoverage`, `FindTandemRepeats_SingleSubstitution_ExactTrfPurity`, `FindSuspiciousRegions_PolyA_ExactDustScore`

## R1-WP22 addendum (2026-12-04): translated protein marker search (A11-2)

`GenomeAssemblyAnalyzer_ProteinCompleteness_Tests` (Unit/Chromosome): `ProteinAligner_SixFrameBestScore_MatchesBiopythonAndTblastn_OnAllOracleCases` (120), `FindProteinMarkerHits_BestHit_MatchesTblastnScoreCoordinatesAndEValue` (120), `FindProteinMarkerHits_PlantedForwardCopy_IsExactAndFullLength`, `_PlantedReverseCopy_ReportsMinusStrandForwardCoordinates`, `_NoSimilarity_GivesNoHit`, `_MaxEValue_DiscardsWeakHits`, `_OneHitSeeding_FindsAtLeastTheTwoHitResult`, `AssessProteinCompleteness_ClassifiesSingleDuplicatedFragmentedMissing`, `_NoMarkers_IsAllZero`, `ProteinSearch_InvalidInputs_Throw`, `ProteinAligner_KnownValues`, `BlastStatistics_Blosum62_GapElevenOne_IsNcbiRow`. Fuzz `AssemblyProteinCompletenessFuzzTests`: `FindProteinMarkerHits_PlantedExactCopies_AreFoundWithExactGeometry` (40 random markers, both strands), `AssessProteinCompleteness_PlantedCopies_HaveTheirConstructedBuscoClass` (15 random assemblies). MCP `ProteinCompletenessToolsTests` (Chromosome): `FindProteinMarkerHits_Binding_ForwardHitGeometry`, `_Schema_Validates`, `AssessProteinCompleteness_Binding_ClassifiesSingleAndMissing`, `_Schema_Validates`; tool-registration list gained `assess_protein_completeness`, `find_protein_marker_hits`.

## R1-WP23 addendum (2026-12-04): GenomeScope 2.0 model fit (A11-4) and spliced protein alignment (A11-3b)

`GenomeAssemblyAnalyzer_GenomeScope_Tests` (Unit/Chromosome): `Fit_MatchesPythonOracle` (6 oracle cases: diploid low/high heterozygosity, diploid repeats, haploid, triploid, tetraploid; kmercov 2e-4, d, bias, length, genome size 1e-3, repeat/unique length, error rate, heterozygosity 2e-4 abs, per-rate), `Fit_RecoversPlantedParameters` (6), `Fit_ExplicitInitialCoverage_AndMaxCoverage_GiveTheSameDiploidOptimum`, `Fit_NoSignal_ReturnsNullOrFiniteEstimate`, `Fit_InvalidArguments_Throw`, `Fit_IsDeterministic`. MCP `GenomeScopeToolsTests`: `FitGenomeScopeModel_Binding_MatchesPythonOracle`, `FitGenomeScopeModel_InvalidArguments_Throw`.

`GenomeAssemblyAnalyzer_SplicedProtein_Tests` (Unit/Chromosome): `AlignProteinToWindow_EqualsPythonOracle` (24 planted genes: score, exons, intron signals, identities, frameshifts), `FindSplicedProteinHits_RecoversPlantedGeneOnBothStrands` (24), `AssessSplicedProteinCompleteness_ClassifiesSplicedGenesComplete_WhereTblastnStyleFragments`, `AssessSplicedProteinCompleteness_TwoGeneCopiesAreDuplicated_AndAbsentGeneIsMissing`, `InvalidArguments_Throw`. MCP `SplicedProteinToolsTests`: `FindSplicedProteinHits_Binding_TwoExonsOneGtAgIntron`, `AssessSplicedProteinCompleteness_Binding_ClassifiesComplete`, `SplicedTools_InvalidArguments_Throw`. MCP registration list: `fit_genomescope_model`, `find_spliced_protein_hits`, `assess_spliced_protein_completeness`.


## R1-WP22b addendum (2026-12-04): profile-HMM (BUSCO-style) completeness (A11-1)

`GenomeAssemblyAnalyzer_ProfileCompleteness_Tests` (Unit/Chromosome): `FindDomainHits_OaOracle_HmmAliCoordinatesAndStatePathMatch` (16 planted SH3 domains vs the independent OA oracle: hmm from/to, ali from/to, M/I/D path), `FindDomainHits_Invariants_AlignmentInsideEnvelopeAndProfile`, `SearchSequence_PlantedDomain_ScoreAtLeastDomainScoreAndEmptyForNoDomain`, `FindOrfSegments_SplitsAtStops_CoordinatesTranslateToSegment`, `SumHmmLen_BuscoExamples`, `ParseCutoffs_Odb10Columns_SigmaZeroBecomesOne`, `ClassifyProfileDomainRows_BuscoOracleScenarios_MatchTranscription` (60 random scenarios vs the hmmer.py transcription), `ClassifyProfileDomainRows_ScoreBelowCutoff_IsMissing_AndZetaBoundaries`, `AssessProfileCompleteness_PlantedGenomes_ClassifyAsPlanted` (12 genomes, both strands: Single / Duplicated / Fragmented / Missing), `_TextOverload_MatchesParsedOverload`, `_Validation`. Fuzz `ProfileCompletenessFuzzTests`: `FindOrfSegments_RandomDna_CoordinatesAlwaysTranslateToSegment`, `AssessProfileCompleteness_RandomAssemblies_CountsConsistent`. MCP: registration list gained `assess_profile_completeness`. Data: `TestData/Profile/*.jsonl.gz`.


## R2-WP2 addendum (2026-12-04)

Duplication sweep F270-F274: new tests are listed in the R2-WP2 addendum of `ASSEMBLY-DBG-001.md`; existing expectations unchanged.


## R2-WP5 tests (2026-12-04)

A19-17 `GenomeAssemblyAnalyzer_GeneticCode_Tests` (Unit/Chromosome; 96 oracle cases of `protein_gencode_oracle.jsonl.gz`): `FindProteinMarkerHits_BestHit_MatchesTblastnDbGencodeAndBiopython_PerTable` (48; tables 1, 2, 4, 11), `AssessProteinCompleteness_PlantedGene_CompleteUnderItsTable`, `FindOrfSegments_MatchBiopythonCodonTable_PerTable` (24), `FindSplicedProteinHits_PlantedTwoExonGene_FoundWithItsTable_ScoresLowerUnderStandard` (24), `Table4_TgaIsTryptophan_OrfNotSplit`, `Table2_AgaAggAreStops_AtaIsMethionine_TgaIsTryptophan`, `Table11_SameAminoAcidsAsStandard_SearchIdentical`, `AlignProteinToWindow_Table4_TgaCodonAlignsAsTryptophan_StopPenaltyOnlyUnderStandard`, `DefaultGeneticCode_IsStandard_ForEverySearch`. MCP `GeneticCodeToolsTests` (Chromosome).
A19-18 `GenomeAssemblyAnalyzer_QuastAmbiguity_Tests`: `DefaultUsage_IsOne_AsQuast`, `TopAlignments_One_UsesFirstOnly`, `TopAlignments_None_SkipsContig_NotCountedUnaligned`, `TopAlignments_All_CountsEveryCopy_ExtraBasesRaiseDuplicationRatio`, `BestSets_None_SkipsAndSubtractsAlignedBases`, `BestSets_One_And_All_DifferInReferenceCoverage`, `NonAmbiguousContig_IsIndependentOfUsage`, `SpeedUp_AboveHundredAlignments_SkipsAmbiguityCheck_UnlessAll`, `AmbiguityScore_BelowOne_WidensTopAlignments`, `OracleCases_MatchQuastPort_AllUsages_AndSpeedUp` (108). Fuzz `AssemblyQuastAmbiguityFuzzTests.RandomAlignments_UsageRelationsHold` (800). MCP `EvaluateAssemblyReference` ambiguity tests.

## R2-WP6 tests (2026-12-04)

A19-24 `BlastStatistics_EdnaFull_ExactValues_R2WP6_Tests` (Unit/Alignment; generated by `tools/review/oracles/B10/gen_wp6_exact_tests.py`): `GetBlosum62SpougeParameters_AllTableRows_MatchBlastStatC` (11 `blosum62_values` rows, a/b/alpha_v/beta_v/sigma/tau at 1e-12 relative), `SpougeEValue_MatchesBlastSpougeStoE_At1e12Relative` (15 cases over all gap systems, db scaling and no-db), `EdnaFullScore_AllCells_MatchEmbossDataFile` (16 x 16 cells, both cases), `EdnaFullScore_SymbolOutsideMatrix_IsMinimum`.
A19-26 MCP `analyze_reference_alignments`: `AnalyzeReferenceAlignments_Relocation_MatchesLibrary`, `AnalyzeReferenceAlignments_InvalidArguments_SurfaceLibraryExceptions` (Mcp.Chromosome.Tests).
A19-25 MCP wrappers of `assess_completeness`, `compare_assemblies`, `find_syntenic_blocks_assemblies`, `nucmer_align_assemblies`, `evaluate_assembly_reference` delegate argument validation to the library; the existing MCP tests now expect `ArgumentNullException` / `ArgumentOutOfRangeException` (subclasses of the former `ArgumentException`).

## R2-WP7 addendum (2026-12-04): GenomeScope topologies >= 1 (A19-19, F323)

`FitGenomeScopeModel(…, topology)` (0 default, 1..max of the ploidy, -1 = all), `GenomeScopeEstimate.Topology`, `GenomeScopeMixtureCoefficients`; MCP `fit_genomescope_model.topology`. Evidence: R2-WP7 addendum.
Tests (`Unit/Chromosome/GenomeAssemblyAnalyzer_GenomeScopeTopology_Tests`): `Fit_Topology_MatchesPythonOracle` (8 cases), `Fit_Topology_RecoversPlantedParameters` (8), `Fit_InvalidTopology_Throws`, `Alphas_AllPloidyTopologyPairs_ConserveKmerMass` (31 pairs x 20 random inputs x full/unique); fuzz (`Fuzzing/AssemblyGenomeScopeTopologyFuzzTests`): `MixtureCoefficients_RandomRatesAndTopologies_AreFiniteNonNegativeAndConserveMass` (600), `MixtureCoefficients_InvalidArguments_Throw`; MCP (`Seqeron.Mcp.Chromosome.Tests.GenomeScopeToolsTests`): `FitGenomeScopeModel_Topology_DelegatesAndIsReported`.


## R2-WP8 addendum (2026-12-04): MINPACK port (A19-19 remainder, F331)

`GenomeAssemblyAnalyzer.MinpackLeastSquares`, `MinpackControl`, `MinpackFit`, `GenomeScopeOptimizer`; `FitGenomeScopeModel(…, optimizer)`; MCP `fit_genomescope_model.optimizer`. Evidence: R2-WP8 addendum.
Tests (`Unit/Chromosome/GenomeAssemblyAnalyzer_Minpack_Tests`): `MinpackLeastSquares_Unbounded_MatchesScipyLeastsq_175Cases`, `MinpackLeastSquares_BoundedClampedDriver_MatchesTranscription_187Cases`, `MinpackLeastSquares_Rosenbrock_HandComputed`, `MinpackLeastSquares_Bounds_AreAppliedByClampingNotActiveSet`, `MinpackLeastSquares_InvalidInput_Throws`, `MinpackLeastSquares_MaxIter_StopsWithInfoMinusOne`, `FitGenomeScopeModel_Minpack_MatchesNlsLmTranscription` (6 spectra), `FitGenomeScopeModel_DefaultOptimizerIsUnchanged`;
fuzz (`Fuzzing/AssemblyMinpackFuzzTests`): `MinpackLeastSquares_RandomExponentialProblems_AreDeterministicBoundedAndDescend`;
MCP (`Seqeron.Mcp.Chromosome.Tests/GenomeScopeToolsTests`, +1): `FitGenomeScopeModel_MinpackOptimizer_MatchesNlsLmTranscription`.
Existing GenomeScope tests are unchanged.

## R3-WP1 addendum (2026-12-04): shared `StatisticsHelper.NegativeBinomialLogPmf` / `NormalPDF` (A20-18, F360/F361)

The GenomeScope negative-binomial pmf (size = kcov*j/bias, prob = 1/(1+bias)) now calls `StatisticsHelper.NegativeBinomialLogPmf(k, size, prob)`; the GapEst truncation pdf and the BESST standard-normal pdf (SequenceAssembler) call `StatisticsHelper.NormalPDF`. `AnchorExtension.cs` uses `SequenceCase.ToUpperAscii` (A20-17). New tests (`Unit/Core/StatisticsHelper_NormalNegBin_Tests`): `NormalPDF_MatchesScipyNormPdf` (25 scipy values, 1e-12 relative), `NormalPDF_InvalidSd_IsNaN`, `NegativeBinomialLogPmf_MatchesScipyNbinomLogpmf` (25 scipy values, 1e-12), `NegativeBinomialLogPmf_EdgeCases_MatchScipy`, `NegativeBinomialLogPmf_SumsToOne`. All oracle-locked GenomeScope / Minpack / topology / BESST / GapEst tests pass unchanged.

## R3-WP4a addendum (2026-12-04): HSP sum statistics (A20-10, F370)

`FindProteinMarkerHits` / `AssessProteinCompleteness` gain `sumStatistics` (default true = tblastn `-sum_stats true`); `MarkerHit.LinkedHsps`. New file `GenomeAssemblyAnalyzer_ProteinSumStatistics_Tests.cs`: `SumStatisticsOn_CompleteHspSets_MatchTblastnEValuesOnEveryHsp` (150-case oracle `tblastn_sumstats_oracle.jsonl.gz`; 121 complete cases / 187 HSPs / 50 linked within 5 %), `SumStatisticsOff_EveryStrongHsp_MatchesPlainTblastnEValues`, `SumStatistics_SingleHsp_UsesTheDoubleThirdedSubjectLengthAndGapDecayDivisor`, `BlastSumStatistics_GapDecayDivisorAndSumP_MatchNcbiDefinitions`. The 120-case plain oracle tests now pass `sumStatistics: false` explicitly. Not covered: X-drop extension, composition-based statistics (see Evidence).

### R3-WP6b addendum (F400-F402): miniprot stop accounting and the MCP `sumStatistics` option

Sources opened: lh3/miniprot master `align.c` (`mp_extra_cal` n_stop, `mp_extra_stop` dist_stop, `mp_extra_gen`), `miniprot.h` (`mp_extra_t`, `mp_feat_t`), `format.c` (`mp_write_gff`: `has_stop = qe == qlen && dist_stop == 0`, `stop_codon` feature, `StopCodon=` attributes); huangnengCSU/compleasm v0.2.6 `compleasm.py` (parser reads Identity, Positive and frameshifts only: no stop-related preference between hits).

Tests: `GenomeAssemblyAnalyzer_SplicedProtein_Stop_Tests` (Unit/Chromosome): `OracleCorpus_CoversInternalStops_TerminalPresentAndAbsent_BothStrands`, `AlignProteinToWindow_StopAccounting_EqualsPythonOracle` (48 oracle genes: score, n_stop, per-exon n_stop, dist_stop, has_stop, alignment end), `FindSplicedProteinHits_StopAccounting_BothStrands` (48; terminal stop coordinates on both strands), `StopAccounting_DoesNotChangeClassification_CompleasmIgnoresStops`, `Window_TerminalStopPresent_IsReported`, `Window_NoStopAfterCds_NoTerminalStop`, `Window_DistStop_IsNucleotidesToNextInFrameStop`, `Window_StopAfterUnalignedTail_IsNotATerminalStop`, `Window_InternalInFrameStop_IsCountedInMatchColumn`, `Window_InsertedStopCodon_IsCountedAsDeletedCodon`, `Window_AmbiguousCodon_IsNotAStop`, `Window_GeneticCode4_TgaIsTryptophan_NotAStop`, `Window_NoAlignment_HasNoStopFields`; Fuzzing `AssemblySplicedStopAccountingFuzzTests` (2). MCP (`Seqeron.Mcp.Chromosome.Tests/SplicedStopAndSumStatisticsToolsTests`): `FindSplicedProteinHits_Binding_TerminalStopPresent`, `..._NoTerminalStop_WhenSenseCodonFollows`, `..._InternalStopIsCounted_OnMinusStrand`, `AlignProteinToWindow_Binding_StopFields`, `FindProteinMarkerHits_SumStatisticsOption_IsForwarded_FalseGivesPlainSpougeEValue`, `AssessProteinCompleteness_SumStatisticsOption_IsForwarded` (cut-off between the two statistics: default Complete, `sumStatistics:false` Missing).

## R3-WP6a addendum (2026-12-04): BLAST X-drop extension (F390)

`ProteinExtension` option (`Exhaustive` default, `BlastXDrop`) on `FindProteinMarkerHits` / `AssessProteinCompleteness`; `BlastProteinExtension` (Alignment). New file `GenomeAssemblyAnalyzer_ProteinXDrop_Tests` (Unit/Chromosome): `SumStatisticsOn_StrongHsps_AreIdenticalToTblastn_AndHspListsMostlyIdentical` (2 corpora: strong HSPs 236/236 and 210/210 with coordinates + E-value, no extra strong HSP, identical lists >= 125/150 and >= 100/130), `SumStatisticsOff_StrongHsps_AreIdenticalToPlainTblastn` (2), `BlastXDrop_ReproducesCasesWhereExhaustiveSmithWatermanDiffersFromTblastn` (132 vs 12 identical lists), `Parameters_AreTheNcbiDerivedXDropsAndGapTrigger` (16/38/64, gap trigger 41), `SpougeEtoS_ReturnsTheLargestScoreWhoseEValueExceedsTheTarget`, `ExactCopy_IsOneHspWithTheSelfScore`, `ExhaustiveStaysTheDefaultExtensionMode` (superseded by F462: default is BlastXDrop), `AssessProteinCompleteness_AcceptsTheXDropMode`; Fuzzing `AssemblyProteinCompletenessFuzzTests.FindProteinMarkerHits_BlastXDrop_PlantedCopies_AreFoundWithExactGeometry_AndHitsAreWellFormed`. Not covered: composition-based statistics (not started), MCP `extension` option.


## R3-WP7 addendum (2026-12-04): preliminary E-value reap, MCP `extension`, composition-biased corpus (F410-F412)

- F410: `GenomeAssemblyAnalyzer.PreliminaryReap` (the `s_Blast_HSPListReapByPrelimEvalue` stage before the traceback). Tests: `GenomeAssemblyAnalyzer_ProteinXDrop_Tests.PreliminaryEValueReap_RemovesWeakHspsTblastnDrops_AndKeepsEveryOtherListMember` (identical lists >= 134/150 and >= 113/130), `SumStatisticsOn_StrongHsps_AreIdenticalToTblastn_AndHspListsMostlyIdentical` (thresholds raised to 130 / 108), fuzz `AssemblyProteinCompletenessFuzzTests.FindProteinMarkerHits_BlastXDrop_PlantedExactCopies_HaveExactGeometry_AndEveryHitPassesThePreliminaryEValueCutoff`.
- F411: MCP `extension` ("exhaustive" | "blastXDrop", case-insensitive, unknown = ArgumentException) on `find_protein_marker_hits` and `assess_protein_completeness`. Tests (Mcp.Chromosome.Tests `SplicedStopAndSumStatisticsToolsTests`): `FindProteinMarkerHits_ExtensionOption_IsForwarded_AndValidated`, `AssessProteinCompleteness_ExtensionOption_IsForwarded`.
- F412: reference corpus for `-comp_based_stats` 0-3 (`tblastn_cbs_oracle.jsonl.gz`, 110 biased cases): `CompositionBiasedCorpus_RecordsTblastnCompBasedStatisticsModes_ThatChangeEveryHspList`.
- Default `extension` stays `Exhaustive` (identical lists 89.3 % / 86.9 % < 95 %) (superseded by F462: default is BlastXDrop); composition-based statistics are not implemented (CBS not ported; still open, R3-WP12; see the Evidence addendum). **[superseded by later entries: composition-based statistics landed in R3-WP12 (F470-F477, `CompositionBasedStatistics`, `-comp_based_stats` 0-3); see the R3-WP12 addendum]**

## R3-WP8 addendum (2026-12-05): tblastn X-drop pipeline - seeding, ungapped lambda, cut-off (F430-F434)

- F430: lookup table: exact query words below T and neighbouring words over the full subject alphabet (stops, X). Tests (`GenomeAssemblyAnalyzer_ProteinXDrop_Seeding_Tests`): `ExactQueryWords_BelowThreshold_AreInTheLookupTable_AsInTblastn` (5 tblastn HSPs, sum on and off, E within 5 %), `ExactQueryWords_BelowThreshold_SeedTheExhaustiveSearchToo`, `StopCodonsInTheSubject_AreNeighbouringWords_AsInTblastn`; fuzz `AssemblyProteinCompletenessFuzzTests.FindProteinMarkerHits_BlastXDrop_PlantedCopiesOfLowSelfScoreMarkers_AreFoundThroughTheExactWordRule`.
- F431: hit cut-off = `BLAST_SpougeEtoS` + 1: `HitCutoff_IsTheSmallestSignificantScore_OneAboveTheLargestNonSignificantOne`.
- F432/F433: `BlastUngappedKarlin` (query-specific lambda/K/H): `UngappedKarlinBlock_OfTheRobinsonComposition_IsTheStandardBlosum62Block`, `UngappedKarlinBlock_OfABiasedQuery_MatchesTheIndependentNumpyScipyComputation` (3 queries; X-drop 19/15/17 and gap trigger 48/40/43), `ParametersWithoutAnUngappedBlock_KeepTheStandardValues`; fuzz `BlastUngappedKarlin_RandomQueries_SatisfyTheLambdaEquation_AndTheDefinitionsOfHAndK`. Oracle `tools/review/oracles/B10/ungapped_karlin_oracle.py`.
- F434: corpus thresholds raised to the measured agreement: `GenomeAssemblyAnalyzer_ProteinXDrop_Tests` identical lists >= 143/150 and >= 123/130 (was 130/108, 134/113); new `CompositionBiasedCorpus_Mode0_HspListsAreMostlyIdenticalToTblastn_AndStrongHspsAreFound` (>= 83/110 identical, >= 209 strong).
- The default `extension` stays `Exhaustive` (biased corpus 77 % < 95 %) (superseded by F462: default is BlastXDrop); composition-based statistics not implemented (CBS not ported; still open, R3-WP12; Evidence R3-WP8). **[superseded by later entries: composition-based statistics landed in R3-WP12 (F470-F477, `CompositionBasedStatistics`, `-comp_based_stats` 0-3); see the R3-WP12 addendum]**

## R3-WP11 addendum (2026-12-05): tblastn cut-off and HSP-tree defects, default `BlastXDrop` (F460-F462)

- F460: `BlastProteinExtension.ComputeParameters` cut-off = `BLAST_SpougeEtoS(e, m, n = 3, db)` (no offset), sum-statistics cut-off 1. Tests (new file `GenomeAssemblyAnalyzer_ProteinXDrop_Cutoff_Tests`): `WeakHspAppearsAtTheEValueOfTheScoreAbove_SpougeWithSubjectLength3` (13 measured tblastn thresholds, 0.3 %), `UngappedAndGappedCutoff_AreTheLargestNonSignificantScoreAtSubjectLength3` (cut-off 17 at -evalue 15, 16 at 16), `SumStatisticsCutoff_IsTheBlastCutoffsOfSearchSpace9_ThatIsOne`.
- F461: `BlastProteinExtension.HspTree` (endpoint semantics of `BlastIntervalTreeAddHSP`). Tests: `CompositionBiasedCases_FixedByTheTreeEndpointRuleAndThePurgeTieBreak_AreIdenticalToTblastn` (21 cases of `tblastn_cbs_oracle.jsonl.gz`, sum on and off), fuzz `AssemblyProteinXDropFuzzTests.TandemRepeatMarkers_PlantedCopy_IsFoundWithIdentityOne_OnEitherStrand`.
- F463: `Blast_HSPListPurgeHSPsWithCommonEndpoints` tie-break (longer end first). Tests: `CompositionBiasedCases_FixedByTheTreeEndpointRuleAndThePurgeTieBreak_AreIdenticalToTblastn` (cases 28, 53, 72, 79 among 21).
- F462: default `extension` = `BlastXDrop` (library + MCP). Tests: `BlastXDrop_ReproducesTheFullTblastnHspLists` (6 cases: 150/150 and 150/150, 130/130 and 130/130, 109/110 and 109/110 identical full lists, >= 95 %), `GenomeAssemblyAnalyzer_ProteinXDrop_Tests.BlastXDropIsTheDefaultExtensionMode_ExhaustiveStaysExplicit` (replaces `ExhaustiveStaysTheDefaultExtensionMode`), MCP `SplicedStopAndSumStatisticsToolsTests.FindProteinMarkerHits_ExtensionOption_IsForwarded_AndValidated` (default = blastXDrop, "exhaustive" explicit), `AssessProteinCompleteness_DefaultXDropEngine_ReapsPreliminaryEValuesLikeTblastn` (tblastn: planted exact copy reported at -evalue 1e-66, not at 5e-68 although its final E is 2.27e-68; the option test `AssessProteinCompleteness_SumStatisticsOption_IsForwarded` now pins `extension: exhaustive`), fuzz `AssemblyProteinXDropFuzzTests.BiasedMarkers_PlantedExactCopy_IsTheBestHit_AndAllHitsAreWellFormed`. The 120-case plain oracle tests, genetic-code, sum-statistics and fuzz tests that exercised the exhaustive engine now pass `extension: Exhaustive`.
- F464: `WeakHsp_AppearsAtTheTblastnEValueThreshold_NotAtTheFixedDefault` (4): the X-drop engine runs at the requested E-value (cut-off scores and reaps follow `-evalue`; sumstats corpus identical to tblastn at 0.001, 1, 10 and 100).
- New corpus key `cbs0_nosum` in `tblastn_cbs_oracle.jsonl.gz` (tblastn `-comp_based_stats 0 -sum_stats false`).
- Not covered: composition-based statistics (`-comp_based_stats 2` default of tblastn) - not ported, no option. **[superseded by later entries: composition-based statistics landed in R3-WP12 (F470-F477, `CompositionBasedStatistics`, `-comp_based_stats` 0-3); see the R3-WP12 addendum]**

## R3-WP12 addendum (2026-12-05): tblastn composition-based statistics (F470-F477)

New test file `GenomeAssemblyAnalyzer_ProteinComposition_Tests` (Genomics.Tests/Unit/Chromosome), `AssemblyProteinCompositionFuzzTests` (Fuzzing), `CompositionBasedStatisticsToolsTests` (Mcp.Chromosome.Tests).

| Test | Locks |
|---|---|
| `AdjustedMatrix_Equals_IndependentNumpyScipyOracle_On48Pairs` | S1-S3: rule, lambda ratio, all 28 x 28 matrix cells vs `cbs_matrix_oracle.jsonl.gz` (numpy/scipy) |
| `TargetFrequencies_HaveTheRequestedMarginals_AndRelativeEntropy` | `Blast_OptimizeTargetFrequencies` (Newton/Cholesky) solution properties, 10 random marginals |
| `ReadComposition_CountsStandardResidues_AndFoldsSelenocysteineIntoCysteine`, `CompositionRange_ShrinksTowardsTheAlignment_WhenAStopIsFarAway` | `Blast_ReadAaComposition`, `Blast_GetCompositionRange` |
| `Rule_Conditional_DependsOnDistanceLengthRatioAndAngle_AndPairHighFrequency` | `Blast_ChooseMatrixAdjustRule` per mode |
| `Seg_Window10_Locut18_Hicut21_Equals_BlastSegmasker_On150Proteins`, `Seg_MasksARunWithX_AndLeavesAComplexSequenceAlone` | SEG vs segmasker 2.12.0 |
| `EveryMode_ReproducesTheTblastnHspLists_Scores_AndEValues` (6 cases) | modes 1/2/3 x biased 110 / unbiased 160: identical lists, scores, E-values within 5 % |
| `ModeNone_StillReproducesTheModeZeroLists_OnTheBiasedCorpus` | mode 0 unchanged (>= 108/110) |
| `CompositionBasedStatistics_ChangesTheHspList_OnABiasedCase`, `AssessProteinCompleteness_AcceptsTheOption_AndForwardsIt`, `CompositionBasedStatistics_RequiresTheBlastPipeline` | option wiring |
| `DefaultMode_IsTheTblastnDefault2_WithBlastXDrop_AndNoneWithTheExhaustiveEngine` | default flip (F476) |
| `PreliminaryStage_UsesFiveTimesTheEValue_UnderModes2And3` | `cbs_stretch` (F473) |
| Fuzz: `AdjustedMatrix_ExistsForRandomPairs_AndKeepsItsInvariants`, `Seg_OnlyMasksWithX_IsIdempotent_AndDoesNotTouchUnmaskedResidues`, `BiasedPlantedMarkers_UnderEveryMode_AreDeterministic_AndHitsAreWellFormed` | invariants |
| MCP: `FindProteinMarkerHits_CompositionBasedStatisticsOption_IsForwarded_AndValidated`, `AssessProteinCompleteness_CompositionBasedStatisticsOption_IsForwarded` | `compositionBasedStatistics` none/mode1-3/0-3, default = mode2, invalid rejected |

Default flip: the tests that locked `-comp_based_stats 0` behaviour (`GenomeAssemblyAnalyzer_ProteinXDrop_Tests`, `_Cutoff_Tests`, `_Seeding_Tests`) now pass `compositionBasedStatistics: None` explicitly.


## R4-WP3 / R4-WP12 addendum (F492-F494)
`SequenceAssembler_NonAsciiFold_R4WP3_Tests`: `BlastProteinExtension_Codes_LongS_IsUnknown`, `BlastUngappedKarlin_Compute_LongSIsNotCounted`, `BlastComposition_FromLabel_LongS_IsX`, `EmbossMatrix_Parse_LongS_IsNotS`, `Plan7_ResidueLookup_LongS_IsNotS`, `Gcd_MatchesDefinition` (6 cases). MCP Alignment (`AssemblyR4Wp3ToolsTests`): `ProteinLocalAlign_Binding_SelfAlignmentOfW`, `BlastEvalue_Binding_ParametersBitScoreAndEValue`, `BlastEvalue_Binding_SpougeAndValidation`, `BlastKarlinPToE_Binding_MinusLogOneMinusP`. MCP Chromosome (`AssemblyR4Wp3ToolsTests`): `ParseBuscoScoreCutoffs_Binding_ParsesPairsSkipsBlankLines`, `ParseBuscoLengthCutoffs_Binding_ColumnsAndZeroSigma`.

## R4-WP11a addendum (2026-12-05): GenomeScope `--transform_exp` (A21-41, F552)

`GenomeAssemblyAnalyzer_GenomeScopeTransform_Tests` (oracle `genomescope_fit_oracle.py ... transform`, 8 spectra, t = 0, 2, 3, 4): `Corpus_HasEightSpectra_WithVariedExponents`, `Fit_TransformExp_MatchesPythonOracle` x 8, `Fit_TransformExp_RecoversPlantedParameters` x 8, `TransformExp_One_IsTheDefault`, `TransformExp_OutOfRange_Throws`, `TransformExp_ChangesTheDeviance_ButNotTheTotals`. MCP: `FitGenomeScope_TransformExp_IsForwarded_AndValidated`.


## R4-WP10 tests (2026-12-05): miniprot chaining (F575)

`GenomeAssemblyAnalyzer_MiniprotChain_R4WP10_Tests`: `ChainMiniprotAnchors_MatchesOracle_OnAllCases` (140 simulated anchor sets, oracle `miniprot_chain_oracle.py` = independent transcription of `chain.c`; chain scores, counts and anchors), `ChainMiniprotAnchors_ColinearAnchors_FormOneChain_AndValidatesInput`.

## R4-WP11b addendum (A21-37, F590, F591): HMMER filter cascade, BUSCO odb12 / odb12.2 rules
- `Plan7ProfileHmm_HmmerFilters_Tests`: `Scores_MatchNumpyOracle_150Cases` (MSV, local Viterbi, Forward, filter-HMM nats), `Cascade_MatchesNumpyOracle_StageAndPValues` (stage, pass flag, P-values; all five outcomes exercised), `SearchSequence_WithFilters_ReturnsNullWhenAFilterFails_AndSameHitOtherwise`, `Defaults_AreHmmsearchDefaults_AndMaxDisablesEverything`, `EmptySequence_PassesAndScoresNegativeInfinity`, `ViterbiNeverExceedsForward_MsvNeverExceedsViterbiPlusGapless` (Viterbi <= Forward). Oracle `plan7_filters_oracle.py`.
- `GenomeAssemblyAnalyzer_ProfileCompletenessOdb12_Tests`: `ClassifyProfileDomainRows_Odb12Rules_MatchTranscription_180Scenarios` (oracle `busco_odb12_oracle.py`), `Odb12_Legacy_CompleteIffMatchedLengthAtLeast80PercentOfProfile_NoVeryLarge`, `Odb12_2_UsesTargetLength_WithMarginMinAndUpperBound`, `ParseBuscoLengthCutoffsOdb12_2_MedianAndScaledMad_NoZeroReplacement`, `AssessProfileCompleteness_TextOverload_Odb12Versions`, `AssessProfileCompleteness_Filters_MaxIsASupersetOfDefaultCascade`.
- Fuzz: `AssemblyR4Wp11bFuzzTests.HmmerFilters_RandomProteins_ScoresFiniteOrderedAndCascadeMonotone`, `BuscoDatasetVersions_RandomRows_CountsAlwaysPartitionTheProfiles`.
- MCP: `assess_profile_completeness` (`datasetVersion`, `hmmerFilters`, `f1`, `f2`, `f3`, `biasFilter`), `classify_profile_domain_rows` and `parse_busco_length_cutoffs` (`datasetVersion`).
Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R4-WP11b).

## R4-WP10b tests (2026-12-05): miniprot search layer (F620-F623)

`GenomeAssemblyAnalyzer_MiniprotIndex_R4WP10b_Tests`: `MapMiniprotProtein_MatchesOracle_AllStages` (150 cases of `miniprot_index_oracle.py`: block offsets, strand sketches, `n_kb`, query sketch, `max_occ`, anchors, pre-chain, chains, regions, extensions, refined anchors, windows), `HitSelection_MatchesOracle_SortParentSecondaryMultiExon` (120 sets), `SketchMiniprotProtein_HandComputedHashAndSampling` (hash 0x93E by hand, X / `*` reset the k-mer, `-M` sampling subset, k range), `SketchMiniprotNucleotides_OnlyCleanOrfsAreIndexed`, `BuildMiniprotIndex_CountsBlocksOfBothStrands_AndLocatesThem`, `MapMiniprotProtein_RecoversAPlantedSplicedGene_AndWindowsCoverIt`, `FindSplicedProteinHits_MiniprotSearch_FindsThePlantedGene_OnBothStrands` (exons, GT-AG, mirrored on the minus strand), `FindSplicedProteinHits_MiniprotSearch_OutputFiltersKeepOnlyNearBestLoci`. Fuzz: `AssemblyMiniprotIndexFuzzTests` (3). MCP: `MiniprotSearchToolsTests` (`map_miniprot_protein`, `find_spliced_protein_hits` search = miniprot, validation); `ToolRegistrationContractTests` lists `map_miniprot_protein`.
Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R4-WP10b).

**R4-WP13 (F640) tests.** `GenomeAssemblyAnalyzer_ProteinXDrop_Cutoff_Tests`: `CutoffSubjectLength_IsBlastSeqSrcMinLengthOverCodonLength`, `BiasedCase41_WeakHspSharingItsEndWithAnotherStrandsHsp_IsPurgedLikeTblastn` (also at -evalue 1000), `BlastXDrop_ReproducesTheFullTblastnHspLists` now 110/110 for the biased corpus (sum on / off) and 140/140 for `tblastn_endpoint_oracle.jsonl.gz`; `ModeNone_StillReproducesTheModeZeroLists_OnTheBiasedCorpus` = 110.
Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R4-WP13 addendum).

## R4-WP14 tests (2026-12-05): miniprot `mp_align` kernel (F650-F653)

`GenomeAssemblyAnalyzer_MiniprotAlign_R4WP14_Tests`: `NsGlobalGs16b_MatchesOracle_OnAllCases` (140 cases of `miniprot_align_oracle.py gen kernel`: global with CIGAR, 5' / 3' X-drop extension, `ss[]` tracks; score, `nt_len`, `aa_len`, CIGAR), `MiniprotAlignRegion_MatchesOracle_OnAllCases` (140 `mp_align` cases: coordinates, `dp_score`, `dp_max`, `n_iden`, `n_plus`, `n_fs`, `n_stop`, `blen`, `dist_stop`, `dist_start`, exon features, intron coordinates, CIGAR; forward / reverse strand, `--spsc`), `NsFixTinyUV_ConvertsShortPhaseIntronsToFrameshiftMatches` (hand: `3828M1V2U40V5N` -> `3828M1G2G40V5N`), `MiniprotFilterSeedFlags_KeepsTightBlocksTrimmed` (hand-computed flags 1..5), `NsScoringMatrix_StopRowAndColumnScoreMinusFrameshift`, `NsGlobalGs16b_PerfectGene_GivesUngappedMatchScore`, `FindMiniprotSplicedHits_ThreeExonGene_UsesMpAlign_AndReportsDpMax` (planted 3-exon gene, phase 0 and phase 1 introns, GT-AG, exact exon coordinates, `DpMax` vs `Score`, `--spsc` keeps the structure), `MiniprotMapOptions_InvalidKernelOptions_AreRejected`. Fuzz: `AssemblyMiniprotAlignFuzzTests` (`NsGlobalGs16b_RandomInputs_KeepTheirInvariants`, `MiniprotAlignRegion_RandomGenes_KeepCoordinatesAndCigarConsistent`). Existing: `GenomeAssemblyAnalyzer_MiniprotIndex_R4WP10b_Tests` (end-to-end planted gene on both strands) unchanged and green. MCP: `find_spliced_protein_hits` options (`miniprotGapOpen`, `miniprotGapExtend`, `miniprotIntronOpen`, `miniprotIntronOpenEnd`, `miniprotFrameshift`, `miniprotXDrop`, `miniprotEndBonus`, `miniprotSpliceModel`, `spliceScores`), result field `dpMax` (`MiniprotSearchToolsTests`).
Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R4-WP14).

## R7-WP3 tests (2026-12-05): miniprot `-S` / `--dbg-aflt` (F727)

`GenomeAssemblyAnalyzer_MiniprotAlign_R4WP14_Tests`: `MiniprotAlignRegion_DbgAflt_MatchesOracle_OnAllCases` (140 cases of `miniprot_align_oracle.py gen align_aflt`: whole-region DP, no seed filter; every field and exon feature), `MiniprotAlignRegion_NoSplicingValues_MatchOracle_OnAllCases` (140 cases with the `-S` kernel / window values), `MiniprotMapOptions_NoSplicing_AppliesTheValuesOfDashS` (`-S` values of `main.c`, later options win). MCP: `find_spliced_protein_hits` options `miniprotNoSplicing` and `miniprotDebugAlignFilterOff` (registered in the tool signature; delegated to the two options).


## R10-WP5 tests (2026-12-15): BUSCO genome mode, default eukaryote (Miniprot) pipeline (F840-F859)

`GenomeAssemblyAnalyzer_BuscoGenome_R10WP5_Tests`: `ClassifyBuscoGenomeRows_MatchesBuscoTranscription_OnAllCases` (200 cases of `busco_genome_oracle.py classify`: calls, gene ids, best scores, counts, stop percentage, average identity; odb10 / odb12 / odb12.2; exon-overlap resolution and trimming), `BuildMiniprotOutputRecord_PafStaAndCds_MatchTranscription_OnAllCases` (129 cases of `busco_genome_oracle.py format`: PAF 0-based coordinates, `##STA` translation, CDS lines incl. the stop codon), `MiniprotMaxIntronFromGenomeSize_FollowsMpMapoptSetMaxIntron` (4 hand-computed sizes: 10000 / 36001 / 113842 / 300000), `BuscoMiniprotGenesFromRecords_DropsHitsOverlappingBetterHitOfTheGroupByMoreThan80Percent`, `BuscoMiniprotGenesFromRecords_StopCodonSource_Column17IsDistStart_NotTheInFrameStopCount`, `BuscoMiniprotGenesFromRecords_ProteinIsUppercasedAndTruncatedToU10000`, `Plan7_NonresidueStar_CannotBeCrossedByADomain_AndCountsInTheLength`, `AssessBuscoGenomeCompleteness_PlantedSplicedGene_IsSingleCompleteOnBothStrands` (2-exon gene with a GT..AG intron planted on the + and - strand), `AssessBuscoGenomeCompleteness_TwoLoci_AreDuplicated_AndAbsentGeneIsMissing`, `AssessBuscoGenomeCompleteness_NoProfiles_IsEmpty_AndDuplicateProfileIdsThrow`, `PredictBuscoMiniprotGenes_UsesOneIndexForAllProteins_AndBuscoIdIsThePrefixBeforeUnderscore`.
Fuzz: `BuscoGenomeFuzzTests.AssessBuscoGenomeCompleteness_RandomGenomesAndProteins_CountsPartitionTheProfiles_GeneIdsConsistent`, `ClassifyBuscoGenomeRows_RandomRowsAndGenes_NeverThrowAndPartition`.
MCP: `BuscoGenomeToolsTests` (`assess_busco_genome_completeness` binding and argument errors).
Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R10-WP5).

### R10-WP2 (A22-3a): GenomeScope default optimiser = Minpack (F810, F811)
`GenomeAssemblyAnalyzer_Minpack_Tests`: `FitGenomeScopeModel_DefaultOptimizer_IsMinpack_AsGenomeScopeRunsNlsLM` (default == explicit Minpack on the 6 spectra, bit-identical), `FitGenomeScopeModel_BoundedLevenbergMarquardt_IsStillAvailable_AndAgreesWithNlsLmToTheOptimiserTolerance` (explicit old optimiser, kmercov 1e-3 / genome size 5e-3 / het 1e-3, not the same code path), `MinpackLeastSquares_MatchesRealRNlsLm_BoundedFreeAndMaxIterStops_24Problems` (real R `nls.lm`, `TestData/Assembly/minpack_nlslm_R_oracle.jsonl.gz`: parameters 1e-6, deviance, info code; 8 active-bound, 8 maxiter-stop rows), `FitGenomeScopeModel_LowCoverageSpectra_DefaultFollowsNlsLm_WhereTheScipyBoundedFitDiffers` (4 low-coverage spectra, `genomescope_optimizer_diff_oracle.jsonl.gz`; 5 more are open, F813). The former `FitGenomeScopeModel_DefaultOptimizerIsUnchanged` was replaced by the first two. MCP: `GenomeScopeToolsTests.FitGenomeScopeModel_DefaultOptimizer_IsMinpackLikeNlsLM_AndBoundedLmRemainsSelectable`. The scipy-locked tests of `_GenomeScope_`, `_GenomeScopeTopology_`, `_GenomeScopeTransform_` run unchanged on the new default. Evidence: `ASSEMBLY-COMPLETE-001-Evidence.md` (R10-WP2).

## R10-WP12 addendum (A22-10; F910-F913): direct oracles for the public BLAST helpers

| Class (Unit/Alignment, Unit/Chromosome) | Public members covered | Oracle |
|---|---|---|
| `BlastHelpers_DirectOracle_Tests` | `BlastSumStatistics.SmallGapSumE/UnevenGapSumE/LargeGapSumE/KarlinPtoE/SumP/LnFactorial`; `BlastCompositionAdjustment.GetRelativeEntropy/ApplyPseudocounts/CalcLambdaFullPrecision/MatrixEntropy/CalcLambda/IdealUngappedLambda/TargetFreqEntropy/EntropyOldFreqNewContext/TrueAaToStdTargetFreqs/Int4MatrixFromFreq/CompositionBasedStats/CompositionMatrixAdj (rules 1-4)/AdjustScores` | `blast_helpers_oracle.py` (NCBI C transcription; scipy brentq and Sinkhorn tilt for the iterative solvers), 317 rows |
| `BlastProteinExtension_DirectOracle_Tests` | `BlastProteinExtension.CompareByScore`, `PreliminaryFrame`; `BlastCompositionRedo.ReapContained` | `blast_prelim_oracle.py` (`ScoreCompareHSPs`, `s_HitlistReapContained` transcription; Biopython 1.88 local alignment) |
| `GenomeAssemblyAnalyzer_FindMiniprotSplicedHits_Direct_Tests` | public `FindMiniprotSplicedHits` (3-exon gene, both strands, multi-contig, no hit, argument validation) | planted-gene ground truth |
| `SequenceAssembler_ReadAdaptersFasta_Oracle_Tests` (ASSEMBLY-TRIM-001) | `SequenceAssembler.ReadAdaptersFasta` | real cutadapt 5.2 `read_adapters_fasta` / dnaio FastaReader, 300 generated texts |

Tests: `SumGapE_Small_Uneven_Large_EqualTheNcbiTranscription_ForEveryNum`, `SumE_ZeroWeightDivisor_ReturnsInt4Max`, `KarlinPtoE_EqualsMinusLog1pMinusP_WithTheNcbiBoundaryValues`, `SumP_AllRanges_EqualTheNcbiTranscription`, `LnFactorial_EqualsTheLukesSeries_To1e9_AndIsZeroForNonPositive`, `GetRelativeEntropy_...`, `ApplyPseudocounts_...`, `CalcLambdaFullPrecision_And_MatrixEntropy_EqualBrentqRoot`, `CalcLambda_IntegerScoreDistribution_EqualsBrentqRoot`, `IdealUngappedLambda_...`, `TargetFreqEntropy_And_EntropyOldFreqNewContext_...`, `TrueAaToStdTargetFreqs_...`, `Int4MatrixFromFreq_...`, `CompositionBasedStats_...`, `CompositionMatrixAdj_EveryRule_EqualsTheSinkhornTiltOracleMatrix`, `AdjustScores_ScaleMode_...`, `CompareByScore_SortsLikeNcbiScoreCompareHSPs`, `ReapContained_RemovesContainedSameFrameHsps_...`, `PreliminaryFrame_ScoreAndEndpoints_EqualBiopythonLocalAlignment_OnPlantedHomologs`, `ForwardStrand_ReportsTheThreePlantedExons_AndEqualsTheSplicedSearchDispatch` (3 seeds), `ReverseStrand_MirrorsTheForwardCoordinates`, `MultiContigAssembly_...`, `UnrelatedAssembly_YieldsNoHits`, `InvalidArguments_AreRejected`, `ReadAdaptersFasta_EqualsCutadaptReadAdaptersFasta_OnGeneratedTexts`, `ReadAdaptersFasta_NullText_Throws_AndEmptyTextYieldsNoRecords`.

### R10-WP2b (F813 closed, F815): model density at `bias` = 0 and real-R nlsLM starts
`GenomeAssemblyAnalyzer_Minpack_Tests`: `NegativeBinomialMuPmf_MatchesRDnbinomMu_IncludingPoissonLimitAndHugeSize` (576 points of real R 4.3.3 `dnbinom(size, mu)`, 64 with size = Inf, > 150 with size > 1e9; `genomescope_dnbinom_mu_R_oracle.jsonl.gz`), `GenomeScopeCurve_BiasAtItsLowerBound_IsThePoissonMixture_NotNaN`, `FitGenomeScopeMinpack_LowCoverageStart_ReachesRealNlsLmOptimum` (13 start vectors, real R `nlsLM` results that are reproducible under a 1e-13 start perturbation; deviance 1e-6, parameters 1e-3; `genomescope_lowcov_nlslm_R_oracle.jsonl.gz`); `FitGenomeScopeModel_LowCoverageSpectra_DefaultFollowsNlsLm_WhereTheScipyBoundedFitDiffers` (row lowcov-22 regenerated with the corrected numpy density: kmercov 12.0604). Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R10-WP2b).


## R10-WP11 tests (2026-12-15): real hmmsearch 3.4 (F901)

`Plan7ProfileHmm_HmmerRealBinary_R10WP11_Tests`: `FilterCascade_MatchesDefaultHmmsearch` (180 targets), `SequenceBitScore_FromEnvelopeNull2_MatchesHmmsearch` (>= 153 of 163 within 0.051 and better than `HmmSearchBitScore`), `DomainEnvelopes_MatchHmmsearchDomtblout` (>= 161 identical envelope sets, >= 154 domain scores); oracle `tools/review/oracles/B10/hmmer_real_oracle.py`, frozen `hmmer_real_oracle.jsonl.gz`. Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R10-WP11).
**Open (DOABLE):** the 10 sequence scores / 9 domain scores / 2 envelope sets where the real and the ported domain decomposition differ (clustering of multi-domain regions); `HmmSearchBitScore` callers.

### R10-WP18 (F982-F983)
`Plan7ProfileHmm_HmmerRealBinary_R10WP11_Tests.SearchSequence_BitScore_MatchesHmmsearch_ResidueListed` (the score the BUSCO / profile-completeness callers use, `SearchSequence`, within 0.051 bit of real hmmsearch 3.4 on 153/163 sequences; the 10 residual rows are listed in the output and in the Evidence file). Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R10-WP18).

## R13 addendum (A22-10, A22-14; F1100-F1105): direct oracles for `LinkUnevenGap`, `RedoOneMatch`, real-tblastn sum E-value table, corpus layout

| Class (Unit/Alignment, Unit) | Public members covered | Oracle |
|---|---|---|
| `BlastLinkRedo_DirectOracle_Tests` | `BlastSumStatistics.LinkUnevenGap` (150 lists, 1939 HSPs, 862 in linked sets of 2-6; E-values 1e-6, set sizes); `BlastCompositionRedo.RedoOneMatch` (120 subjects, 370 realigned HSPs, 92 subjects with > 1, 180 gapped; modes 1/2/3, rules 0 and 4; coordinates, scaled score, rule, edit script) | `link_uneven_oracle.py` (`link_hsps.c`), `redo_one_match_oracle.py` (`redo_alignment.c`, `blast_kappa.c`, `blast_gapalign.c`; matrices `cbs_matrix_oracle.py`, SEG `segmasker`) |
| `BlastGapSumE_RealTblastn_Tests` | `UnevenGapSumE`, `SmallGapSumE`, `LargeGapSumE` against linked-set E-values of the installed tblastn 2.12.0 (100 runs, gapped = uneven, `-ungapped` = small/large) | `tblastn_gapsume_real_oracle.py` (XML, 2e-5) |
| `TestData_CorpusLayout_Tests` | no `x.jsonl` beside `x.jsonl.gz` under `TestData` | file system |

Tests: `LinkUnevenGap_EqualsTheLinkHspsTranscription_OnPlantedAndRandomHspSets`, `LinkUnevenGap_SingleOrNoHsp_KeepsTheIndividualEValue`, `RedoOneMatch_EqualsTheRedoAlignmentTranscription_WindowsContainmentDistinctEndsNearIdenticalSeg`, `RedoOneMatch_NoPreliminaryHsps_ReturnsNothing`, `LinkedSetEValues_OfTheInstalledTblastn_EqualTheSumStatisticsFunctions`, `NoPlainJsonl_SitsBesideItsGzipForm_UnderTestData`.
Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R13 addendum). Algorithm page: `docs/algorithms/Assembly/Protein_Alignment_And_BLAST_Statistics.md` section 5; `ReadAdaptersFasta` comment rules: `docs/algorithms/Assembly/Quality_Trimming.md` (F911 note).

## R13 tests (2026-12-16): HMMER ensemble null2 (F1090-F1092)

`Plan7ProfileHmm_HmmerRealBinary_R10WP11_Tests`: `SearchSequence_F983Rows_ReachHmmsearch` (the ten rows: sequence score, every domain's score and bias within 0.051 bit), `MultidomainRegion_EnsembleNull2_DiffersFromEnvelopeExpectation` (f0_t36: 0.33 vs 1.3 bit); the counts `EXPECTED_OK` / `EXPECTED_SEARCH_OK` / `EXPECTED_DOM` raised from 153 / 153 / 154 to 163. Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` R13.

## R16-WP9 tests (2026-12-21): BUSCO protein mode vs real `busco -m proteins` 5.5.0 (F1385-F1389)

Oracle: `tools/review/oracles/B10/busco_proteins_real_oracle.py` (apt busco 5.5.0-2, hmmer 3.4, bacteria_odb10 subset); corpora `TestData/Profile/busco_proteins_real_profiles.jsonl.gz`, `busco_proteins_real_oracle.jsonl.gz`.

`GenomeAssemblyAnalyzer_BuscoProteinsReal_Tests`: `Busco5_ProteinMode_EqualsRealBusco_ClassesGenesAndScores_144ProfileCalls`, `Busco5_ProteinMode_SummaryCountsEqualRealFullTable`, `UnusualResidues_UAndO_ScoreAsCAndK`, `DomtblScore_RoundsToOneDecimalAsPrinted` (4 cases), `ReleaseRowHandling_SingleRow1To80_FragmentIn5_CompleteIn6`, `Busco5_RepeatedDomainRows_AreSummed`, `Busco5_OverlappingCoordinateIds_LowerScoreRemoved`, `Busco5_NonOverlappingOrOtherSequenceIds_StayDuplicated`, `Busco5_UnparsableIds_SkipOverlapFiltering`, `Busco5_IdenticalCoordinatesAndScores_RemoveBoth_StaggeredStartKeepsTheFirst`, `Busco5_RequiresOdb10AndProteinMode`, `AssessProfileProteinCompleteness_InvalidInput_Throws`.
Fuzz (`BuscoProteinsFuzzTests`): `AssessProfileProteinCompleteness_RandomProteomes_CountsConsistent_ForBothReleases`, `Busco5_RandomCoordinateIds_NeverCrash_AndKeepAtMostTheInput`.
MCP (`AssemblyToolsR3Wp4bTests`): `ClassifyProfileDomainRows_Release_SelectsTheRowHandlingOfBusco5Or6`.
Open: F1389 (X/B/Z/J expected-score degeneracies; the real-run test allows 5 bits for genes containing them).

## R16-WP18 tests (2026-12-21): real hmmsearch 3.4 without `--max` (F1530-F1534)

`Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.HmmSearch_AllConfigurations_MatchHmmsearch`: 96 runs (8 families x 12 option sets: default, -E, -T / --domT / --incT / --incdomT, --incE / --incdomE, -Z / --domZ, --cut_ga, --cut_tc, --cut_nc, --nobias, --F1/--F2/--F3 loose and tight) of `Plan7ProfileHmm.HmmSearch` against the parsed real text output: reported sequence set, domZ, score / bias / E-value, every reported domain (coordinates exact, score / bias 0.051, c-Evalue, i-Evalue, `!` / `?`); 4517 sequences, 7108 domains, 0 differences. Oracle `hmmer_default_oracle.py`; Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R16-WP18).


## R19d tests (2026-12-21): degenerate amino letters, `--nonull2`, `workaround_bug_h74` vs real hmmsearch 3.4 / busco 5.5.0 (F1389, F1630-F1639)

`Plan7ProfileHmm_HmmsearchDegenerateReal_R19d_Tests`: `HmmSearch_DegenerateLetters_AllOptionSets_MatchHmmsearch(family 0..7)` (104 real runs = 8 families x 13 option sets over targets with X/B/Z/J/U/O: default, -E/--domE, --nonull2 (x2), five inclusion-threshold sets, --cut_ga, --nobias, --max; the only allowed differences are the six weak biased sequences of `--max` (F1630, closed in R20d, F2000)), `Corpus_HoldsAtLeast100DegenerateTargetsThatHmmsearchReports` (492 reported sequences with X/B/Z/J in the default-filter run), `DegenerateScore_IsTheBackgroundWeightedMeanOfTheMembers` (U = C, O = K; X, B within the member extremes). `GenomeAssemblyAnalyzer_BuscoProteinsReal_Tests` now compares every best score exactly (the 5-bit allowance for X/B/Z/J genes was removed; 144 profile calls vs busco 5.5.0). Corpus `hmmer_degenerate_oracle.jsonl.gz`, oracle `tools/review/oracles/B10/hmmer_degenerate_oracle.py`.


## R20d tests (2026-12-21): F1630 closed (F2000-F2002)

`Plan7ProfileHmm_HmmsearchDegenerateReal_R19d_Tests.HmmSearch_DegenerateLetters_AllOptionSets_MatchHmmsearch(family 0..7)` now allows no difference at all: the regular-expression allowance for the six weak biased `--max` sequences and the "at most 9 known divergences" assertion are removed (104 real runs, 7045 reported sequences, 0 mismatches). The change under test: `Plan7ProfileHmm.AddEnvelope` produces no envelope when the stochastic-traceback ensemble of a multi-domain region holds no cluster (hmmsearch `nc = 0`). Oracle for the `workaround_bug_h74` search: `tools/review/oracles/B10/hmmer_h74_oracle.py` (not frozen: no hidden envelope was found, nothing to lock). Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R20d).


## R16-WP19 addendum (C3): MCP value test for `genomescope_mixture_coefficients`

`Seqeron.Mcp.Chromosome.Tests.McpValueTestsR22a.GenomeScopeMixtureCoefficients_MatchModelFunctionsR`: every coefficient alpha_j of predict2_1 (r = 0.01, k = 21, d = 0.1; full and `_unique`), predict3_1 (r = 0.01, 0.02) and predict4_1 (r = 0.005, 0.01, 0.02, d = 0.15) equals the transcription of GenomeScope 2.0 `model_functions.R` in `tools/review/oracles/B10/genomescope_models.py` within 1e-12 (printed by oracle `tools/review/oracles/B10/mcp_value_oracle_r22a.py` (reuses the independent oracles; sequences from a 31-bit LCG that the C# test re-implements)). The existing mass-conservation tests stay. `fit_genomescope_model` (python oracle values in `GenomeScopeToolsTests`) and `windowmasker_counts` / `convert_windowmasker_counts` (real windowmasker sha-256 in `WindowMaskerCountsToolsTests`) already assert oracle numbers.


## R22c tests (2026-12-22): the integer SSE filters (F2190-F2193)

`Plan7ProfileHmm_HmmsearchFiltersReal_R22c_Tests` (Genomics.Tests, `Unit/Chromosome`): `MsvFilterScore_EqualsTheRealEightBitFilter_OnTandemRepeats` (ten real MSV bit scores, within 0.005; the generic MSV is more than 4 bits off), `RepeatTargetsThatHmmsearchDropsAtTheViterbiStage_AreNotPassedByTheFilters` (8 sequences that the port used to report alone), `HmmSearch_RepeatCorpus_MatchesHmmsearch(family 0..7)` (the 32 real runs of `hmmer_h74_oracle`: no sequence reported by one program only, domZ equal, and no difference in any score, E-value, coordinate or flag; F2193 closed in B14 WP9). Oracle `tools/review/oracles/B10/hmmer_h74_oracle.py` (seed 2000, 8 families x 400 targets), corpus `TestData/Assembly/hmmer_h74_oracle.jsonl.gz`. `Plan7ProfileHmm_HmmerFilters_Tests` (re-based): new `FilterScores_MatchIntegerOracle_150Cases` (`MsvFilterScore` / `ViterbiFilterScore` against the independent integer transcription, corpus `TestData/Profile/plan7_filters_int_oracle.jsonl.gz`), `Cascade_MatchesNumpyOracle_StageAndPValues` and `SearchSequence_WithFilters_...` now read the integer-cascade corpus (the generic-score corpus `plan7_filters_oracle` still locks `MsvScore` / `LocalViterbiScore` / `LocalForwardScore` / `BiasFilterScore`). Unchanged and re-run: `Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests` (96 runs), `Plan7ProfileHmm_HmmsearchDegenerateReal_R19d_Tests` (104 runs), `Plan7ProfileHmm_HmmerRealBinary_R10WP11_Tests`. Evidence: `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md` (R22c).

## R24c tests (F2275)

MCP `BuscoProteinsToolTests`: `AssessBuscoProteinsCompleteness_Busco5_EqualsRealBuscoFullTable`, `AssessBuscoProteinsCompleteness_InvalidArguments_Throw`; `ToolRegistrationContractTests` (Chromosome) lists the tool.

## R32d additions

| Test | Asserts |
|------|---------|
| `FindProteinMarkerHits_Default_EqualsTblastn_NoneDiffers` | 200 real tblastn cases equal with the default SEG variant; the old variant differs on more than a quarter |
| `ProteinMarkerTools_SegFilter_IsValidated` (MCP) | `segFilter` values |

## Protein word lookup and shared tblastn pipeline (F3950-F3953)

| Test (`GenomeAssemblyAnalyzer_ProteinWords_Tests`) | Asserts |
|------|---------|
| `NeighbourhoodWords_UseTheToolkitMatrix_XScoresMinusOne` | CSA/CXA gives no hit, CSA/CSA does (tblastn) |
| `QueryWordsWithBZX_AreSeeded` | marker words with X, B, Z seed; raw scores 50, 55, 55 |
| `AmbiguousCodons_AreScoredAsX` | RAY/SAR/MTH score as X (raw 83, E 7.72e-12) |
| `RecordedTblastnRuns_AreReproduced` | 44 recorded `-db` and `-subject` runs reproduced (ambiguity codes, B/Z/X markers, linked weak HSPs) |

## Word sizes 5, 6 and 7 of the protein searches (F4100-F4102)

| Test (`BlastLongWords_Tests`) | Asserts |
|------|---------|
| `RecordedBlast212Runs_AreReproduced` | 40 recorded `tblastn -subject` / `blastp -db` 2.12.0 runs, word sizes 5 / 6 / 7 |
| `WordSizes6And7_WithExplicitThreshold_DoNotDependOnTheRules` | the recorded 6 / 7 runs with `-threshold` hold under the current rules |
| `WordSize5_WordsWithX_AreIndexedOnlyByBlast212` | `WWXDDDDWWW`: one HSP (23.9 bits) under 2.12.0 rules, none under the current ones |
| `DefaultThreshold_FollowsWordSizeAndRules` | 13 / 19.3 / 21 / 20.25 and the 2.12.0 program defaults |
| `Search_UnsupportedWordSize_Throws` | word sizes 2, 4, 8 are rejected |

## Special residues of the protein searches (F4300-F4303)

`BlastSpecialResidues_Tests` (Alignment): `ProteinSearch_ScoresAndCountsAsBlastp` (17 blastp 2.12.0 values: J, U, O, B, Z,
X; comp_based_stats 0 and 2), `UngappedKarlinBlock_CountsTheLettersBlastCounts` (7 printed Lambda / K / H),
`LocalAlign_UsesTheBlastTable`, `RecordedBlast212Runs_AreReproduced` (40 runs of `blast_special_residues_oracle.py`).

## Statistics of a `tblastn -subject` search (F4303)

`BlastTranslatedSubjectSet_Tests` (Alignment): `CutoffsFollowTheShortestSubject` (4 cases: the reported extent of the F4303
HSP on both sides of the BLAST+ 2.12.0 switch points `-evalue` 989/990 and 911/912), `RecordedBlast212Runs_AreReproduced`
(frozen runs of `blast_special_residues_oracle.py` and `tblastn_subject_set_oracle.py`, 2-60 subjects of unequal length).

## B10 P31: input validation (`GenomeAssemblyAnalyzer_InputValidation_Tests`)

- `ProteinSearches_EmptyAssembly_ArgumentException`, `AlignProteinToWindow_MinIntronBelowFour_ArgumentOutOfRange`, `ClassifyProfileDomainRows_GenomeModeBadTargetName_ArgumentException`.

## B10 P37

- MCP `FindSplicedProteinHits_Result_SerializesWithServerJsonOptions`: a spliced result serializes with the server's JSON
  options and reports `hit.bitScore` / `hit.eValue` as `"NaN"`.
- `tools/review/oracles/B10/mcp_doc_examples.py` / `mcp_doc_prose_examples.py`: the documented examples run on the real servers.

## P41: genome mode over MCP

- `assess_busco_genome_completeness` returns `bestScore` null and `class` as a string for every call; before, any run with a Missing BUSCO failed because NaN cannot be written as JSON (`BuscoGenomeMode_WithAMissingBusco_ReturnsANullScore`).

## B10 audit p43

- `SequenceAssembler_ExtremeNumericArguments_P43_Tests`: huge two-hit window, WindowMasker unit size, GenomeScope coverage, miniprot block bits / region ids.
- `MiniprotChainOptionsToolsTests` (MCP): miniprot chaining / output options.
