# Test Specification: ONCO-FUSION-001

**Test Unit ID:** ONCO-FUSION-001
**Area:** Oncology
**Algorithm:** Fusion Gene Detection (candidate fusion calling from breakpoint-supporting reads)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23 (review 2026-09, B23)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Haas et al. 2019, Genome Biology 20:213 (fusion-detection benchmark) | 1 | https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1842-9 | 2026-06-14 |
| 2 | STAR-Fusion source (defaults MIN_JUNCTION_READS=1, MIN_SUM_FRAGS=2, MIN_SPANNING_FRAGS_ONLY=5) | 3 | https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion | 2026-06-14 |
| 3 | Uhrig et al. 2021, Genome Research 31(3):448 (Arriba) | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC7919457/ | 2026-06-14 |
| 4 | Arriba output-file spec (split_reads1/2, discordant_mates, reading_frame) | 3 | https://github.com/suhrig/arriba/wiki/05-Output-files | 2026-06-14 |
| 4a | Arriba source v2.5.1, `output_fusions.cpp` (`is_in_frame`), executed | 3 | https://github.com/suhrig/arriba/tree/v2.5.1/source | 2026-12 |
| 4b | STAR-Fusion `util/STAR-Fusion.filter` and FusionFilter `util/*.pl`, executed | 3 | https://github.com/STAR-Fusion/STAR-Fusion | 2026-12 |
| 5 | Genomics England — in-frame/out-of-frame exon-phase rule | 4 | https://www.genomicsengland.co.uk/blog/gene-fusion-reporting | 2026-06-14 |
| 6 | Wikipedia — Reading frame (Badger & Olsen 1999; Lodish 6th ed.) | 4 | https://en.wikipedia.org/wiki/Reading_frame | 2026-06-14 |

### 1.2 Key Evidence Points

1. Fusion support = (# junction/split reads) + (# spanning/discordant fragments) — STAR-Fusion source [2].
2. Default thresholds: total support ≥2 AND ≥1 junction read (≥3 for a non-reference splice) — `remove_fusions_with_insufficient_support` [4b]. The floor of 5 spanning fragments applies to candidates without a junction read. At the defaults these fail the junction-read minimum already, unless `fusion_has_junction_reads_exception` lists the pair (IGH, CRLF2), so the floor acts only for that pair or with `min_junction_reads` = 0.
3. Total supporting reads = split_reads1 + split_reads2 + discordant_mates — Arriba output spec [4].
4. Split read = read with two segments aligning noncontiguously; discordant mates = paired-end mates aligning nonlinearly — Arriba paper [3].
5. The frame value follows `is_in_frame` [4a]: `stop-codon`, `in-frame` when both sides contribute a residue in the coding frame, `out-of-frame`, `.` (unknown). Without a peptide the breakpoint sites and the coding bases on both sides decide; the phase condition (5' coding bases − 3' start phase) mod 3 == 0 [5][6] is the last step. The ordered rules are in Fusion_Gene_Detection.md, section 2.2, and in ONCO-FUSION-003.
6. Score 4J + S, halved for a non-reference splice (`score_fusion`). Final order: J descending, set by `filter_likely_RT_artifacts.pl`; without that stage 4J + S descending, set by `promiscuity_filter.pl` [4b].

### 1.3 Documented Corner Cases

- Spanning-only candidate (0 junction reads): dropped at the defaults. With `min_junction_reads` = 0, or for a pair with the junction-reads exception, it needs ≥5 discordant fragments [4b].
- Read-through transcripts are common false-positive fusions; distinct-gene and support rules guard against trivial cases [3].
- gene5p == gene3p is not a gene fusion (Registry invariant) [Registry].
- Stop codon before the junction (`stop-codon`): from the peptide when it is given (`ClassifyFusionPeptide`), else from the site of the 5' breakpoint (3'UTR) and `FivePrimeStopCodonRetained` [4a].
- A gene without a stored span: `Gene_overlap_check.pm` aborts; `DetectFusions` throws an `ArgumentException` that names the gene, when a decision needs the span.

### 1.4 Known Failure Modes / Pitfalls

1. Low supporting read count → false positives if threshold too low — STAR-Fusion [2].
2. Counting only split reads or only discordant reads (must sum both classes) — Arriba [4].

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `DetectFusions(IEnumerable<FusionCandidate>, FusionDetectionThresholds?, FusionFilterOptions?)` | OncologyAnalyzer | Canonical | The STAR-Fusion filter cascade; returns ordered fusion calls |
| `ReadStarChimericJunctions(IEnumerable<string>)`, `PredictStarFusionCandidates(IEnumerable<StarChimericJunction>, FusionGeneAnnotation, StarFusionPredictOptions?)`, `GetFusionGeneSpans(FusionGeneAnnotation)` | OncologyAnalyzer | Canonical | STAR-Fusion before its filters; the result is the input of `DetectFusions` |
| `BuildFusionAnnotationLibrary(FusionGeneAnnotation?, IEnumerable<string>?, IEnumerable<string>?, double)`, `AnnotateFusion(string, FusionAnnotationLibrary, int, bool)` | OncologyAnalyzer | Canonical | FusionAnnotator; `FusionFilterOptions.FusionAnnotator` calls it in the cascade |
| `PredictStarFusionCodingEffects(FusionCall, FusionGeneAnnotation, Func<string, long, long, string?>, StarFusionCodingEffectOptions?)`, `ReadPfamDomainTable(IEnumerable<string>)` | OncologyAnalyzer | Canonical | STAR-Fusion `--examine_coding_effect` |
| `WriteStarFusionOutput(TextWriter, IEnumerable<FusionCall>, StarFusionOutputOptions?)` | OncologyAnalyzer | Canonical | The three output tables of STAR-Fusion |
| `IsInFrame(int fivePrimeCodingBases, int threePrimeStartPhase)` | OncologyAnalyzer | Canonical | Phase condition only, the last step of the frame rule |
| `ComputeTotalSupport(FusionCandidate)` | OncologyAnalyzer | Internal | split1+split2+discordant; exercised via DetectFusions |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every reported fusion has gene5p ≠ gene3p | Yes | Registry invariant + fusion nomenclature |
| INV-2 | TotalSupport = split_reads1 + split_reads2 + discordant_mates | Yes | Arriba output spec [4] |
| INV-3 | A reported fusion satisfies: totalSupport ≥ minSumFrags(=2) AND (junctionReads ≥ minJunctionReads(=1) OR the pair has the junction-reads exception) AND (junctionReads>0 OR discordant ≥ minSpanningFragsOnly(=5)) AND (reference splice OR junctionReads ≥ minNovelJunctionSupport(=3)) | Yes | STAR-Fusion.filter [4b] |
| INV-4 | Results are in the order of the last reordering stage: 4J+S descending after the promiscuity filter, J descending after the RT-artifact filter (which runs when a candidate carries both dinucleotides) | Yes | `promiscuity_filter.pl`, `filter_likely_RT_artifacts.pl` [4b] |
| INV-5 | Without a peptide: in-frame ⇒ (fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0 and at least one coding codon on both sides (a side of unknown length is not checked); the converse holds when no site rule applies | Yes | `is_in_frame` [4a], exon-phase [5] + modulo-3 [6] |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Junction+sum pass | C1 EML4-ALK split1=3,split2=2,disc=4 | DETECTED, TotalSupport=9 | [2][4] |
| M2 | Spanning-only pass (min_junction_reads=0) | C4 CD74-ROS1 split=0,disc=5 | DETECTED, TotalSupport=5; at default min_junction_reads=1 REJECTED unless the pair has the exception (M2b) | [2] MIN_SPANNING_FRAGS_ONLY=5, [4b] |
| M3 | Spanning-only fail (min_junction_reads=0) | C5 NCOA4-RET split=0,disc=4 | REJECTED (4<5) | [2] |
| M4 | Sum<2 fail | C6 KIF5B-RET split1=1,disc=0 (junc=1,total=1) | REJECTED (1<2) | [2] MIN_SUM_FRAGS=2 |
| M5 | Junc=1,sum=2 pass | C3 TMPRSS2-ERG split1=1,disc=1 | DETECTED, TotalSupport=2 | [2] |
| M6 | Same-gene rejected | C7 ALK-ALK high support | REJECTED (gene5p==gene3p) | INV-1 / Registry |
| M7 | Total support formula | candidate split1=3,split2=2,disc=4 | TotalSupport=9 | [4] |
| M8 | In-frame phase 0 | F1 fivePrimeCodingBases=300, phase=0 | InFrame=true | [5][6] |
| M9 | Out-of-frame phase 1 | F2 fivePrimeCodingBases=301, phase=0 | InFrame=false | [5][6] |
| M10 | In-frame nonzero phase | F4 fivePrimeCodingBases=301, phase=1 | InFrame=true | [5][6] |
| M11 | Ordering by score | mixed candidates without dinucleotides | descending 4J+S order | INV-4 [4b] |
| M12 | Null candidates | DetectFusions(null) | ArgumentNullException | sibling convention |
| M13 | Negative count | candidate split1=-1 | ArgumentException | sibling convention |
| M14 | Empty input | DetectFusions(empty) | empty result | trivial |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Custom thresholds | min_junction_reads=0, min_spanning_frags_only=3, disc=4,split=0 | DETECTED | STAR-Fusion params configurable [2] |
| S2 | Spanning-only boundary (min_junction_reads=0) | junc=0, disc=5 exactly | DETECTED (≥5) | boundary of MIN_SPANNING_FRAGS_ONLY |
| S3 | Sum boundary | junc=1,total=2 exactly | DETECTED | boundary of MIN_SUM_FRAGS |
| S4 | In-frame phase 2 | fivePrimeCodingBases=302, phase=0 | InFrame=false | [5][6] |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Negative phase guard | IsInFrame(-1,0) | ArgumentException | input validation |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing fusion tests in `tests/Seqeron/Seqeron.Genomics.Tests/`; `FusionDetector`/`DetectFusions` had no prior implementation in `OncologyAnalyzer.cs`. This is a brand-new unit.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M14, S1–S4, C1 | ❌ Missing | New unit; no prior tests |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectFusions_Tests.cs` — all cases; the later reference and oracle classes are listed in the additions below.
- **Remove:** none (no prior tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| OncologyAnalyzer_DetectFusions_Tests.cs | Canonical fixture | 19 |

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
| 8 | M8 | ❌ Missing | Implemented | ✅ Done |
| 9 | M9 | ❌ Missing | Implemented | ✅ Done |
| 10 | M10 | ❌ Missing | Implemented | ✅ Done |
| 11 | M11 | ❌ Missing | Implemented | ✅ Done |
| 12 | M12 | ❌ Missing | Implemented | ✅ Done |
| 13 | M13 | ❌ Missing | Implemented | ✅ Done |
| 14 | M14 | ❌ Missing | Implemented | ✅ Done |
| 15 | S1 | ❌ Missing | Implemented | ✅ Done |
| 16 | S2 | ❌ Missing | Implemented | ✅ Done |
| 17 | S3 | ❌ Missing | Implemented | ✅ Done |
| 18 | S4 | ❌ Missing | Implemented | ✅ Done |
| 19 | C1 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 19
**✅ Done:** 19 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | DetectFusions_JunctionAndSumPass_Detected |
| M2 | ✅ Covered | DetectFusions_SpanningOnlyFiveFrags_Detected; M2b: DetectFusions_SpanningOnlyAtDefaultMinJunction_RejectedUnlessException |
| M3 | ✅ Covered | DetectFusions_SpanningOnlyFourFrags_Rejected |
| M4 | ✅ Covered | DetectFusions_SumBelowTwo_Rejected |
| M5 | ✅ Covered | DetectFusions_JunctionOneSumTwo_Detected |
| M6 | ✅ Covered | DetectFusions_SameGene_Rejected |
| M7 | ✅ Covered | ComputeTotalSupport_SumOfThreeClasses (via TotalSupport) |
| M8 | ✅ Covered | IsInFrame_Phase0_True |
| M9 | ✅ Covered | IsInFrame_Phase1_False |
| M10 | ✅ Covered | IsInFrame_NonzeroStartPhase_True |
| M11 | ✅ Covered | DetectFusions_MixedCandidates_OrderedByDescendingSupport |
| M12 | ✅ Covered | DetectFusions_NullInput_Throws |
| M13 | ✅ Covered | DetectFusions_NegativeCount_Throws |
| M14 | ✅ Covered | DetectFusions_EmptyInput_ReturnsEmpty |
| S1 | ✅ Covered | DetectFusions_CustomSpanningThreshold_Detected |
| S2 | ✅ Covered | DetectFusions_SpanningExactlyFive_Detected |
| S3 | ✅ Covered | DetectFusions_SumExactlyTwo_Detected |
| S4 | ✅ Covered | IsInFrame_Phase2_False |
| C1 | ✅ Covered | IsInFrame_NegativeArgument_Throws |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Input of `DetectFusions` is candidate-level supporting-read counts (Arriba schema); `PredictStarFusionCandidates` and `RunArriba` start from the reads | Method signature / M1–M7 |
| 2 | `IsInFrame` tests the codon phase only; `DetectFusions` applies the full rule (peptide, or sites and coding bases). A stop codon created by the junction itself needs the peptide | IsInFrame / M8–M10, S4 |

---

## 7. Open Questions / Decisions

1. Class placement: the session prompt mandates class `OncologyAnalyzer` (the Registry names a future `FusionDetector` class; per the prompt's hard requirement the methods are added to `OncologyAnalyzer`, consistent with the area's existing analyzer). Recorded.
2. `FindChimericReads(bamFile)` and `ValidateFusion(fusion, refGenome)` (Registry "Read extraction"/"Validation" rows) are not implemented under these names. Reads are extracted by `ReadArribaChimericAlignments` (SAM records; whole pipeline `RunArriba`) and `ReadStarChimericJunctions` with `PredictStarFusionCandidates` (`Chimeric.out.junction`); the filters of both programs validate the events.


## Review 2026-09 (B23) additions

Reference-vector tests (`OncologyAnalyzer_DetectFusions_Reference_Tests.cs`): Arriba `is_in_frame` (69 vectors), `is_read_through` /
`breakpoint_overlaps_both_genes` / `filter_marginal_read_through` / `filter_min_support` (60), `filter_proximal_read_through` (50), STAR-Fusion.filter +
promiscuity_filter.pl Perl cascade (3 parameter sets over 60 candidates), FFPM rounding, non-reference splice, paralog predicate, locus re-count.


## Audit round 1, WP1 additions (F22-F24)

Reference tests (Perl originals incl. LDAS column and `AnnotFilterRule.pm`): `DetectFusions_MatchesStarFusionPerlPipeline_LdasBreakpointSelectionAndOrder` (18 ordered outputs),
`HasJunctionReadsException_MatchesCtatAnnotFilterRule` (8), `DetectFusions_BuiltInJunctionReadsException_ExemptsIghCrlf2_AndCallerPredicateOverrides`,
`DetectFusions_RequireLdas_DropsSplitOnlyWithoutLargeAnchorSupport`, `DetectFusions_SingleFusionPerBreakpoint_KeepsBestScore_AndTieBreaksByBreakpointDescending`.


## Audit round 1, WP2 additions (F25-F27)

Reference tests (Perl originals): `ExamineFusionPrediction_MatchesPerlAnnotFilterRule` (60), `FilterLikelyRtArtifacts_MatchesPerlFilterLikelyRtArtifacts` (8 groups of 14),
`DetectFusions_MatchesStarFusionPerlPipelineOrder_BlastPromiscuitySortsAnnotationRtFfpm` (24 ordered outputs incl. FFPM),
`DetectFusions_AnnotationFilter_DropsRedHerringsAndNameRules_FreePassRetains_CanBeDisabled`,
`DetectFusions_RtArtifactFilter_DropsNonCanonicalDinucleotides_AndSkipsWhenNoneSupplied`.
`DetectFusions_MatchesStarFusionPerlPipeline_LdasBreakpointSelectionAndOrder` now compares the surviving set and scores (output order is locked by the new end-to-end test, see F27).


## Audit round 1, WP3 additions (F28-F30)

New class `OncologyAnalyzer_DetectFusions_MergeBlast_Tests` (Perl originals: STAR-Fusion.filter merge subs, blast_filter.pl loop with a hash standing for `blast_pairs.idx`, the real `Gene_overlap_check.pm`):
`DetectFusions_MatchesPerlMergeAndBlastFilter_OnRandomCandidates` (30 random sets x 6 parameter sets = 180 ordered outputs),
`MergeNeighboringNonRefSplice_UnionsReadSets_ScoresAndKeepsTopBreakpoints`, `..._BeyondDistance_NotMerged_UntilDistanceRaised` (5 vs 6, disabled), `..._WithoutReadIds_LeavesCandidatesUntouched` (documented deviation),
`BlastFilter_AlternatePartner_RemovesLowerScoringParalogFusion_UnlessGenesOverlap`, `BlastFilter_AlternateFivePrimePartner_AndReversedPairOrder`. No existing test was changed.

## Audit round 1, WP4 additions (F31-F33)

New class `OncologyAnalyzer_DetectFusions_ReadAssignmentEm_Tests` (Perl originals: the real `FusionEM.pm`; `EM_assign_reads_and_penalize_multimaps`, `remove_minor_nonref_isoforms` and the merge/support/score/select/sort subs of `util/STAR-Fusion.filter`; the blast_filter.pl loop and promiscuity subs reading `est_J`/`est_S`; `compute_FFPM` of `incorporate_FFPM_into_final_report.pl`):
`DetectFusions_MatchesPerlReadAssignmentEm_OnRandomCandidates` (25 random sets x 7 parameter sets = 175 outputs incl. est_J/est_S/FFPM; 3 DIED runs must not throw), `DetectFusions_SkipEm_ReportsNoEstimates_AndCountsAsBefore`,
`ReadAssignmentEm_SharedReads_AreSplitByEmExpression`, `ReadAssignmentEm_ExactRoundingTie_FollowsSprintfHalfToEven` (1.125 -> 1.12), `RemoveMinorIsoforms_BelowTenPercentOfDominant_IsRemoved_AndEmIsRedone` (+ skip_EM and `MinAltPctJunction` variants), `ReadAssignmentEm_CandidatesWithoutReadIds_AreNotTouched` (documented deviation).
Changed existing test: `OncologyAnalyzer_DetectFusions_MergeBlast_Tests.Run` now passes `ApplyReadAssignmentEm: false` -- its Perl oracle (WP3) ran the stages without the EM (`--skip_EM`), so that is the setting the locked expectations belong to; the EM has its own oracle.


## Audit round 1, WP8 additions (F42-F45)

New class `OncologyAnalyzer_ArribaEventFilters_Tests` (oracle = executed Arriba v2.5.1 C++; data `TestData/Oncology/arriba_event_filters_oracle.tsv.gz`, `arriba_low_entropy_oracle.tsv.gz`):
`IsArribaHomolog_MatchesExecutedArriba_ForEveryGenePair` (1 952 ordered pairs, 92 homologous), `Pipeline_MatchesExecutedArriba_AfterEveryStage` (43 cases x 14 stages: merge_adjacent, e-value bits, non_coding_neighbors, intragenic_exonic, min_support, relative_support, intronic, select_best, many_spliced, short_anchor, end_to_end, homologs, select_best again, isoforms; filter, split reads, e-value and remaining count of every event),
`IsLowEntropyFragment_MatchesExecutedArriba` (1 500 fragments), `IsLowEntropyFragment_PolyA_Discarded_RandomSequence_Kept`, `Dataset_HasExpectedShape`,
`DetectFusions_ArribaHomologs_OptIn_RemovesWeakerEventOfHomologousPartner` (off by default; A--B 7 reads vs A--C 3 reads with B = C), `DetectFusions_ArribaHomologs_DirectHomologPair_Removed_UnknownSequence_Kept`. No existing test was changed.


## Audit round 1, WP9 additions (F47-F49)

New class `OncologyAnalyzer_ArribaReadFilters_Tests` (oracle = executed Arriba v2.5.1 C++; data `TestData/Oncology/arriba_read_filters_oracle.tsv.gz`, generator `gen9.py`, harness `harness9.cpp`, merge `combine9.py`):
- `ReadFilters_MatchExecutedArriba_OnEveryFilter_AndOnTheChain`: 70 cases (60 normal + 10 'LG' with reference skips up to 1.5 Mb), 3 900+ fragments; each of duplicates (own and external marking), uninteresting_contigs, inconsistently_clipped, homopolymer, small_insert_size, long_gap, same_gene, hairpin, mismatches on fresh state (remaining count + filter id of every fragment) and all nine in Arriba's `main()` order (state after each stage). Reason: the result of a record-level filter is a pure function of the C++ code; the executed code is the only reference. Asserted: every filter discards and keeps >20 fragments.
- `ExonIndex_IsBreakpointSpliced_MatchesExecutedArriba`: upstream/downstream result of the real `is_breakpoint_spliced` on a grid (step 3, flank 4) of every gene of every case (> 5 000 positions).
- `FilterArribaMultimappers_MatchesExecutedArriba`: 60 cases with 4-10 events whose read lists reference the fragments (clusters with `,HI` names, fragments shared by several events); fragment filters, event filter and the three decremented counters of every event; asserts > 300 discarded fragments, > 10 events that lose all reads and > 50 that survive.
- Hand-derived (reasons in the code comments): `Duplicates_...` (soft clips added back, mate order swapped, external flag), `UninterestingContigs_...`, `InconsistentlyClipped_...` (3 vs 4 bases), `SmallInsertSize_...` (5 vs 6), `LongGap_...` (700 000 vs 699 999, flank 15 vs 20, insertions ignored), `SameGene_...`, `Hairpin_...`, `Homopolymer_...` (run of 6, spliced exemption, length 7), `Mismatches_FiveMismatchesIn100Bases_...` (P(4;100,0.01) = 0.0149 kept, P(5) = 0.0029 discarded), `Multimappers_...`, `ExonIndex_SpliceSite_...` (+-2 bases, terminal exons), `ParseCigar_...`.
No existing test was changed. Targeted run (ArribaEventFilters|ArribaReadFilters|ArribaFrameOracle|DetectFusions|OncologyFusion|OncologyProperties|OncologyMetamorphic|OncologyCombinatorial): 1678/0.


## Audit round 1, WP10 additions (F50-F54)

New class `OncologyAnalyzer_ArribaCoverageStages_Tests` (oracle = executed Arriba v2.5.1 C++; data `TestData/Oncology/arriba_coverage_stages_oracle.tsv.gz`, generator `gen10.py`, harness `harness10.cpp`, merge `combine10.py`):
- `Coverage_MatchesExecutedCoverageT`: 30 cases; all non-zero window entries of `fragment_starts`, `fragment_ends`, `coverage` after `add_fragment` and 80 queries per case (`fragment_starts_here`, `fragment_ends_here`, `get_coverage`) equal the real `coverage_t`.
- `EventStages_MatchExecutedArriba` (no_coverage, itd, known_fusions, blacklist; 70 cases): remaining count, filter and split-read counts of every event, filters of every fragment; the events are handed over in the iteration order that the oracle prints. Each stage must change state (asserted) so that the branches are reached.
- `InVitroAndSplicedStages_MatchExecutedArriba` (30 cases) and `ViralStages_MatchExecutedArriba` (viral, top_expressed, low_coverage; 15 cases).
- Hand-derived (reasons in the code comments): single read window arithmetic and `get_coverage` conventions, soft-clipped proper pair not chimeric (`bam_cigar_type` quirk), blacklist/known-fusion range syntax on real known-fusion ranges (strand, `chr`, `M`, asterisk, strtol), known-fusion recovery (two reads, 5'->3' order, filter gate), viral mask.
No existing test was changed. Targeted run: ArribaCoverageStages 15/0 with ArribaReadFilters and ArribaEventFilters 32/0.


## Audit round 1, WP12 additions (F58-F60)

New class `OncologyAnalyzer_ArribaGenomicSupportMismappers_Tests` (oracle = executed Arriba v2.5.1 C++: `filter_genomic_support.cpp` with one added line that prints the parsed adjacencies, unmodified `filter_mismappers.cpp`; data `TestData/Oncology/arriba_genomic_support_mismappers_oracle.tsv.gz`, generators `gen12.py` (165 random cases, seed 2027) and `hand12.py` (53 boundary cases), harness `harness12.cpp`, `instr12.py`, merge `combine12.py`):
- `ParseArribaGenomicBreakpoints_MatchesExecutedArriba`: every line of the 124 breakpoint files (four-column in both notations, `chr`, `M`/`MT`, contig names with a colon, BND in the four bracket forms, DEL, DUP, INV, FILTER values, single breakends, 30 distinct malformed lines, carriage return, strtol acceptance and truncation): the parsed adjacencies in order and the lines reported as malformed.
- `GenomicSupportAndConfidenceStages_MatchExecutedArriba`: closest genomic breakpoints, confidence, `no_genomic_support`, recovery and the second confidence run of every event. Asserted: more than 500 events marked and unmarked, 100 discarded, 100 recovered, 500 of every confidence level.
- `Mismappers_MatchExecutedArriba`: k-mer positions, filter of every fragment, filter and counters of every event, remaining count (k 5/8/10/12, spliced / deleted / inserted / mutated / reverse-complemented segments, repeats, `N`, contig ends, overlapping genes, shared fragments, reads around 300 bases).
- Hand-derived (reasons in the code comments, confirmed by the real code through `hand12.py`): the example of Arriba's documentation, the breakends of the VCF 4.2 specification (mates give the same adjacency), distance-rule limits (4 / 5 / 6 bases, gene end + 1 000), only-the-nearest rule for a downstream breakpoint 1, confidence ladder, overlapping coordinates on different contigs, filter + recovery, origin of the clipped segment, event threshold 1/1 .. 4/5, one-base clip, runs of 3 and 4 mismatches, last seed before the window end. Library contract (not from Arriba): variants in either order, k-mer index, argument validation.

Sensitivity (temporary copies of the two source files, one changed operator or constant each, oracle tests only): 29 mutants. A random-only corpus, checked against the first 11 mutants, missed four of them (limits of the internal-tandem-duplication and deletion checks, coverage thresholds 0.07 and 0.15), hence the boundary cases. With the first 46 of those three mutants still survived (four consecutive mismatches, last seed at the window end, last k-mer of the index). The seven cases added for them (each confirmed by the real code) kill all three, so all 29 fail.

No existing test was changed.


## Audit round 2, WP15 additions (F73-F78)

New class `OncologyAnalyzer_ArribaChain_Tests` with the reader `ArribaChainOracle` (oracle = executed Arriba v2.5.1 C++, unmodified; data `TestData/Oncology/arriba_chain_oracle.txt.gz`, made by `run15.sh`, `harness15.cpp`, `select15.py`):
- `ChainedStages_FromTheInitialStateOnly_EqualArriba`: 14 cases (regenerated in WP16 with a fixed address space layout, see F85; the numbers did not change), 705 events (201 internal tandem duplications), 1 796 fragments. Only the initial state is read; 42 stages run on the state that the C# stages before them left. Compared after every stage: the returned number, the filter of every fragment, and filter, counts, e-value, confidence and genomic breakpoints of every event;
  at the end the read lists. Three runs: reference soft-masked as in the FastA file, in upper case, and in lower case with reads in mixed case.
- `ChainOracle_ContainsSoftMaskedReferencesAndTheEffectsOfTheFixedStages`: the corpus contains the situations that the corrections are about.
- Merging (F73): lists appended and not moved, no merging of lists for other events, list sizes before counts, counts without lists, 6 + 5 merged reads reach the 10 reads of the recovery.
- `FilterArribaBothIntronic` (F74): live reads against flags for each of the three lists, flags without lists, a mixture is refused.
- Letters (F75): alphabet of a BAM record (executed with pysam), homologs, `DetectFusions` with `ArribaGeneSequence`, mismatches, k-mer index with masked `n`, low entropy; each with a negative control, because folding every lower-case letter to the same base would pass the positive cases.
- CIGAR (F76): 15 malformed strings (refused by htslib, executed; `*` is not a CIGAR), limits of accepted ones.
- Arguments (F77): one case per stage and kind of defect; asserted that the library throws the `ArgumentException` itself. Queries that the reference defines do not throw. Codons of `PredictFusionProtein` against executed Biopython.


## Audit round 2, WP16 additions (F79-F86)

- `OncologyAnalyzer_StarFusionTable_Tests` (F84; oracle = executed STAR-Fusion / FusionFilter scripts, data `TestData/Oncology/starfusion_table_oracle.tsv.gz`, made by `gen_starfusion_table.py`): 12 cases of 33 candidates, 107 fusions. The table `fusion_predictions.tsv` is written from the calls alone, without a look-up in the candidates, and equals the original in every column and in the order. One candidate per case differs from another only in the gene id of the left gene.
- `DetectFusions_PromiscuityLoci_NoSpanStored_Throws`, `DetectFusions_PromiscuityLoci_FiveOfFifteenSpansMissing_Throws`, `DetectFusions_ParalogOfAlternatePartner_MissingSpan_Throws` (F80): the gene is named; no span is asked for when no decision depends on it.
- `DetectFusions_CountsBeyondInt32_Throw` (F81), `DetectFusions_DefaultOfTheOptions_IsADefaultRun` (F82; expected set from the Perl support filter).
- `IsArribaHomolog_WithTheIndexOfTheRun_MatchesExecutedArriba_ForEveryGenePair` (1 952 pairs) and `Pipeline_MatchesExecutedArriba_AfterEveryStage(true)` (F83): the k-mer index of the run gives the values of the executed original. The chain oracle uses this index too.
- F79 is covered in ONCO-FUSION-002.
- Removed: a test of `OncologyAnalyzer_ArribaFrameOracle_Tests` that locked `GetFusionAnnotation` for the read-through flag; the sourced behaviour is tested in ONCO-FUSION-002.
- Sensitivity: 11 mutants of the changed lines (one operator or condition each). Ten fail. The eleventh, in the condition `*kmer_hit < small_gene->start || *kmer_hit > small_gene->end` of `is_homolog`, cannot change a result: genes that overlap are refused earlier.


## Audit round 2, WP17 additions (F87-F90)

New class `OncologyAnalyzer_ArribaFindFusions_Tests` with the reader `ArribaFindFusionsOracle` (oracle = executed Arriba v2.5.1 C++, unmodified; data `TestData/Oncology/arriba_find_fusions_oracle.txt.gz`, made by `run17.sh`, `harness17.cpp`, `select17.py`):
- `FromGtfAndAlignmentsToEvents_EqualsArriba` (F87-F90): 52 cases, 2 662 fragments, 1 972 events. Read are the GTF lines, the contigs, the alignments, the parameters and the filters that the harness sets at random. Compared: genes with exonic lengths and dummy genes, exons and their links, multimapper flags,
  detected strandedness, exonic flag, strand and genes of every alignment, filters after `duplicates`, `read_through` and `low_entropy`, fragment length, swapped mates, every field and list of the events in the iteration order of `fusions_t`, `marginal_read_through`, spliced distances, intronic fractions.
- `FindFusionsOracle_CoversTheKindsOfInput`: the corpus contains single-end reads, viral contigs, dummy genes, alignments with several genes, all combinations of directions and strands, the three kinds of libraries.
- `UnorderedMapOrder_EqualsLibstdcxx` (F87): checksums of a C++ program for 1 to 100 000 elements, on both sides of a rehash.
- `BuildArribaGeneAnnotation_*` (F88): contig names, coordinates, exon links, gene beyond the end of its contig. `BuildFusionGeneAnnotation_TranscriptOfTwoGenes_GenesHaveTheirOwnBounds` (F90).
- `GetSplicedDistance_*`, `GetIntronicFraction_*`, `StagesWithExonIndex_UseSplicedDistanceAndIntronicFraction` (F88): the overloads without callbacks.
- `FindArribaFusions_MatesEquallyNearToBothBreakpoints_SayNothingAboutTheStrand` (F87): a tie of the distances and one base more; expected values printed by Arriba's `find_fusions` for the same two pairs.
- `FilterArribaLowEntropy_OverwritesOtherFiltersOfTandemDuplications`, `FilterArribaReadThrough_ComparesWithTheOuterBoundsOfTheGenes` (F89). `ArribaChainOracle` uses the three list-level filters instead of its own copies.
- `GtfToEventToTranscripts`: one GTF file from the alignments to the event and to `ResolveFusionTranscripts`.
- Threshold of reads, `MaxMateGap`, 9 999 / 10 000 gaps, empty input, 24 invalid arguments.

Sensitivity (temporary copies of the source files, one changed operator, constant or call each, stored oracle only): 43 changes in the annotation, `find_fusions`, the list-level filters and the gene bounds. The first stored file (43 cases) missed 16 of them. The generator
got more boundary cases (genes that end exactly 10 000 bases before a read, long introns between intergenic regions, repeated junctions, coverage that differs between windows) and the stored file nine cases chosen for these changes. Now the stored file detects 40 of 43. One more, the tie of the distances, is detected by the hand-made test above.
The other two cannot change a result: `<` or `<=` in `detect_strandedness` (for the fixed sample of 100 junctions the limit is 5.000001 in single precision, not 5), and the test for a dummy gene when both breakpoints are exonic (an exonic alignment always has a gene of the annotation).


## Audit round 2, WP18 additions (F91-F92)

New class `OncologyAnalyzer_ArribaPipeline_Tests` with the reader `ArribaPipelineOracle` (oracle = the whole program Arriba v2.5.1, unmodified, on files; data `TestData/Oncology/arriba_pipeline_oracle.txt.gz`, made by `run18.sh`, `harness18.cpp`, `select18.py`):
- `FromSamRecordsToTheLastFilter_EqualsArriba` (F91, F92): 30 stored cases, 149 950 compared values. Read are the command line, the genome, the lines of the GTF and SAM files and of the optional files. Compared after reading: warnings, mapped reads, viral reads, contig names, coverage track, every alignment of every chimeric fragment;
  at the end: the number of every stage, strandedness, fragment length, `max_mate_gap`, dummy genes, the filter of every fragment, every field and list of the events in the iteration order of `fusions_t`.
- `PipelineOracle_CoversTheKindsOfInput`: every filter that discards events occurs as final filter (`long_gap` as filter of a read), the three errors, the optional files, paired-end and single-end reads, stranded libraries, an estimated fragment length.
- `WorkedExample_FusionOfTwoGenes`: the example of the algorithm document; its files are those that Arriba has read (case 1000000).
- `RunArriba_FromFragments_EqualsRunFromRecords`, `RunArriba_FragmentsOfAnotherAnnotation_Throws`: the second entry point; fragments cannot be used twice.
- `IsArribaContigMatch_EqualsArriba`, `IsArribaContigMatch_RandomPatterns_EqualArriba`: 22 patterns and 100 000 random ones, printed by the original function.
- `GetArribaFilterName_EqualsArriba` (`common.hpp`), `ArribaOptions_Defaults`, `RunArriba_OptionOutOfRange_Throws` (`options.cpp`).
- `ReadArribaChimericAlignments_*`: records that htslib marks as unmapped, input without reads, malformed records, missing arguments.

Sensitivity (temporary copies of the source files, one changed operator, constant or call each): 102 variants of the reader and of the run.
The stored cases detect 95 of them (93 in one run with 29 cases; the other two by case 982, seen in an earlier run and added for them). Unit tests detect 4, which was run as well: two of the contig patterns, the end of a record without aligned bases, the CIGAR string `*`.
Three remain: a discordant mate passed to `AddFragment` as not chimeric (equivalent, `AddFragment` sets it for every pair that is not proper); the strand rule of a tandem duplication without the exception for single-end reads (equivalent, the single-end conversion decides again which segment is the supplementary one);
viral reads counted when only the other mate of a proper pair lies on a viral contig (no such input: the mates of a proper pair lie on one contig; see WP19).

## Audit round 2, WP19 additions (F93-F96)

New class `OncologyAnalyzer_ArribaOutput_Tests` (oracle = the output files of the whole program Arriba v2.5.1, unmodified; data `TestData/Oncology/arriba_output_oracle.txt.gz`, made by `run18.sh ... rows`, `harness18.cpp`, `select19.py`, read by `ArribaPipelineOracle`):
- `OutputFiles_EqualArriba` (F93, F96): 20 generated inputs (two of them for F128) and one made by hand (F101), 1 143 comparisons of lines and line counts (96 `fusions.tsv`, 1 047 `fusions.discarded.tsv`), and the numbers of mapped, viral and remaining reads and events; one input ends with an exception in both programs.
- `OutputOracle_CoversTheColumns`: every site, type (without two that need breakpoints 400 kb apart), reading frame, confidence, strand combination, tag and control character of the transcript occurs in the stored lines.
- `GetArribaFusionType_EveryCombination_EqualsArriba`: 3 072 combinations of contigs, directions, strands, intergenic partner, same gene, distance and splice sites; numbers and checksum printed by `from18 types`.
- `GetArribaOutputRows_WorkedExample`: the typed row of the example in the algorithm document. `WriteArribaOutput_WritesHeaderAndLines`: line ends, discarded events with `-X`. `WriteArribaOutput_InvalidArguments`, `GetArribaOutputRows_GenesWithoutModel_Throws`.
- `ResolveFusionTranscripts_UnknownBasesAndSharedTranscriptIdentifiers_EqualArriba` (F94, F95): seven breakpoints, values printed by `harness13.cpp`.
- `FromSamRecordsToTheLastFilter_EqualsArriba` now also compares the output files of 28 of its 30 cases.

Sensitivity: 37 single changes in the new code (one round). 30 are found by the stored cases (one of them, the exclusion of tandem duplications when a gap is filled, by a case that was added for it). One concerned a condition that another one implies; it was removed. Six are not found: "a gap behind an open intron"
(cannot occur when aligned bases follow the intron), coding exons with a non-coding one between them (no valid gene model), the check of `Exonic` before the site, `stop-codon` in a peptide without junction, the weight 10 of a splice site, and "without a 3' isoform only one 5' isoform is tried"; the last one was confirmed with an input of an earlier version of the generator, which the final version does not produce.
(WP25: case 3000000 finds the last one; the check of `Exonic` cannot decide and was removed.)

## Audit round 2, WP20 additions (F97-F99)

New class `OncologyAnalyzer_StarFusionPredict_Tests` (oracle = the unmodified scripts of STAR-Fusion, FusionFilter and ctat-genome-lib-builder; data `TestData/Oncology/starfusion_predict_oracle.txt.gz`, made by `gen_starfusion_predict.py`, read by `StarFusionPredictOracle`), 40 generated cases:
- `Oracle_*` (F97, F98, F99): seven comparisons of text: gene spans, fragment total and skipped lines, genes of the two segments of every alignment, removed reads with the reason, preliminary candidates with dinucleotides and entropies, final table after `DetectFusions`, scores. `Oracle_CoversTheBranchesOfTheScripts` asserts what the cases contain.
- `PredictStarFusionCandidates_LinesWithoutReadGroupColumn_EqualGrpUndef`: lines with 20 columns give the candidates of the same lines with `GRPundef`.
- Limits, values printed by the original scripts for hand-made input: `OverlapOfTheGenes_*` (50 and 51 per cent), `SimilarRegion_*`, `SpanningFragment_*` (5 and 6 bases behind the breakpoint; two places of one fragment), `GeneOnBothStrands_*`, `PredictStarFusionCandidates_MinPctMultimapping_IsExclusive`,
  `PredictStarFusionCandidates_ExampleOfTheStarManual_IsBcrAbl1`. `RankInTree_EqualsTheOrderOfSetIntervalTree`: order of the search tree for 1 to 300, 5 000 and 100 000 intervals.
- `BreakpointBases_*`: exon or intron at the start of a contig (position 0: as the original; before it, where the original stops: the same result), end of a contig.
- `DetectFusions_NoJunctionReadsIdentified_HalvesTheScore` (F98; 3.5, printed by `score_fusion`), `..._IsNotANovelJunction`, `PredictStarFusionCandidates_SpanningFragmentsOnly_IsMarkedAndScoredLikeTheOriginal`.
- Reader: numbers of columns, last line, line ends, header, malformed fields with the line number. Arguments: null, options out of range, malformed CIGAR strings, reference callback without the contig or with too many bases. `GetFusionGeneSpans_SymbolOfTwoGenes_HasTheSpanOfTheLastOne`.

Sensitivity: 42 single changes in the new code (one round), all found in the end. 35 were found by the first version of the tests. The other seven were not, because the generated cases do not reach the limit: overlap of the genes of exactly 50 per cent, a similar region that has only the last base in common with a block,
equally near exons on both strands (three changes), the last of two places of one fragment, a fragment that begins exactly 5 bases before the right breakpoint. The tests under "Limits" were added for them; the expected values are printed by the original scripts.

## Audit round 2, WP25 additions (F100-F102)

In `OncologyAnalyzer_ArribaOutput_Tests`, with the stored files of WP19 and case 3000000:
- `GetRetainedProteinDomains_WithPredictedStrands_EqualsArriba` (F100): for the 635 lines of the stored cases with protein domains (`-p`) the public functions with `ArribaFusionEvent.TranscribedStrand1/2` give the column `retained_protein_domains` of the original. The overload without strand differs in 73: 37 events with unknown strand, 36 read-through events without split reads.
- `GetArribaOutputRows_NoThreePrimeIsoform_TriesOneFivePrimeIsoform` (F101): case 3000000, and the same reads with isoform `A2` only; both results are printed by the original program. `OutputFiles_EqualArriba` compares the whole output of the case.
- Tests of the overloads with `FusionTranscribedStrand` on real Pfam entries and at the limits: ONCO-FUSION-003, case D4.

Sensitivity: 18 single changes (one round) in the rule for the isoforms, the sense of a partner, the strand properties of the event, the overloads and the joining of the column; all are found, each by an assertion on a value.

## Audit round 2, WP26 additions (F128-F131)

- `ResolveFusionTranscripts_WithPredictedStrands_EqualsArriba` (F128, F129; cases 2000142 and 2000576 are new in `arriba_output_oracle.txt.gz`): the 61 lines of the stored cases with two annotated genes whose strands do not follow from the breakpoints (57 without strand, 4 read-through events with the other strand and an isoform of the 5' gene): senses, `transcript_id1`, `transcript_id2`. The overload without strands
  differs in 53. The two documented deviations are asserted and counted: 4 lines where non-template bases come first, 2 lines with a frame at the far end of the reads.
- `ParseCigar_*` (F76) hold for the parser of `Core.Cigar` (F130). `SortedSearchAndDisjointSets_Tests.LowerBound_OfASortedList_IsTheNumberOfSmallerKeys` (F131).
- The synthetic cases with given strands and the limits: ONCO-FUSION-003, T13 to T15.

Sensitivity: 19 single changes (one round) in the new overload, the shared isoform loop, the shared translation of the reference, `ParseCigar` and the complement. 17 were found at once. Two were not: `ThreePrimeTranscript` taken from the best isoforms instead of the reported pair, and the site of the gene instead of the site of the isoform in a pair without junction.
Assertions for both were added to `ResolveFusionTranscripts_ReportsIsoformsFrameAndDomainsOfExecutedArriba` and `ResolveFusionTranscripts_WithTranscribedStrands_EqualsExecutedArriba`.

## Audit round 3, WP28 additions (F139-F145)

- `Mismatches_RandomSequence_IsDiscardedFromTheGenomeSizeOfTheOriginalOn`, `Mismatches_CoefficientOverflows_KeepsTheRead` (F139): executed limits for lengths 63 to 300, both directions of the former difference.
- `BuildFusionGeneAnnotation_TranscriptOfMoreThan3Mb_IsRemovedLikeInArriba`, `ResolveFusionTranscripts_IsoformWithExonsInTwoGenes_SiteOutsideOfTheGeneIsIntergenic` (F140); `BuildFusionGeneAnnotation_GtfAttribute_IsTheFirstWhoseNameEndsWithTheTag`, `BuildFusionGeneAnnotation_Gff3Attribute_IsMatchedAsAWhole`, `GeneSymbol_IsTheFirstAttributeThatEndsWithGeneName` (F142), `BuildArribaGeneAnnotation_FurtherContigs_HaveTheOrderOfTheirFirstLine` (F141), `GetFusionGeneSpans_IdentifierOnTwoContigs_HasTheContigOfTheLastExonRecord`: executed annotation readers of both programs.
- `DetectFusions_OptionOutOfRange_Throws`, `DetectFusions_NegativeThreshold_Throws`, `DetectFusions_ValuesOfTheOriginal_AreAccepted`, `DetectFusions_InvalidCandidate_Throws`, `NullElements_Throw`, `MatchesArribaBlacklistItem_InvalidArguments_Throw` (F144). Two fuzz tests expected that `DetectFusions` accepts null symbols; they now expect the exception.
- `MatchesArribaBlacklistItem_EveryTypeAtBothBreakpoints_EqualsArriba` (F144): `harness18 blacklist`, all types at both breakpoints.
- `OutputFiles_EqualArriba`: four further whole-program cases (4000060, 4000085, 4001327, 4001587); the code of before differs in each of them. The lines counted by `GetRetainedProteinDomains_WithPredictedStrands_EqualsArriba` and `ResolveFusionTranscripts_WithPredictedStrands_EqualsArriba` grow from 635 to 731 and from 61 to 77; both still have no line that differs. Whole-program cases exist for reads that only the old code discarded. The opposite, reads that only the original discards, needs an aligned length of at most 69 bases in genomes below 3.2e9 bases; it is stored as the executed limits of `test_mismatch_probability` for 63 and 64 bases.

Sensitivity: 24 single changes (one round) in the new code, among them the code of before for F139 to F143. 19 were found by the first version of the direct tests and one (a splice site outside of the gene) by the whole-program cases only. The direct tests missed four others, which were not run against the whole-program cases: the size limit for a gene with one exon record, the size of a gene taken after the removal of its transcripts, the order of the contigs, and the contig of the first instead of the last exon record.
Tests with executed values were added for them. With the library of before, 64 of the 1 230 tests of these classes fail.

## Audit round 3, WP29 additions (F146-F151)

New class `OncologyAnalyzer_StarFusionOutput_Tests` (oracles = the unmodified scripts; `starfusion_annotator_oracle.txt.gz`, `starfusion_coding_effect_oracle.txt.gz`, made by `gen_starfusion_output.py`, read by `StarFusionOutputOracle`), 100 generated cases each:
- `Oracle_AnnotationsOfFusionAnnotator` (F147), `Oracle_BestCodingEffect`, `Oracle_AllCodingEffects` (F148), `Oracle_FullTable_ReadAndWrittenAgain`, `Oracle_AbridgedTable`, `Oracle_HeaderWithCodingEffect` (F146). `Oracle_CoversTheBranchesOfTheScripts` asserts what the cases contain.
- `Oracle_Eml4Alk_ExonFusions` (F148): the exon fusions E2;A20 to E20;A20 with the Ensembl 116 models and GRCh38 (`starfusion_eml4_alk_oracle.txt.gz`).
- Tables (F146): `WriteStarFusionOutput_*`: a line as text, ties of `sprintf` and Perl numbers (printed by perl), missing values, tabs and line breaks, the column FFPM, no calls, several effects per fusion, invalid arguments. The formatters of `OncologyAnalyzer_StarFusionTable_Tests` and `StarFusionPredictOracle` are gone; both classes compare the output of the library with the final tables of the scripts.
- Annotations (F147): `AnnotateFusion_TwoGenesOfOneContig_DescribesTheirPosition` (nine positions, printed by FusionAnnotator, with the limits of the distance), lists of genes, key and BLAST tables, contig name with a colon (deviation 18), `DetectFusions_FusionAnnotator_GivesTheTagsToTheAnnotationFilter` (default as before, estimates stay, given annotations stay).
- Coding effect (F148 to F150): `PredictStarFusionCodingEffects_*`: two genes of 15 coding bases, printed by the original scripts; breakpoint without strand (deviation 15), no coding part, incomplete first codon, Pfam domains in bases (as the original) and converted, invalid arguments; `ReadPfamDomainTable_ReadsTheColumnsOfTheOriginal`.
- `OncologyAnalyzer_StarFusionPredict_Tests.Oracle_ChainWithFusionAnnotator`: from the junction file to the final table with FusionAnnotator and `index_blast_pairs.pl` in the chain (`starfusion_chain_oracle.txt.gz`, 20 cases).

Sensitivity: 30 single changes (one round) in the three new files and in `DetectFusions`. 24 were found at once. Four were not: empty entries at the start of a list of genes, two longest reading frames of the same length, an identifier on two contigs, and the conversion of Pfam positions for a CDS with an incomplete first codon. Tests with the output of the original scripts were added for the first three
(`AnnotateFusion_ListsOfGenes_AreCombined`, `PredictStarFusionCodingEffects_TwoLongestReadingFrames_TheLaterOneCounts`, `PredictStarFusionCodingEffects_GeneOnTwoContigs_TheIdentifierDecides`) and an assertion with a value derived by hand for the last, which has no counterpart in the original. Two changes make no difference: a start codon never begins at the stop codon that ended the reading frame before it, and the fixed-point format of .NET rounds like the hand-written `sprintf` rounding of F33, which is removed for that reason (F151).

## Audit round 3, WP30 additions (F152-F158)

- `OncologyAnalyzer_ArribaOutput_Tests.OutputFiles_EqualArriba`: seven further whole-program cases. 5000141, 5000259, 5000285, 5000424, 5000430 and 5000457 have exons that occur twice, overlap or touch, versions of transcript identifiers (F152, F153), `-G` (F154) and irregular domain files (F155); 6000238 has a read that only the 80-bit rounding of `filter_mismatches` discards (F139).
  The lines counted by `GetRetainedProteinDomains_WithPredictedStrands_EqualsArriba` and `ResolveFusionTranscripts_WithPredictedStrands_EqualsArriba` grow from 731 to 809 and from 77 to 92, without a line that differs; the first leaves out domain files with `gene_id=;`, which belong to a region of the sample.
- `GtfFeatureNames_*`, `BuildFusionGeneAnnotation_OtherGtfFeatureNames` (F154): 15 texts and 50 000 random ones (checksum) through the executed `parse_gtf_features`.
- `BuildFusionGeneAnnotation_GtfAttribute_IsTheFirstWhoseNameEndsWithTheTag` and the same test of `OncologyAnalyzer_StarFusionPredict_Tests`: `gene_name ""; ref_gene_name "REF"` is empty for Arriba and `REF` for STAR-Fusion (F156).
- `LoadProteinDomains_Line_IsReadAsText`, `LoadProteinDomains_Records_FirstAttributeWithTheEndingCounts` (F155).
- New class `OncologyAnalyzer_FusionScripts_Tests` (F157, F158; oracles = the unmodified scripts, `fusion_scripts_oracle.jsonl.gz`, made by `fusion_scripts_oracle.py`, 16 cases of each kind): `ExonNumbersAndVcf_EqualTheScripts`, `VirusExpression_EqualsTheScript`, `SupportingAlignments_EqualTheScript`, `StarFusionByCell_EqualsTheScript`; `AnnotateArribaExonNumbers_ComparesPositionsAsNumbers` (deviation 20),
  `ArribaOutputLines_AreTheLinesOfTheFile`, `FusionsOfCells_FromCalls_EqualThoseOfTheTable`, `InvalidInput_Throws`, `VirusExpression_RelatedStrains_EqualTheScript`, `VirusExpression_DefaultsOfTheScript`.

Sensitivity: 17 single changes (one round), among them the formula of before F139. 14 were found at once. Not found: a percent code at the end of a domain name, the last word of a viral read, and the order of two viruses with the same expression. Tests with the output of the executed originals were added for them
(`LoadProteinDomains_Line_IsReadAsText`, `VirusExpression_RelatedStrains_EqualTheScript`); they find all three.

## Audit round 4, WP33 additions (F173, F175, F177 to F179)

- `SequenceIO_Sam_Tests.ReadSamAndParseSam_SecondEnumeration_ThrowsInsteadOfLosingRecords` and `OncologyAnalyzer_FusionScripts_Tests.AlignmentsOfAReader_AreRefusedAfterTheCaller_AndServeAllStepsAsAList` (F173): the records of a reader passed to `RunArriba` and then to `QuantifyArribaVirusExpression`
  or `GetArribaSupportingAlignments`. The first step gives its results, the second throws `InvalidOperationException`; with `ToList()` every step gives the stored results of the executed scripts.
- `StarFusionByCell_EqualsTheScript`, `FusionsOfCells_FromCalls_EqualThoseOfTheTable` (F177): the abridged table by cell against `starF_partition_final_by_sc.pl` followed by `util/column_exclusions.pl`, 16 cases (key `abridged` of `fusion_scripts_oracle.jsonl.gz`).
- `VirusExpression_OptionsOutOfRange_AreRefused` (F175): contract; the limits themselves are those of `quantify_virus_expression.sh`.
- `OncologyAnalyzer_StarFusionOutput_Tests.ReadPfamDomainTable_CountsTheColumnsAsPerlDoes` (F178): lines with empty fields at the end or at the start, read by the executed `parse_pfam`.
- `OncologyAnalyzer_MatchKnownFusions_Tests.MatchKnownFusions_Arriba*` (F179): see ONCO-FUSION-002.

Sensitivity: 12 single changes (one round) in the code of WP33 on the fusion side, among them the second enumeration that gives no records, the cDNA without the base at the junction and the columns counted with empty fields at the end. All 12 were found.

## Audit round 5, WP35 additions (A5-2)

- `ResolveFusionTranscripts`, `GetRetainedProteinDomains` and `AnnotateRetainedProteinDomains` for the events and rows of `RunArriba`: see ONCO-FUSION-003. `ResolveFusionTranscripts_WithPredictedStrands_EqualsArriba` is replaced by `OncologyAnalyzer_ArribaEventTranscripts_Tests.ResolveFusionTranscripts_ArribaEvent_HasTheSitesStrandsAndIsoformsOfArriba`.

## Audit round 5, WP36 additions (A4-7): property, fuzz and metamorphic tests

All of them are heavy-tier tests (`Category=Property`, `Fuzzing`, `Metamorphic`). The fuzz tests have fixed seeds; the FsCheck properties draw new seeds in every run and report the one that fails. The invariants were read in the source of the original or in the documentation of the method, and were tried once with ten times the cases given here.

| Tests | Invariant | Cases |
|-------|-----------|-------|
| `OncologyArribaProperties.RunArriba_EveryStage_OnlyDiscardsOrOnlyRecovers`, `RunArriba_AllFiltersDisabled_DiscardsNothing`, `RunArriba_TableAndTranscripts_BelongToTheEvents` | a stage of the chain only discards or only recovers; without filters nothing is discarded (some stages of Arriba count incompletely and are left out of the comparison of the counts); the rows, sites and transcripts of the table are those of the events | the 56 stored inputs of `ArribaPipelineOracle`; 2 796 rows |
| `ArribaFilters_RandomEvents_OnlyDiscardAndChangeNothingInASecondPass`, `MergeAdjacentFusions_RandomEvents_KeepsOrAddsSplitReads`, `ArribaThresholds_StricterValues_KeepASubset`, `FilterArribaMismappers_LowerFraction_DiscardsAtLeastTheSameEvents`, `SelectMostSupportedBreakpoints_RandomEvents_KeepsTheBestOfEveryPair`, `IsArribaHomolog_CopiesOfAGene_AreFoundInAnyOrderOnBothStrands`, `ParseArribaBlacklistItem_Ranges_AreReadWithAndWithoutChr` | second pass without effect; a structural variant recovers exactly the six filters named in `recover_genomic_support`; stricter threshold, fewer events; best pair of breakpoints | 300 or 400 each; the mismapper test has stored inputs |
| `OncologyArribaMetamorphicTests`: `RunArriba_ContigsWithAndWithoutChr_…`, `RunArriba_ReadsInAnotherOrder_…`, `RunArriba_FurtherContigWithoutReads_…`, `ArribaFiltersOfSingleEvents_OtherOrderAndCoordinates_…`, `ParseArribaGenomicBreakpoints_SidesExchanged_…`, `MarkArribaGenomicSupport_VariantsInAnotherOrderAndCoordinatesShifted_…`, `PredictStarFusionCandidates_ReadsInAnotherOrder_…` | the same rows, filters, support or candidates | stored inputs; random events |
| `OncologyStarFusionProperties`: `PredictStarFusionCandidates_PartsOfFiles_AreSortedUniqueAndCounted`, `WriteStarFusionOutput_AbridgedAndByCell_AreThePartsOfTheWholeTable` | order by score and breakpoints (`STAR-Fusion.predict`), uniqueness and read counts of the candidates; the abridged table and the table by cell are parts of the whole one | 300, 200 |
| `OncologyArribaFuzzTests` (7 tests), `StarFusionChain_DamagedJunctions_…`, `WriteStarFusionOutputByCell_DamagedTable_…` | damaged annotation, alignments, lists, tables and positions give a complete result or the documented exception | 150 to 3 000 each |

Sensitivity: 16 single changes in the library for the units ONCO-SIG-001, ONCO-SIG-002 and ONCO-FUSION-001 to 003, tested with the 172 heavy-tier cases of WP36 alone; 11 were found at once. Three more needed a stronger assertion: the filters that `recover_genomic_support` brings back, the order of candidates with the same score, and a channel that occurs twice in a signature matrix. With them all three are found. The other two undo F190 and F193: such input is too rare for the number of cases here, and only the unit tests find them. It was not checked which of the changes the unit tests find as well.

## Review 2026-12 (B23 WP37, A6-1, A6-3)

- F195: `PredictStarFusionCandidates_ReferenceCallbackFails_Throws` and `PredictStarFusionCodingEffects_InvalidArguments_Throw` also use a callback that throws `KeyNotFoundException`, as `IndexedFasta.Fetch` does for an unknown contig: `ArgumentException`. Both assertions failed before the change.
- A6-3 is a text: `IsMarginalReadThrough` was already equal to the original, which looks at one breakpoint only.
