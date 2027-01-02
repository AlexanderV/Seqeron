# Test Specification: ASSEMBLY-COVER-001

**Test Unit ID:** ASSEMBLY-COVER-001
**Area:** Assembly
**Algorithm:** Coverage (Depth) Calculation — per-base sequencing depth over a reference
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-25

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Illumina — Sequencing Coverage for NGS Experiments | 2 | https://sapac.illumina.com/science/technology/next-generation-sequencing/plan-experiments/coverage.html | 2026-06-13 |
| 2 | Cook, D.E. — Calculate Depth and Breadth of Coverage From a bam File | 3 | https://www.danielecook.com/calculate-depth-and-breadth-of-coverage-from-a-bam-file/ | 2026-06-13 |
| 3 | Metagenomics Wiki — SAMtools: get breadth of coverage | 3 | https://www.metagenomics.wiki/tools/samtools/breadth-of-coverage | 2026-06-13 |
| 4 | Daley et al. (2020) — Predicting Bases for Sufficient Coverage (PMC7398442) | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC7398442/ | 2026-06-13 |
| 5 | Lander & Waterman (1988) Genomics 3:231-239 | 1 | https://doi.org/10.1016/0888-7543(88)90007-9 | 2026-06-13 (restatement) |
| 6 | Bowtie 2 MANUAL (`--end-to-end`, `--nofw/--norc`, default reporting) | 2 | https://raw.githubusercontent.com/BenLangmead/bowtie2/master/MANUAL.markdown | 2026-11-25 |
| 7 | Bowtie 2 `unique.h` (BowtieMapq2) | 2 | https://raw.githubusercontent.com/BenLangmead/bowtie2/master/unique.h | 2026-11-25 |
| 8 | samtools-depth(1) | 2 | https://raw.githubusercontent.com/samtools/samtools/develop/doc/samtools-depth.1 | 2026-11-25 |
| 9 | pysam 0.24.1 `samtools depth -a [-Q 2]` (numeric oracle) | 2 | Evidence §2026-11-25 | 2026-11-25 |

### 1.2 Key Evidence Points

1. Per-base depth at a reference position = the number of reads covering / mapping to that position — Metagenomics Wiki [3]; Cook [2].
2. Average depth (coverage) = sum of per-base depths / genome size; also expressible as C = LN/G — Cook [2]; Illumina [1].
3. Breadth of coverage = fraction of reference bases covered by at least one read — Metagenomics Wiki [3]; Cook [2].
4. Under Lander-Waterman uniform-Poisson placement, P(base uncovered) = e^−c and breadth = 1 − e^−c — Lander & Waterman [5]; PMC7398442 [4].
5. Default aligner placement is end-to-end (no soft clipping), on both strands, one reported alignment per read; equal-best multi-locus reads get MAPQ ≤ 1 — [6][7]; samtools depth counts each primary record over its aligned span, `-Q` filters MAPQ — [8].

### 1.3 Documented Corner Cases

- Position with zero overlapping reads → depth 0 (does not count toward breadth) [2][3].
- Read extending past reference end → cannot align end-to-end (Bowtie 2 default, no soft clipping) [6]; contributes 0 (M4).
- No reads aligned → all per-base depths 0; average depth 0; breadth 0 [2][3].

### 1.4 Known Failure Modes / Pitfalls

1. Treating coverage as a single scalar rather than a per-position array hides uneven coverage — Metagenomics Wiki [3].
2. Lander-Waterman uniform-Poisson expectation is only a modeling caveat; the per-base depth array itself is exact regardless of placement uniformity — PMC7398442 [4].

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CalculateCoverage(string reference, IReadOnlyList<string> reads, int minOverlap = 20)` | SequenceAssembler | Canonical | Returns `int[]` of length `reference.Length`; element i = number of placed reads spanning position i. Both strands (Bowtie 2/BWA default; = 5-arg overload with `includeReverseComplement: true`); forward-only via `includeReverseComplement: false`. |
| `CalculateCoverage(reference, reads, minOverlap, bool includeReverseComplement, bool excludeMultiMapped = false)` | SequenceAssembler | Canonical | Both strands / multi-mapping filter. Placement delegates to `ApproximateMatcher.FindBestMatch` / `FindWithMismatches`. |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Returned array length = `reference.Length`. | Yes | Per-base depth defined per reference position [3]. |
| INV-2 | Every element ≥ 0. | Yes | Depth is a count of reads [2][3]. |
| INV-3 | Σ(depth) = Σ over placed reads of (overlap length with reference). | Yes | Σ per-base depths = total bases mapped [2]. |
| INV-4 | A read placed at pos p (length L) increments exactly positions [p, p+L) ⊆ [0, refLen). | Yes | Per-base depth = reads spanning the position [3][8]; end-to-end placement [6]. |
| INV-5 | A read that fails to place (best match < minOverlap) contributes 0 everywhere. | Yes | Unaligned reads add no depth [2][3]. |
| INV-6 | Breadth = #{i : depth[i] ≥ 1} / refLen ∈ [0,1]; average = Σ(depth)/refLen. | Yes | Breadth and average-depth definitions [2][3]. |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Worked dataset depth array | ref `ACGTTGCAAT`, reads `ACGTT`/`TTGCA`/`GCAAT` (unique, place at 0/3/5), minOverlap 5 | `[1,1,1,2,2,2,2,2,1,1]` | Per-base depth = reads spanning position [3]; Evidence dataset |
| M2 | Array length = reference length | Any reference, any reads | `result.Length == reference.Length` | INV-1 [3] |
| M3 | Single read overlap interval | ref len 10, one read `AAAAA` at pos 2, minOverlap 5 | depth 1 on [2,7), 0 elsewhere | INV-4 [3] |
| M4 | Read longer than reference | ref len 4 `AAAA`, one read `AAAAAA` (len 6), minOverlap 4 | all-zero array; read cannot align end-to-end | INV-4/INV-5 boundary [3][6] |
| M5 | Unmatched read contributes 0 | ref `AAAAAAAAAA`, read `GGGGG`, minOverlap 5 | all-zero array | INV-5 [2][3] |
| M6 | Empty reads list | ref `AAAAAAAAAA`, no reads | all-zero array length 10 | INV-5 / no aligned reads → 0 depth [2][3] |
| M7 | Average depth from array | M1 dataset | Σ=15, average = 15/10 = 1.5 | Average = Σ depth / genome size [2] |
| M8 | Breadth from array | M1 dataset | #covered = 10, breadth = 10/10 = 1.0 | Breadth = covered bases / refLen [3] |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Partial coverage breadth | ref len 10, one read `AAAAA` at pos 0 | depth `[1,1,1,1,1,0,0,0,0,0]`; breadth 0.5; average 0.5 | Uneven coverage; breadth < 1 [2][3] |
| S2 | All elements non-negative | M1 dataset | every element ≥ 0 | INV-2 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Case-insensitive placement | ref `AAAAAAAAAA`, read `aaaaa` minOverlap 5 | maps; depth 1 over its interval | Implementation upper-cases both sides |

### 4.4 Placement tests (2026-11-25, samtools depth oracle [8][9])

| ID | Test Case | Expected | Evidence | Test |
|----|-----------|----------|----------|------|
| P1 | Reverse-strand read `TTGACC` on `ACGGTCAATGCC`, minOverlap 6 | 3-arg default and `includeReverseComplement: true` → `[0,0,1,1,1,1,1,1,0,0,0,0]`; explicit `includeReverseComplement: false` → all 0; + `GGTCAA` lower/upper → 2× (pysam `samtools depth -a` oracle) | [6][9] | `CalculateCoverage_ReverseStrandRead_PlacedOnlyWhenBothStrandsSearched`; MCP `CalculateCoverage_StrandAndMultiMapOptions_DelegateToCore` (default both strands; `excludeMultiMapped` on both strands → all 0, forward-only → `[0,0,1,1,1,1,1,0,0,0]`) |
| P2 | RC strictly better (`TTTCC` on `GGGAAACCC`) | `[0,1,1,1,1,1,0,0,0]` | [6][9] | `CalculateCoverage_ReverseComplementStrictlyBetter_IsChosen` |
| P3 | Multi-mapped reads counted once / excluded | see Evidence table | [6][7][8][9] | `CalculateCoverage_MultiMappedRead_CountedOnceOrExcluded` |
| P4 | Reverse palindrome `ACGT` both strands same span = 1 locus | `[0,0,1,1,1,1,0,0]` | [7][9] | `CalculateCoverage_ReversePalindrome_BothStrandsSameSpan_IsUnique` |
| P5 | Mismatch tolerance = length − Hamming ≥ minOverlap | `AGCTCT`: 5 → [4,10); 6 → 0 | [9] | `CalculateCoverage_MismatchedRead_PlacedWhenMatchesReachMinOverlap` |
| P6 | minOverlap < 1 throws (0, −3) | `ArgumentOutOfRangeException` | zero matches ≠ alignment | `CalculateCoverage_MinOverlapBelowOne_Throws` |
| P7 | Null read element | `ArgumentException` | validation | `CalculateCoverage_NullReadElement_ThrowsArgumentException` |
| P8 | 2000 random cases, both flags | equals brute-force oracle (port of the samtools-checked Python oracle) | [9] | Fuzzing `CalculateCoverage_BothStrandsAndMultiMapping_MatchBruteForceOracle` |
| P9 | MCP delegation of options + validation | as P1/P3/P6 | — | Mcp `CalculateCoverage_StrandAndMultiMapOptions_DelegateToCore` |

---

### 4.5 Mapping-quality and base-quality filters (R1-WP6, A6-2 / A6-4) — `SequenceAssembler_CalculateCoverage_MapqQuality_Tests`

Oracles: verbatim bowtie2 `unique.h` `BowtieMapq2` harness; pysam `samtools depth -a -Q -q` over a SAM with the BowtieMapq2 MAPQ and QUAL (Evidence 2026-12).

| Test | What it locks |
|------|---------------|
| `BowtieMinScore_IsTruncatedLinearFunction` (5) | `(int)(−0.6f + −0.6f·L)`: −1, −3, −12, −30, −60 |
| `BowtieMapq2_KnownValues` (10) | harness values, incl. `(−6, none, 50) = 40` (`(double)0.8f`) |
| `BowtieMapq2_MatchesVerbatimBowtie2Harness_OnGrid` | 10 584 grid points, 25 read lengths |
| `BowtieMapq2_EqualBestAndSecondBest_IsAtMostOne` | tie ⇒ MAPQ ≤ 1 for L = 1…150 (basis of `excludeMultiMapped` = `-Q 2` for ties) |
| `CalculateCoverage_MinMapq_DropsTiedReads_LikeSamtoolsDepthQ` | `-Q 2` / `-Q 1` on the multi-mapping dataset |
| `CalculateCoverage_MinMapq_UsesBaseQualityForMismatchPenalty` | Q10 mismatch → penalty 3 → MAPQ 40; constant Q40 → penalty 6 → MAPQ 23 |
| `CalculateCoverage_MinMapqZero_IsLegacyBehaviour` | minMapq 0 = unchanged |
| `CalculateCoverage_ExcludeMultiMapped_IsTheTieSubsetOfMinMapqTwo` | shorthand vs `-Q 2` |
| `CalculateCoverage_MinBaseQuality_SkipsBasesBelowThreshold_Strictly` | `-q 10` keeps Q10, `-q 11` drops it |
| `CalculateCoverage_MinBaseQuality_ReverseStrandQualitiesAreReversed` | SAM QUAL reversal |
| `CalculateCoverage_MinBaseQuality_Phred64_AndCanonicalDecoding` | offset 64 via `QualitySequence` |
| `CalculateCoverage_QualitiesWithoutFilter_DoNotChangeDepth` | no filter ⇒ qualities ignored |
| `CalculateCoverage_InvalidMapqAndQualityArguments_Throw` | validation |
| `CalculateCoverage_MatchesPysamSamtoolsDepth` (636 cases) | full oracle |
| MCP `CalculateCoverage_MapqAndBaseQualityOptions_DelegateToCore` | wrapper delegation |

### 4.6 Gapped / local placement, seed index, difference array (R1-WP20, A6-3 / A6-5) — `SequenceAssembler_CalculateCoverage_Gapped_Tests`

| Test | Locks |
|------|-------|
| `SeedIndex_MinHammingPlacement_IsIdenticalToExhaustiveScan_5000Cases` | seed index == exhaustive scan (min-Hamming path; asserts > 5000 placements went through the index) |
| `SeedIndex_BowtieScorePlacement_IsIdenticalToExhaustiveScan_3000Cases` | same for the Bowtie score path (`minMapq` > 0, qualities, N, repeats, `excludeMultiMapped`) |
| `SeedIndex_GappedEndToEndPlacement_IsIdenticalToExhaustiveDp_2000Cases` | seed windows == full-reference DP for the gapped model (coverage and `AlignRead` result: position, CIGAR, score, second best, MAPQ) |
| `GappedPlacement_WithGapsDisabled_EqualsUngappedBowtieModel_1500Cases` | gapped DP with unaffordable gaps == the ungapped Bowtie score model |
| `AlignRead_ReadGap_IsADeletionWithAffineCost`, `AlignRead_ReferenceGap_IsAnInsertionWithAffineCost` | `--rdg 5,3` / `--rfg 5,3`: 5 + 3n |
| `CalculateCoverage_Gapped_DeletionColumnsNeedIncludeDeletions_LikeSamtoolsJ`, `..._InsertionAddsNoReferenceColumn` | `samtools depth` D / I semantics |
| `AlignRead_GapBarrier_ForbidsGapsNearReadEnds` | `--gbar` |
| `AlignRead_LocalMode_SoftClipsTheJunkEnds`, `AlignRead_EndToEnd_DoesNotClip_SoJunkEndsFailTheScoreFloor` | `--local` (`--ma 2`, `--score-min G,20,8`) vs `--end-to-end` |
| `BowtieMapq2_LocalTable_KnownValues` (9), `BowtieMapq2_EndToEndOverload_EqualsTheThreeArgumentForm` | `unique.h` local table; overload consistency |
| `ReadPlacementOptions_Validate_RejectsNonsense` (5), `BowtieFunction_ParsesAndTruncates` (5), `BowtieFunction_Parse_RejectsMalformed` (3) | option validation, `--score-min` function |
| `CalculateCoverage_Gapped_MatchesPysamSamtoolsDepthAndIndependentDp` | 1000 oracle cases (embedded `gapped_cover_oracle.jsonl.gz`): score, strand, CIGAR, second best, MAPQ and pysam `samtools depth -a [-J] [-Q] [-q]` depth; asserts ≥ 200 gapped and ≥ 150 local placements |
| `GenerateGappedOracleInput` (Explicit) | regenerates the oracle input |
| Fuzz: `CalculateCoverage_GappedAndLocal_DegenerateInputs_NeverThrowOrOverrun`, `..._RandomReads_DepthNeverExceedsReadsAndSpansStayInReference` | no exception / out-of-range for degenerate and random inputs |
| MCP: `CalculateCoverage_GappedPlacementModes_DelegateToCore` | `placementMode`, gap penalties, `scoreMin`, `includeDeletions` |

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- Searched `tests/Seqeron/Seqeron.Genomics.Tests/` for `CalculateCoverage` and `SequenceAssembler_*Coverage*`. No existing test file for this method. Sibling assembly units have `SequenceAssembler_MergeContigs_Tests.cs` and `SequenceAssembler_Scaffold_Tests.cs`.
- Implementation present: `SequenceAssembler.CalculateCoverage` in `src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | New unit; no prior test |
| M2 | ❌ Missing | New unit |
| M3 | ❌ Missing | New unit |
| M4 | ❌ Missing | New unit |
| M5 | ❌ Missing | New unit |
| M6 | ❌ Missing | New unit |
| M7 | ❌ Missing | New unit |
| M8 | ❌ Missing | New unit |
| S1 | ❌ Missing | New unit |
| S2 | ❌ Missing | New unit |
| C1 | ❌ Missing | New unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAssembler_CalculateCoverage_Tests.cs` — all cases for this unit.
- **Remove:** none (no prior tests for this method).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `SequenceAssembler_CalculateCoverage_Tests.cs` | Canonical unit tests | 11 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented worked-dataset depth array test | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented array-length invariant test | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented single-read interval test | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented read-longer-than-reference test | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented unmatched-read test | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented empty-reads test | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented average-depth test | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented breadth test | ✅ Done |
| 9 | S1 | ❌ Missing | Implemented partial-coverage test | ✅ Done |
| 10 | S2 | ❌ Missing | Implemented non-negativity test | ✅ Done |
| 11 | C1 | ❌ Missing | Implemented case-insensitive test | ✅ Done |

**Total items:** 11
**✅ Done:** 11 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | `CalculateCoverage_WorkedDataset_ReturnsExpectedDepthArray` |
| M2 | ✅ Covered | `CalculateCoverage_AnyInput_ArrayLengthEqualsReferenceLength` |
| M3 | ✅ Covered | `CalculateCoverage_SingleRead_IncrementsExactInterval` |
| M4 | ✅ Covered | `CalculateCoverage_ReadLongerThanReference_ContributesZero` |
| M5 | ✅ Covered | `CalculateCoverage_UnmatchedRead_ContributesZero` |
| M6 | ✅ Covered | `CalculateCoverage_EmptyReads_ReturnsAllZeroArray` |
| M7 | ✅ Covered | `CalculateCoverage_WorkedDataset_AverageDepthIsOnePointFive` |
| M8 | ✅ Covered | `CalculateCoverage_WorkedDataset_BreadthIsOne` |
| S1 | ✅ Covered | `CalculateCoverage_PartialCoverage_BreadthAndAverageAreHalf` |
| S2 | ✅ Covered | `CalculateCoverage_WorkedDataset_AllDepthsNonNegative` |
| C1 | ✅ Covered | `CalculateCoverage_LowercaseRead_MapsCaseInsensitively` |

**Total in-scope cases:** 11 — **✅ count:** 11

---

## 6. Assumption Register

**Total assumptions:** 1

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Default read placement is ungapped end-to-end (mismatch cost 1; `--score-min` replaced by `minOverlap` matches); tie → forward strand, leftmost (Bowtie 2: pseudo-random). Cross-checked against samtools depth on 2014 cases. The gapped/local model (R1-WP20) is opt-in and oracle-verified on 1000 further cases. | Read placement in all cases |

---

## 7. Open Questions / Decisions

1. Sources define depth given an alignment but not the aligner itself. Decision: test the depth-counting arithmetic (source-defined) using exact-match placements where the repository's best-match scan is unambiguous. Average depth and breadth are derived in tests from the returned per-base array per [2][3].

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

MCP: `AssemblyHelperToolsTests.BowtieMapq2_Binding_MatchesBowtie2Harness` (8 rows), `BowtieMapq2_Schema_ValidatesCorrectly`; `CalculateCoverageTests.CalculateCoverage_NCeilFraction_DropsReadsWithTooManyNs`. Tool-registration contract tests list the new tool names.

## Test inventory (generated by WP30, A18-3)

Current `[Test]`/`[TestCase]`/`[Property]` methods of the test classes that exercise this unit (enumerated by script `scratchpad/specdiff`-style scan; replaces the stale `#region` lists of the pre-WP30 `SequenceAssemblerTests`). Historic names in the audit sections above that no longer exist are the *old* tests recorded for the audit trail.

**`AssemblyCoverageFuzzTests`** (`Fuzzing/AssemblyCoverageFuzzTests.cs`, 21 test methods): `CalculateCoverage_WorkedExample_DocumentedPerBaseDepthMeanBreadth`, `CalculateCoverage_SingleFullLengthRead_DepthOneEverywhere`, `CalculateCoverage_NonOverlappingTiles_DepthOneAcrossPartition`, `CalculateCoverage_NoReads_AllZeroArrayOfReferenceLength`, `CalculateCoverage_NoReads_CallerMeanIsZero_NoDivideByZero`, `CalculateCoverage_ReadsAllBelowMinOverlap_AllZero`, `CalculateCoverage_EmptyReference_ReturnsEmptyArray`, `CalculateCoverage_EmptyReferenceNoReads_EmptyArray_NoCrash`, `CalculateCoverage_EmptyReference_CallerMustGuardZeroLengthDenominator`, `CalculateCoverage_SingleInteriorRead_DepthOneOverSpanZeroElsewhere`, `CalculateCoverage_SingleReadAtReferenceEnd_NoIndexOutOfRange`, `CalculateCoverage_SingleReadLongerThanReference_AllZeroNoOverrun`, `CalculateCoverage_SingleReadBelowMinOverlap_AllZero`, `CalculateCoverage_SingleLowercaseRead_PlacesCaseInsensitively`, `CalculateCoverage_NullReference_Throws`, `CalculateCoverage_NullReads_Throws`, `CalculateCoverage_FuzzedBoundaryShapes_NeverThrows_WellFormed`, `CalculateCoverage_ExactSubstringReads_MatchesExactOracle`, `CalculateCoverage_BothStrandsAndMultiMapping_MatchBruteForceOracle`, `CalculateCoverage_GappedAndLocal_DegenerateInputs_NeverThrowOrOverrun`, `CalculateCoverage_GappedAndLocal_RandomReads_DepthNeverExceedsReadsAndSpansStayInReference`

**`SequenceAssembler_CalculateCoverage_Gapped_Tests`** (`Unit/Alignment/SequenceAssembler_CalculateCoverage_Gapped_Tests.cs`, 18 test methods): `SeedIndex_MinHammingPlacement_IsIdenticalToExhaustiveScan_5000Cases`, `SeedIndex_BowtieScorePlacement_IsIdenticalToExhaustiveScan_3000Cases`, `SeedIndex_GappedEndToEndPlacement_IsIdenticalToExhaustiveDp_2000Cases`, `GappedPlacement_WithGapsDisabled_EqualsUngappedBowtieModel_1500Cases`, `AlignRead_ReadGap_IsADeletionWithAffineCost`, `AlignRead_ReferenceGap_IsAnInsertionWithAffineCost`, `CalculateCoverage_Gapped_DeletionColumnsNeedIncludeDeletions_LikeSamtoolsJ`, `CalculateCoverage_Gapped_InsertionAddsNoReferenceColumn`, `AlignRead_GapBarrier_ForbidsGapsNearReadEnds`, `AlignRead_LocalMode_SoftClipsTheJunkEnds`, `AlignRead_EndToEnd_DoesNotClip_SoJunkEndsFailTheScoreFloor`, `BowtieMapq2_LocalTable_KnownValues`, `BowtieMapq2_EndToEndOverload_EqualsTheThreeArgumentForm`, `ReadPlacementOptions_Validate_RejectsNonsense`, `BowtieFunction_ParsesAndTruncates`, `BowtieFunction_Parse_RejectsMalformed`, `CalculateCoverage_Gapped_MatchesPysamSamtoolsDepthAndIndependentDp`, `GenerateGappedOracleInput`

**`SequenceAssembler_CalculateCoverage_MapqQuality_Tests`** (`Unit/Alignment/SequenceAssembler_CalculateCoverage_MapqQuality_Tests.cs`, 14 test methods): `BowtieMinScore_IsTruncatedLinearFunction`, `BowtieMapq2_KnownValues`, `BowtieMapq2_MatchesVerbatimBowtie2Harness_OnGrid`, `BowtieMapq2_EqualBestAndSecondBest_IsAtMostOne`, `CalculateCoverage_MinMapq_DropsTiedReads_LikeSamtoolsDepthQ`, `CalculateCoverage_MinMapq_UsesBaseQualityForMismatchPenalty`, `CalculateCoverage_MinMapqZero_IsLegacyBehaviour`, `CalculateCoverage_ExcludeMultiMapped_IsTheTieSubsetOfMinMapqTwo`, `CalculateCoverage_MinBaseQuality_SkipsBasesBelowThreshold_Strictly`, `CalculateCoverage_MinBaseQuality_ReverseStrandQualitiesAreReversed`, `CalculateCoverage_MinBaseQuality_Phred64_AndCanonicalDecoding`, `CalculateCoverage_QualitiesWithoutFilter_DoNotChangeDepth`, `CalculateCoverage_InvalidMapqAndQualityArguments_Throw`, `CalculateCoverage_MatchesPysamSamtoolsDepth`

**`SequenceAssembler_CalculateCoverage_Tests`** (`Unit/Alignment/SequenceAssembler_CalculateCoverage_Tests.cs`, 21 test methods): `CalculateCoverage_WorkedDataset_ReturnsExpectedDepthArray`, `CalculateCoverage_AnyInput_ArrayLengthEqualsReferenceLength`, `CalculateCoverage_SingleRead_IncrementsExactInterval`, `CalculateCoverage_ReadLongerThanReference_ContributesZero`, `CalculateCoverage_UnmatchedRead_ContributesZero`, `CalculateCoverage_EmptyReads_ReturnsAllZeroArray`, `CalculateCoverage_WorkedDataset_AverageDepthIsOnePointFive`, `CalculateCoverage_WorkedDataset_BreadthIsOne`, `CalculateCoverage_PartialCoverage_BreadthAndAverageAreHalf`, `CalculateCoverage_WorkedDataset_AllDepthsNonNegative`, `CalculateCoverage_LowercaseRead_MapsCaseInsensitively`, `CalculateCoverage_EmptyReference_ReturnsEmptyArray`, `CalculateCoverage_NullReference_ThrowsArgumentNullException`, `CalculateCoverage_NullReads_ThrowsArgumentNullException`, `CalculateCoverage_ReverseStrandRead_PlacedOnlyWhenBothStrandsSearched`, `CalculateCoverage_ReverseComplementStrictlyBetter_IsChosen`, `CalculateCoverage_MultiMappedRead_CountedOnceOrExcluded`, `CalculateCoverage_ReversePalindrome_BothStrandsSameSpan_IsUnique`, `CalculateCoverage_MismatchedRead_PlacedWhenMatchesReachMinOverlap`, `CalculateCoverage_MinOverlapBelowOne_Throws`, `CalculateCoverage_NullReadElement_ThrowsArgumentException`

## R2-WP6 tests (2026-12-04)

A19-20 `SequenceAssembler_BowtieMapqLocal_R2WP6_Tests.BowtieMapq2_LocalMode_MatchesUniqueHGrid`: 8200 (best, second-best | none, scMin, perfect) grid points with every threshold fraction +-1 (`TestData/Assembly/bowtie2_local_mapq_oracle.jsonl.gz`, 30 distinct local MAPQ values), expected values from `tools/review/oracles/B10/bowtie2_local_mapq_oracle.py` (strict transliteration generated from the fetched `unique.h` text, `(double)0.8f` literals rounded to float32).


## R3-WP2 addendum — F343 (A20-5) — `CalculateCoverage` default placement = Bowtie 2 gapped end-to-end

Tests: SequenceAssembler_CalculateCoverage_Tests.CalculateCoverage_DefaultPlacement_IsBowtie2GappedEndToEnd_UngappedStaysExplicit; MCP CalculateCoverage_DefaultPlacementMode_IsGappedEndToEnd_UngappedIsExplicit.


## R4-WP10 tests (2026-12-05): Bowtie 2 heuristic search and paired-end (F570-F573)

`SequenceAssembler_Bowtie2Heuristic_R4WP10_Tests`: `RandomSource_MatchesRandomSourceH`, `ReadSeed_MatchesGenRandSeed`, `Heuristic_MatchesIndependentTranscription_OnAllCases` (220 cases, oracle `bowtie2_heuristic_oracle.py`), `Heuristic_AgreesWithExhaustiveModel_OnSimulatedReads` (same score >= 90 %; measured 158/158, position 151/158), `Heuristic_IsDeterministicPerReadName_AndUnalignedWhenNoSeedHits`, `HeuristicOptions_AreValidated`. `SequenceAssembler_Bowtie2Paired_R4WP10_Tests`: `AlignReadPair_MatchesIndependentTranscription_OnAllCases` (180 pairs: concordant / discordant / unpaired / unaligned; positions, CIGARs, scores, pair MAPQ, second-best pair, TLEN, XS), `AlignReadPair_ConcordantFlagsAndTemplateLength` (FLAG 99/147, TLEN +-300, `-X 200` -> discordant), `AlignReadPair_RequiresHeuristicOption_AndValidatesPolicy`. MCP: `AssemblyToolsR4Wp10Tests` (`align_read` heuristic option, `align_read_pair`, argument validation). Documented limitation: the exhaustive model stays the default (no Bowtie 2 binary to compare with).

## R4-WP14 tests (2026-12-05): Bowtie 2 heuristic - oneMmSearch order / N, end-to-end SSE backtrace ties, per-backtrace reseed (F654-F656)

`SequenceAssembler_Bowtie2Ties_R4WP14_Tests`: `Heuristic_RepeatGaps_MatchesOracle_EndToEndTieRule` (`nextAlignment` candidate order, single-path backtrace, core diagonals; 150 reads across homopolymer / di- / trinucleotide repeats, `bowtie2_ties_oracle.jsonl.gz`), `Heuristic_OneMismatchNeighbours_MatchesOracle_OrderAndNRule` (140 reads with many 1-mismatch neighbours, 27 with one N, `bowtie2_onemm_oracle.jsonl.gz`), `Heuristic_SingleNRead_AlignsThroughTheOneMismatchSearch` (hand: unique 36 bp read with one N aligns `36M` at score -1). Re-frozen data of the existing classes: `Heuristic_MatchesIndependentTranscription_OnAllCases` (220 reads, one N in 12 %) and `AlignReadPair_MatchesIndependentTranscription_OnAllCases` (180 pairs), regenerated with the extended oracle. Existing `AssemblyBowtie2HeuristicFuzzTests` (well-formed alignments for degenerate inputs, including reads with N) green. MCP: `align_read` / `align_read_pair` unchanged signatures.
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R4-WP14).

## R5-WP1 tests (2026-12-05): Bowtie 2 `--local` heuristic (reads and pairs), default `ungappedAlign`, redundancy cells, paired streaks and entry tightening (F660-F669)

`SequenceAssembler_Bowtie2Local_R5WP1_Tests` (oracle `tools/review/oracles/B10/bowtie2_heuristic_oracle.py`, independent transcription of `aligner_sw.cpp`, `aligner_swsse_loc_u8/i16.cpp`, `aligner_sw_driver.cpp`, `aligner_seed.cpp`, `aligner_result.cpp`): `LocalHeuristic_SimulatedReads_MatchOracle_PositionCigarScoreSecondBestMapq` (220 reads, 161 aligned, 144 soft-clipped; `bowtie2_local_oracle.jsonl.gz`), `LocalHeuristic_RepeatGapsWithSoftClips_MatchOracle_DominationStartCellAndTieRules` (150 reads over repeat genomes with gaps and adapters; `bowtie2_local_ties_oracle.jsonl.gz`), `LocalHeuristic_OneMismatchNeighbours_MatchOracle_LegalLocalRuleAndOrder` (140 reads, 22 with one N; `bowtie2_local_onemm_oracle.jsonl.gz`), `LocalHeuristic_LongReads_MatchOracle_EightBitSaturationSelectsTheSixteenBitKernel` (130 reads of 125-170 bases, 96 saturating DPs; `bowtie2_local_sat_oracle.jsonl.gz`), `Ungapped_DefaultOfBowtie2_SeedDiagonalWithoutDp_MatchesOracle_EndToEndAndLocal` (160 reads, 70 local, 26 `--no-ungapped`, `--rdg/--rfg 100,50`; `bowtie2_ungapped_oracle.jsonl.gz`), `AlignReadPair_ExactCopiesBeyondTheFragmentWindow_MatchOracle_EndToEndFailStreakAndMateStreak` (130 pairs; `bowtie2_pairs_ee_oracle.jsonl.gz`), hand cases `LocalHeuristic_OligoWithAdapters_IsSoftClippedAndScoredWithMatchBonus` (10S60M10S, score 120), `LocalHeuristic_ExactReadScoresLengthTimesMatchBonus_AndMapqIsTheLocalTable` (100, MAPQ 44), `LocalHeuristic_ReadBelowTheScoreFilter_IsUnaligned`, `LocalHeuristic_IsDeterministicPerReadName`, `LocalHeuristic_SeedPolicyDefaultsToTheLocalPreset_AndExplicitValuesWin` (`-L 20`, interval 8 vs 12 at 100 bases), `AlignReadPair_Local_MatchesOracle_SoftClippedMatesTlenAndPairMapq` (130 pairs with adapters, 105 concordant, TLEN over the soft-clipped coordinates, local pair MAPQ; `bowtie2_pairs_local_oracle.jsonl.gz`), `LocalHeuristic_AgreesWithExhaustiveLocalModel_OnSimulatedReads_AndNeverExceedsIt`, `LocalGapBound_UsesTheMatchBonus_ScoringCpp` (14 gaps local at 50 bases, 8 end-to-end). Updated, not weakened: `HeuristicOptions_AreValidated` (local + heuristic is now accepted, ungapped + heuristic still refused). Fuzz `AssemblyBowtie2LocalFuzzTests`: `AlignRead_LocalHeuristic_RandomAndDegenerateInputs_AreWellFormed` (300 random / IUPAC / N / lower-case inputs: CIGAR consumes the read including soft clips, span, the reported score equals the recomputed score of the CIGAR), `AlignRead_LocalHeuristic_AdapterReads_NeverBeatTheExhaustiveLocalOptimum`, `AlignRead_UngappedPathOptions_RandomInputs_AreWellFormed_AndNoUngappedIsStillAligned`. Re-frozen: `bowtie2_onemm_oracle.jsonl.gz` (the ungapped default changes 1 of 140 reads), `bowtie2_pairs_oracle.jsonl.gz` (the entry tightening of `extendSeedsPaired` changes 2 of 180 pairs); `bowtie2_heuristic_oracle.jsonl.gz`, `bowtie2_ties_oracle.jsonl.gz` regenerate byte-identical. MCP: `AssemblyToolsR5Wp1Tests` (`align_read` with `placementMode: "local", heuristic: true`; `seedLength` / `seedIntervalCoefficient` options), `AssemblyToolsR4Wp10Tests` updated (local + heuristic accepted).
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R5-WP1).

**Not done (exact):** the checkpointed backtrace for reads of 2000+ bases; the unpaired-mate alignment of `AlignReadPair`; the `Heuristic` default flip (needs the real binary).

## R7-WP3 tests (2026-12-05): `--n-ceil` forms and `--ignore-quals` (F724-F726)

`SequenceAssembler_Bowtie2NCeil_R7WP3_Tests`: `NCeilForms_AndIgnoreQuals_MatchOracle` (150 cases of `bowtie2_heuristic_oracle.py gen_nceil`: 16 function forms, 60 `--ignore-quals`), `ParseNCeil_FollowsArgNCeil` (6 forms), `ParseNCeil_RejectsTooManyOrBadTokens`, `NCeilValue_Linear015_IsTruncatedProduct`, `NCeilValue_ClampsAtZero_AndConstantIgnoresLength`, `IgnoreQualities_MakesEveryMismatchCostTheMaximumPenalty` (Q2 mismatch -2 against -6).


## R8-WP2 tests (2026-12-09): pair with one filtered mate, `sameRead` (F740-F742)

`SequenceAssembler_Bowtie2FilteredMate_R8WP2_Tests`: `AlignReadPair_FilteredMate_MatchesIndependentTranscription` (140 pairs of `bowtie2_heuristic_oracle.py genpairs_filt`, `bowtie2_pairs_filtered_oracle.jsonl.gz`; 96 end-to-end + 44 `--local`; 104 unpaired, 25 unaligned, 11 concordant controls), `AlignReadPair_OneMateAllN_AlignsTheOtherMateUnpaired_AndFlagsMateUnmapped`. The frozen pair oracles (`bowtie2_pairs_oracle`, `_pairs_ee_`, `_pairs_local_`) are unchanged after the `ReportingState` port. `SequenceAssembler_Bowtie2SameRead_R8WP2_Tests.AlignRead_IgnoreQuals_ResultDoesNotDependOnTheReadsBefore_130Reads` (no result reuse; oracle `bowtie2_samread_oracle.py`). MCP `AssemblyToolsR8Wp2Tests.AlignReadPair_OneMateAllN_ReportsTheOtherMateUnpaired`.
**Not done (exact):** the checkpointed backtrace for reads of 2000+ bases; the `Heuristic` default flip.


## R9-WP2 tests (2026-12-15): checkpointed backtrace for reads of 2000+ bases (F770-F779)

`SequenceAssembler_Bowtie2Checkpoint_R9WP2_Tests` (oracle `tools/review/oracles/B10/bowtie2_heuristic_oracle.py gen_ckpt`, `gen_ckpt_local`, `gen_ckpt_tri`, `genpairs_ckpt`, `genpairs_ckpt_local`; independent transcription of `aligner_bt.cpp`, `aligner_sw.cpp`, `aligner_swsse_ee_u8/i16.cpp`, `aligner_swsse_loc_u8/i16.cpp`, `sse_util.h`): `EndToEnd_ReadsOf2000PlusBases_MatchOracle_CheckpointedBacktrace` (130 reads of 2000-2100 bases, 125 aligned, 110 gapped; `bowtie2_ckpt_oracle.jsonl.gz`), `Local_ReadsOf2000PlusBases_MatchOracle_GatherCandidatesNBestAndSoftClips` (130 reads, 126 aligned, 124 soft-clipped; `bowtie2_ckpt_local_oracle.jsonl.gz`), `EndToEnd_TriangularMiniFills_MatchOracle` (36 reads, `--tri`; `bowtie2_ckpt_tri_oracle.jsonl.gz`), `Local_TriangularMiniFills_MatchOracle` (30 reads; `bowtie2_ckpt_tri_local_oracle.jsonl.gz`), `EndToEnd_PairsOfLongMates_MatchOracle_AnchorAndMateWindowUseTheCheckpointedBacktrace` (36 pairs; `bowtie2_ckpt_pairs_oracle.jsonl.gz`), `Local_PairsOfLongMates_MatchOracle` (36 pairs: 28 concordant, 7 discordant, 1 unpaired; `bowtie2_ckpt_pairs_local_oracle.jsonl.gz`), `Options_CheckpointDefaults_AreCminlen2000Cpow2_4_NoTriangles_AndAreValidated`, `Threshold_ReadShorterThanCminlen_UsesTheFullMatrixBacktrace_LongerUsesCheckpoints` (hand: 1999 bases with three mismatches, score -18, identical CIGAR and position with `CheckpointMinLength` 2000 and 1000), `EndToEnd_CheckpointedScoresEqualFullMatrixScores_OnTheOracleReads` (checkpointed vs `CheckpointMinLength = int.MaxValue`: same score and position on > 90 % of the aligned reads). Fuzz: `AssemblyBowtie2CheckpointFuzzTests.AlignRead_CheckpointedBacktrace_RandomLongReads_AreWellFormed_EveryIntervalAndMiniFillShape` (48 random 2000-2200 base reads, cpow2 1..6, squares and triangles, end-to-end and local). MCP (`tests/Seqeron/Seqeron.Mcp.Alignment.Tests/AssemblyToolsR9Wp2Tests.cs`): `AlignRead_LongRead_UsesTheCheckpointedBacktrace_AndMatchesTheLibrary` (4 modes), `AlignRead_EndToEnd_FourMismatchesOf2010Bases_ScoreIsTheMismatchPenalties` (score -24), `AlignRead_RejectsInvalidCheckpointOptions`, `AlignReadPair_LongMates_AreAlignedConcordantly_WithTheCheckpointedBacktrace`. The oracle's own checks: `ckpt_selftest` (numpy fill == `fill_dp` / `fill_local`; checkpointed == full-matrix on 60/60 end-to-end reads with `cminlen` 30, squares and triangles).
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R9-WP2).

**Not done (exact):** the striped SSE kernel itself, the unreachable `fill == false` branch queue (F773), the `Heuristic` default flip (needs the real binary).


## R10-WP7 tests (2026-12-15): real bowtie2 2.5.2 binary (F860-F864)

`SequenceAssembler_Bowtie2RealBinary_R10WP7_Tests` (oracle `tools/review/oracles/B10/bowtie2_real_oracle.py`; frozen `bowtie2_real_oracle.jsonl.gz`; `bowtie2_real_vs_frozen.py` runs the real binary over every existing frozen corpus):
`F775_Local_LongReads_MatchRealBinary_Truncation` (26 rows: reads of 150-3000 bases in both modes equal the real POS / CIGAR / AS / XS / MAPQ / strand; the 8 local reads of 2000+ bases are truncated by the real binary), `Local_ShortReads_AreFullLength_InRealBinary`, `GapPlacement_NearReadEnds_MatchesRealBinary` (384 rows, left-normalised gaps, F860), `AgreeingRows_StillEqualRealBinary` (>= 1000 rows frozen as agreeing), `OpenRows_DifferOnlyInTiePlacement` (F862: score, strand, CIGAR, MAPQ equal), `ExhaustiveDefault_ScoreEqualsRealBinary_ForShortEndToEndGapReads` (the exhaustive default reports the real CIGAR on 192 gapped end-to-end reads).
Re-baselined from the binary: `bowtie2_ties_oracle.jsonl.gz` row `tie2_25`, `bowtie2_local_oracle.jsonl.gz` row `loc7_61`; `gapped_cover_oracle.jsonl.gz` (15 placement cigars, 1 depth vector).
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R10-WP7).

**Open (DOABLE):** F862 tie placement of 1-mismatch hits; the `Heuristic` default flip stays an owner decision (F864 evidence).

### R10-WP18 (F862, F980-F981)
- `SequenceAssembler_Bowtie2RealBinary_R10WP7_Tests`: `FormerlyOpenRows_NowEqualRealBinary` (the rows that differed at freeze time (95 in set D, 8 in set B) now equal the real bowtie2 2.5.2 in every field), `AllFrozenRows_EqualRealBinary` (all 1,130 rows).
- `SequenceAssembler_Bowtie2RealRepeats_R10WP18_Tests`: `RepeatFamilyReads_EqualRealBinary_AllRows` (1,000 rows of the independent repeat-family corpus `bowtie2_real_repeats_oracle.jsonl.gz`), `Corpus_ContainsManyEqualScoreRepeatHits`.
- Transcription corpora re-frozen for the seed-hit skip (changed rows only): heuristic, pairs, onemm, nceil, local, local_onemm, local_sat, ungapped, pairs_local, pairs_filtered (`tools/review/oracles/B10/bowtie2_heuristic_oracle.py`, `extend_seeds`).
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R10-WP18). The F862 "Open (DOABLE)" line above is superseded.


## R16-WP4 tests (2026-12-16): real bowtie2 2.5.2, round 2 - FASTQ qualities, option matrix, presets, pairs (F1350-F1359)

`SequenceAssembler_Bowtie2RealRound2_R16WP4_Tests` (oracle `tools/review/oracles/B10/bowtie2_real_round2_oracle.py`, frozen `bowtie2_real_round2_oracle.jsonl.gz`; `regen_bowtie2_corpora.py` re-runs it):
- `SingleEnd_AllOptionSets_EqualRealBinary` (5,100 FASTQ rows over 52 option sets, end-to-end and local: quality-aware `--mp`, `--ignore-quals`, `--np`, `--n-ceil` forms, `--rdg/--rfg/--gbar`, `--score-min`, `--ma`, `-L`, `-i` C/L/S/G, `-D/-R`, `--seed`, `--norc`, `--nofw`, `--trim5/--trim3`, `--phred64`, the eight presets: POS, CIGAR, AS, XS, MAPQ, strand all equal).
- `PairedEnd_AllOptionSets_EqualRealBinary` (2,112 pairs over 22 option sets: `-I/-X`, `--fr/--rf/--ff`, `--no-mixed`, `--no-discordant`, `--dovetail`, `--no-contain`, `--no-overlap`, `--local`, presets; both mates' FLAG, POS, CIGAR, AS, XS, MAPQ, TLEN equal).
- `Corpus_CoversTheOptionMatrix`, `F1350_NCeil_C1_IsLinearInTheRealBinary`, `F1353_MateWithoutSeedHits_EndsTheRoundForTheOtherMate` (9 pairs; -R 4 reaches mate 2), `F1351_F1352_UnpairedMatesOfAPair_HaveMateStrandFlagAndNoXs`, `Preset_FollowsPresetsCpp` (9 cases), `ParseInterval_KeepsPresetPartsForMissingTokens` (5), `IntervalFunction_ReplacesTheSqrtForm_AndNoForwardForPairsIsAccepted (R20c: pairs now accept --nofw)`.
`SequenceAssembler_Bowtie2NCeil_R7WP3_Tests`: `ParseNCeil_FollowsArgNCeil` / `ParseNCeil_RejectsTooManyOrBadTokens` / `NCeilValue_ClampsAtZero_AndConstantIgnoresLength` follow the real parse (`C,5` = `L,C,5` = constant 0, coefficient 5: the earlier expectations were a transcription error, F1350).
`AssemblyBowtie2Round2FuzzTests`: `AlignRead_RandomOptions_AreDeterministicAndWellFormed` (300 random option sets, deterministic, CIGAR consumes the read), `AlignReadPair_RandomOptions_FlagsAndXsFollowTheKind` (250 pairs).
Transcription corpora re-frozen for F1353 (`bowtie2_pairs_oracle` 8 rows, `bowtie2_pairs_local_oracle` 6 rows, `bowtie2_nceil_oracle` 1 row) after the break fix in `align_pair` and the `--n-ceil` parse; `regen_bowtie2_corpora.py` reproduces all 19 transcription corpora byte for byte (the F860 normalisation is now in `bowtie2_heuristic_oracle.py`, the two hand-baselined rows `tie2_25` / `loc7_61` are no longer hand edits).
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R16-WP4).

**Open (DOABLE, measured against the real binary, not implemented):** `-d` (bowtie2 2.5.5), `--score-min` with fewer than three tokens (closed in R33b, below). (`--nofw` for pairs and paired `-k` / `-a` closed in R20c, below.) (`-k N` / `-a`, `-N 1`, `--no-1mm-upfront` / `--no-exact-upfront` were closed in R19b, below.)


## R19b tests (2026-12-21): Bowtie 2 `-k` / `-a`, `-N 1`, `--dpad`, `--gbar`, up-front flags (F1356-F1358, F1600-F1604)

`SequenceAssembler_Bowtie2RealR19b_Tests` (oracle `tools/review/oracles/B10/bowtie2_real_r19b_oracle.py`, frozen `bowtie2_real_r19b_oracle.jsonl.gz` through `OracleData`; real `bowtie2` 2.5.2, `-p 1 --reorder --show-rand-seed`): every record of every read is compared in order and field by field (FLAG, POS, MAPQ, CIGAR, AS, XS, XM, XO, XG, NM, MD, ZS, YT):
- `KReporting_EndToEnd_EqualsRealBinary`, `KReporting_Local_EqualsRealBinary`, `KReporting_WithSeedMismatch_EqualsRealBinary` (8,100 rows, 27 option sets: `-k 1/2/3/4/5/6/10`, `-a`, with `--ignore-quals`, `-N 1`, presets, `--score-min`, `--nofw/--norc`, `-L`, `-D/-R`, `--mp`, `--rdg/--rfg`, `--ma`; end-to-end and local).
- `SeedMismatch1_EndToEnd_EqualsRealBinary`, `SeedMismatch1_Local_EqualsRealBinary` (4,490 rows, 19 option sets: `-N 1` with `-L`, `-i`, `-D/-R`, presets, `--ignore-quals`, `--nofw/--norc`, `--seed`, `--local`, `--ma`).
- `Dpad_EqualsRealBinary` (1,320 rows, `--dpad` 0-30, end-to-end and local, gaps of 1-8 bases), `GapBarrier_EqualsRealBinary` (880 rows), `UpFrontFlags_EqualRealBinary` (1,110 rows), `BaseOptions_FullRecord_EqualRealBinary` (1,100 rows: `-L`, `-i`, `--ignore-quals`, `--nofw`, `--norc`, `--local` with the full record).
- `PairedEnd_SeedMismatchAndUpFrontFlags_EqualRealBinary` (768 pairs, 8 option sets: `-N 1`, `--local -N 1`, up-front flags, `--dpad`, `--gbar`; both mates' FLAG, POS, CIGAR, AS, XS, MAPQ, TLEN).
- `ReportLimit_RejectsInvalidValues` (`-k 0`, `-N 2`, a missing heuristic), `ReportLimit_PairedReads_AreRejected`.
MCP (`AssemblyToolsR19bTests`): `AlignReadMulti_ReportsEveryAlignmentWithSecondaryFlagsAndMapq255`, `AlignReadMulti_ReportLimitOne_StopsAtFirstAlignment_AndMapq255WhenSingle`, `AlignReadMulti_DefaultMode_ReturnsThePrimaryOnly`, `AlignRead_SeedMismatchDpadAndUpFrontOptions_ReachTheSearch`; `ToolRegistrationContractTests` lists `align_read_multi`.
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R19b).


## R20c tests (2026-12-21): Bowtie 2 paired `-k` / `-a`, `--nofw` / `--norc` for pairs, pair options on the full record, XN:i (F1900-F1913)

`SequenceAssembler_Bowtie2RealR20c_Tests` (oracle `tools/review/oracles/B10/bowtie2_real_r20c_oracle.py`, frozen `bowtie2_real_r20c_oracle.jsonl.gz` through `OracleData`; real `bowtie2` 2.5.2, `-p 1 --reorder --show-rand-seed`): every aligned record of both mates is compared in order and field by field (mate, FLAG, POS, MAPQ, CIGAR, PNEXT, TLEN, AS, XS, YS, XM, XO, XG, NM, MD, ZS, YT; XN where stated), unmapped records by count.
- `PairedK_EndToEnd_EqualsRealBinary` (5,616 pair rows), `PairedK_Local_EqualsRealBinary` (1,944): `-k 1/2/3/5/10`, `-a`, `--no-mixed`, `--no-discordant`, `-I/-X`, `--ff`, `--no-contain`, `--dovetail`, `-N 1`, `--ignore-quals`, `--nofw`, `--norc`, `--very-sensitive`.
- `PairOptions_FullRecord_EqualsRealBinary` (6,048), `PairOptions_Local_FullRecord_EqualsRealBinary` (2,160): `-I/-X`, `--no-mixed`, `--no-discordant`, `--no-contain`, `--no-overlap`, `--dovetail`, `--ff`, `--rf`.
- `PairNoForwardNoReverse_EqualsRealBinary` (2,160): `--nofw`, `--norc`, both, with `--ff`, `--rf`, `--no-mixed`, `-I/-X`, `--local`.
- `PairOverNReference_EqualsRealBinary` (960 pair rows, XN compared), `SingleEndOverNReference_FullRecordWithXn_EqualsRealBinary` (2,200 rows, the 440 `--local -N 1` rows are the open F1913).
- `AlignReadPair_WithReportLimit_PointsAtAlignReadPairMulti`, `AlignReadPairMulti_NoAlignment_ReturnsEmpty`.
MCP: `AssemblyToolsR20cTests` (`align_read_pair` `reportLimit` / `reportAll` / `noForward` / `noReverse` / `seedMismatches`, `records`; `align_read_multi` `referenceNs`).
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R20c).

## R21b tests (2026-12-22): Bowtie 2 heuristic default placement (F1520-F1529)

`SequenceAssembler_DefaultPlacement_R21b_Tests` (oracle `tools/review/oracles/B10/bowtie2_default_flip_oracle.py`, corpus `bowtie2_default_flip_coverage_real_oracle.jsonl.gz` through `OracleData`; real bowtie2 2.5.2): `CalculateCoverage_DefaultPlacement_EqualsRealBowtie2Depth_On40Cases` (698 reads, 519 aligned; the exhaustive model aligns more on >= 10 cases), `DefaultOptions_EqualExplicitHeuristic_AndDifferFromExhaustive_ForAReadRealBowtie2LeavesUnaligned` (31-base gapped read unaligned by default, aligned by `Exhaustive`; 90-base read `45M1D45M`), `LocalDefault_IsTheHeuristic_AndExhaustiveLocalIsExplicit`, `ExhaustiveSearch_RejectsExplicitHeuristicParameters_AndUngappedStaysUnaffected`, `PlaceReadPairs_Default_IsTheHeuristic_AndMatchesTheExplicitHeuristic`, `CallerVisibleChange_OnTheFrozenCorpora_IsMeasured` (writes 34/40 depth cases differ, 78 exhaustive-only reads, 15/34 link cases differ), `CalculateCoverage_Default_ScalesToA300KbReference_With3000Reads`.
`SequenceAssembler_ReadPairLinks_Tests`: `BuildScaffoldLinksFromPairs_DefaultPlacement_MatchesRealBowtie2PlacementAndSspaceOracle` (34/34; 15 differ from the Hamming corpus), `BuildScaffoldLinksFromPairs_ExhaustiveModel_MatchesPlacementAndSspaceOracle` (the former test, explicit `Exhaustive`, 34/34).
Re-baselined (explicit `Exhaustive` / `Ungapped`, or data made unambiguous): `SequenceAssembler_CalculateCoverage_Tests` (6: default placement, lowercase, partial coverage, multi-mapped, reverse palindrome with the real MAPQ 1 / `XS = AS` fact, worked dataset forward only), `SequenceAssembler_CalculateCoverage_Gapped_Tests` (the three seed-index differential tests, the independent-DP and pysam corpus, the four 39-base gapped examples, the gaps-disabled equivalence), `SequenceAssembler_CalculateCoverage_MapqQuality_Tests` (`-Q 1` leftmost ties; the weak read made seedable: 50 bases, 5 mismatches, real AS -30 MAPQ 0), `SequenceAssemblerTests.CalculateCoverage_ReadsMapToReference`, `AssemblyCoverageFuzzTests` (2), `CoverageMethylDifferentialTests.CalculateCoverage_MatchesManualPlacement` (`Ungapped`), `SequenceAssembler_Bowtie2Paired_R4WP10_Tests.AlignReadPair_RequiresHeuristicSearch_ExhaustiveIsRejected_AndValidatesPolicy`, `SequenceAssembler_Bowtie2RealR19b_Tests.ReportLimit_RejectsInvalidValues`.
MCP: `AssemblyToolsR21bTests` (3: `align_read` / `calculate_coverage` / `place_read_pairs` / `build_scaffold_links_from_pairs` defaults and exhaustive modes), `CalculateCoverageTests` (4 re-baselined).
Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R21b).


## R22c tests (2026-12-22): joined-text index (F1913 closed, F2180-F2183)

`SequenceAssembler_Bowtie2RealR22c_Tests` (Genomics.Tests, `Unit/Alignment`): `ReadsAcrossRemovedNStretches_FullRecordEqualsRealBinary` (5 test cases, one per option set `--local -N 1`, `-N 1`, `--local -N 1 -k 3`, `--local`, defaults; 1,000 real rows each, 5,000 in all, full SAM record: flag, POS, MAPQ, CIGAR, AS, XS, XN, XM, MD, NM) and `Corpus_HoldsAtLeast200AlignmentsOverReferenceNs_AndReadsOfTheJoinedText`. Re-enabled: `SequenceAssembler_Bowtie2RealR20c_Tests.SingleEndOverNReference_FullRecordWithXn_EqualsRealBinary` now includes the 440 `--local -N 1` rows it used to skip (F1913). Oracle `tools/review/oracles/B10/bowtie2_real_r22c_oracle.py` (real bowtie2 2.5.2), corpus `TestData/Assembly/bowtie2_real_r22c_oracle.jsonl.gz`. Evidence: `docs/Evidence/ASSEMBLY-COVER-001-Evidence.md` (R22c).

## R32d additions

| Test | Asserts |
|------|---------|
| `AlignRead_VeryShortTiedReads_EqualRealBowtie2` | 2,400 real bowtie2 rows of 2-6 base reads equal |
| `AlignRead_EqualsTheStaticMethod_OnTheRealBowtie2Corpus_AlsoConcurrently` | `Bowtie2ReferenceIndex` = per-call method |
| `MultiAndPairMethods_EqualTheStaticMethods_AndExhaustiveModeIsShared` | multi / pair / exhaustive entry points equal |
| `AlignReads_EachResultEqualsAlignRead` (MCP) | `align_reads` = `align_read` per read |

## R33b: `--score-min` with one to three tokens

`SequenceAssembler_ScoreMin_R33b_Tests`: `ParseScoreMin_KeepsModeDefaultsForMissingParts` (8 cases), `ParseScoreMin_RejectsWhatBowtie2Rejects` (4), `LocalMode_FloorThatCanBeNonPositive_IsRejected_AsByBowtie2` (at argument parsing; option objects stay unrestricted, `AssemblyCoverageFuzzTests` unchanged), `ShortScoreMin_AlignsTheSameReadsAsBowtie2` (50 real bowtie2 2.5.2 runs of 30 reads each: flag, position, MAPQ, CIGAR, AS equal; rejected arguments rejected).

## B10 P31: unnamed reads (`SequenceAssembler_UnnamedReadSeed_Tests`)

- `AlignReads_Unnamed_AreSeededByOrdinal_AsBowtie2`, `AlignReadMulti_Unnamed_UsesNameZero`, `CalculateCoverage_Unnamed_PlacesRepeatReadsWhereBowtie2Does`,
  `PlaceReadPairs_MateOneOfPairI_IsNamedI`, `AlignReadPair_Unnamed_BothMatesCarryThePairOrdinal`: POS / ZS of real bowtie2 2.5.2.
- `UnnamedReadsAndPairs_MatchRealBowtie2_Corpus`: 480 single reads and 480 mates.
- MCP `Audit22bToolTests.AlignReads_Unnamed_ReportsBowtie2Positions`.

## B10 P33: Bowtie 2 redundancy cells, left-alignment, paired search, -D 0 / -R 0 (F6201-F6212)

- `SequenceAssembler_Bowtie2P33_F6201_Tests.Records_EqualRealBowtie2` (315 rows of real bowtie2 2.5.2, incl. end-of-reference `-N 1` seeds (F6210), the finished-mate and mate-order cases (F6211, F6212), `bowtie2_p33_real.jsonl.gz`): every record field equal.
- `ZeroFailStreakAndRounds_AreAccepted_NegativeRejected`.
- MCP `Bowtie2ZeroEffortMcpTests.AlignReadAndPair_AcceptZeroFailStreakAndReseeds`.

## B10 audit p43

- `SequenceAssembler_ExtremeNumericArguments_P43_Tests`: huge `-R`, overflowing penalties.
- `AlignReadPairScoringOptionsToolsTests` (MCP): `--rdg`, `--ma`, `--score-min` of `align_read_pair`.
