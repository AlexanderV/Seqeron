# TestSpec: ALIGN-MULTI-001 - Multiple Sequence Alignment

## Test Unit Information
- **ID:** ALIGN-MULTI-001
- **Area:** Alignment
- **Canonical Method:** `SequenceAligner.MultipleAlign(IEnumerable<DnaSequence>, ScoringMatrix?)`
- **Complexity:** O(k² × m²) (exact center-star pair scores)
- **Algorithm:** Center-star alignment (Gusfield 1993) with exact pairwise Needleman-Wunsch alignments; variants: `MultipleAlignAnchored` (suffix-tree anchors, approximate), `MultipleAlignProgressive`, `MultipleAlignIterative`, `MultipleAlignConsistency`
- **Status:** ☑ Complete

---

## Evidence Sources

| Source | Type | URL |
|--------|------|-----|
| Wikipedia - Multiple Sequence Alignment | Primary | https://en.wikipedia.org/wiki/Multiple_sequence_alignment |
| Wikipedia - Clustal | Primary | https://en.wikipedia.org/wiki/Clustal |
| Wikipedia - Consensus sequence | Primary | https://en.wikipedia.org/wiki/Consensus_sequence |

---

## Test Categories

### MUST Tests (Required - Evidence-backed)

| ID | Test Name | Rationale | Source |
|----|-----------|-----------|--------|
| M01 | `MultipleAlign_NullInput_ThrowsArgumentNullException` | .NET null-safety convention | .NET convention |
| M02 | `MultipleAlign_EmptyCollection_ReturnsEmpty` | Edge case: empty input | Wikipedia MSA |
| M03 | `MultipleAlign_SingleSequence_ReturnsSameSequence` | Trivial case; SP=0 for 0 pairs | Wikipedia MSA |
| M04 | `MultipleAlign_TwoSequences_AlignsCorrectly` | Minimum non-trivial; exact SP=4 | Wikipedia MSA |
| M05 | `MultipleAlign_ThreeIdenticalSequences_AllMatch` | Perfect alignment; exact SP=24 | Wikipedia MSA |
| M06 | `MultipleAlign_AllAlignedSequences_HaveEqualLength` | MSA invariant: L ≥ max{nᵢ} | Wikipedia MSA: "all conform to length L" |
| M07 | `MultipleAlign_SequenceCount_Preserved` | Invariant: output count = input count | Wikipedia MSA |
| M08 | `MultipleAlign_DifferentLengths_PadsWithGaps` | Gap insertion + reversibility | Wikipedia MSA |
| M09 | `MultipleAlign_ConsensusContainsOnlyValidCharacters` | Consensus ∈ {A,C,G,T,-} | Wikipedia MSA |
| M10 | `MultipleAlign_TotalScore_IsSumOfPairwiseScores` | Hand-computed SP=8 with mismatches | Wikipedia MSA: "sum of all of the pairs of characters at each position" |
| M11 | `MultipleAlign_RemovingGaps_RecoversOriginal` | Reversibility invariant | Wikipedia MSA: "To return from S'_i to S_i, remove all gaps" |
| M12 | `MultipleAlign_NoColumnIsAllGaps` | All-gap column prohibition | Wikipedia MSA: "no column consists of only gaps" |

### SHOULD Tests (Recommended - Quality/Robustness)

| ID | Test Name | Rationale | Source |
|----|-----------|-----------|--------|
| S01 | `MultipleAlign_ConsensusReflectsMajority` | Exact consensus via majority voting | Wikipedia Consensus sequence: "most frequent residues... at each position" |
| S02 | `MultipleAlign_WithCustomScoring_UsesProvidedMatrix` | Exact SP: SimpleDna=4, BlastDna=8 | Wikipedia Clustal: "gap penalties are configurable" |
| S03 | `MultipleAlign_PartiallyOverlapping_AlignsCorrectly` | Invariants + reversibility for diverse input | Wikipedia MSA: arbitrary sequence sets |
| S04 | `MultipleAlign_ConsensusTieBreaking_PrefersNucleotideOverGap` | Gap-nucleotide tie resolved to nucleotide | Implementation design choice (nucleotide > gap on tie) |

### COULD Tests (Optional - Extended coverage)

| ID | Test Name | Rationale | Source |
|----|-----------|-----------|--------|
| C01 | `MultipleAlign_ManySequences_CompletesInReasonableTime` | Performance: 20 diverse seqs, 5s timeout | Wikipedia Clustal: ClustalW complexity is O(N²) |
| C02 | `MultipleAlign_WithEmptySequence_HandlesGracefully` | Invariants + reversibility for degenerate input | Wikipedia MSA: edge case |

---

## Coverage Classification

### Discovery Summary

- **Canonical:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAligner_MultipleAlign_Tests.cs` — 18 tests
- **Property:** `tests/Seqeron/Seqeron.Genomics.Tests/Properties/AlignmentProperties.cs` — 2 MSA tests
- **Benchmark:** the former `[Explicit]` fixture `SequenceAligner_MultipleAlign_Benchmark` is gone (A6-8d: no tier ran it); its scenarios are the deterministic tests `SequenceAligner_MultipleAlignAnchored_Scenarios_Tests` (8) and the timing table is `apps/Seqeron.Alignment.Benchmarks`

### Canonical (`SequenceAligner_MultipleAlign_Tests.cs`) — 18 test methods

| # | Test Method | Spec ID | Status |
|---|-------------|---------|--------|
| 1 | `MultipleAlign_NullInput_ThrowsArgumentNullException` | M01 | ✅ |
| 2 | `MultipleAlign_EmptyCollection_ReturnsEmpty` | M02 | ✅ |
| 3 | `MultipleAlign_SingleSequence_ReturnsSameSequence` | M03 | ✅ |
| 4 | `MultipleAlign_TwoSequences_AlignsCorrectly` | M04 | ✅ |
| 5 | `MultipleAlign_ThreeIdenticalSequences_AllMatch` | M05 | ✅ |
| 6 | `MultipleAlign_AllAlignedSequences_HaveEqualLength` | M06 | ✅ |
| 7 | `MultipleAlign_SequenceCount_Preserved` | M07 | ✅ |
| 8 | `MultipleAlign_DifferentLengths_PadsWithGaps` | M08 | ✅ |
| 9 | `MultipleAlign_ConsensusContainsOnlyValidCharacters` | M09 | ✅ |
| 10 | `MultipleAlign_TotalScore_IsSumOfPairwiseScores` | M10 | ✅ |
| 11 | `MultipleAlign_RemovingGaps_RecoversOriginal` | M11 | ✅ |
| 12 | `MultipleAlign_NoColumnIsAllGaps` | M12 | ✅ |
| 13 | `MultipleAlign_ConsensusReflectsMajority` | S01 | ✅ |
| 14 | `MultipleAlign_WithCustomScoring_UsesProvidedMatrix` | S02 | ✅ |
| 15 | `MultipleAlign_PartiallyOverlapping_AlignsCorrectly` | S03 | ✅ |
| 16 | `MultipleAlign_ConsensusTieBreaking_PrefersNucleotideOverGap` | S04 | ✅ |
| 17 | `MultipleAlign_ManySequences_CompletesInReasonableTime` | C01 | ✅ |
| 18 | `MultipleAlign_WithEmptySequence_HandlesGracefully` | C02 | ✅ |

#### Property (`AlignmentProperties.cs`) — 2 MSA tests

| # | Test Method | Status | Notes |
|---|-------------|--------|-------|
| 1 | `MultipleAlign_AllSequences_HaveEqualLength` | ✅ | Structural invariant, different inputs from M06 |
| 2 | `MultipleAlign_ConsensusLength_EqualsAlignedLength` | ✅ | Consensus length = aligned length |

#### Classification Summary

- ✅ Covered: 18 canonical + 2 property = 20 total
- ❌ Missing: 0
- ⚠ Weak: 0
- 🔁 Duplicate: 0

### Work Queue

| # | Test | Prior Status | Action Taken | Final Status |
|---|------|-------------|--------------|--------------|
| 1 | M04 | ⚠ Weak | `TotalScore > 0` → exact `== 4` (hand-computed) | ✅ Done |
| 2 | M05 | ⚠ Weak | Added exact `TotalScore == 24` (hand-computed) | ✅ Done |
| 3 | M08 | ⚠🔁 Weak+Dup | Added gap-existence + reversibility (distinct from M06) | ✅ Done |
| 4 | M10 | ⚠ Weak | Rewritten: non-trivial input with mismatches, hand-computed SP=8 | ✅ Done |
| 5 | S01 | ⚠ Weak | New input, exact full consensus "ACTG" (hand-computed) | ✅ Done |
| 6 | S02 | ⚠ Weak | `Not.EqualTo` → exact SP values: SimpleDna=4, BlastDna=8 | ✅ Done |
| 7 | S03 | ⚠ Weak | Added reversibility + L ≥ max{nᵢ} assertions | ✅ Done |
| 8 | S04 | ❌ Missing | NEW: tie-breaking test (gap vs nucleotide → nucleotide) | ✅ Done |
| 9 | C01 | ⚠ Weak | Fixed Random seed (was producing 20 identical seqs); added diversity check + invariants | ✅ Done |
| 10 | C02 | ⚠ Weak | Added equal-length + reversibility assertions | ✅ Done |
| 11 | Helper | Dead code | Removed `ComputeExpectedSPScore` (mirrored implementation) | ✅ Done |

**Total items:** 11
**✅ Done:** 11 | **Remaining:** 0

---

## Invariants Under Test

1. **Equal Length:** `result.AlignedSequences.All(s => s.Length == result.AlignedSequences[0].Length)` — M06, M08, S03, C01, C02
2. **Count Preservation:** `result.AlignedSequences.Length == inputSequences.Count()` — M07, S03, C01, C02
3. **Consensus Validity:** `result.Consensus.All(c => "ACGT-".Contains(c))` — M09
4. **Reversibility:** Removing gaps from aligned sequence recovers original — M08, M11, S03, C02
5. **No all-gap columns:** No column has gaps in all sequences — M12
6. **Sum-of-pairs score:** TotalScore = Σ column-based SP across all C(k,2) pairs — M04, M05, M10, S02
7. **Consensus majority:** Consensus character is majority-voted per column — S01, S04

---

## Test Data

### Canonical Test Sequences

```csharp
// Identical sequences — SP = C(3,2) × 8 × Match(1) = 24
["ATGCATGC", "ATGCATGC", "ATGCATGC"] → Consensus: "ATGCATGC", SP: 24

// Same-length with mismatch — hand-computed SP = 8
["ATGC", "ATGC", "CTGC"] → Consensus: "ATGC", SP: 8

// Majority voting — col1: A=1, C=2 → C
["AATG", "ACTG", "ACTG"] → Consensus: "ACTG"

// Tie-breaking — col1: T=2, '-'=2 → nucleotide T preferred
["ATGC", "ATGC", "AGC", "AGC"] → Consensus contains no gaps
```

---

## Design Decisions

| Decision | Rationale | Source |
|----------|-----------|--------|
| Hand-computed SP values (not helper) | Avoids mirroring implementation logic in test code | Testing best practice |
| Exact assertions over range checks | `Is.EqualTo(8)` instead of `Is.GreaterThan(0)` — catches regressions precisely | Testing best practice |
| Dynamic tie-column detection (S04) | Robust to alignment changes while verifying tie-breaking behavior | Wikipedia MSA consensus definition |
| Diverse random seqs (C01) | Single shared `Random(42)` instance produces 20 unique sequences | Bug fix: was creating new `Random(42)` per call |

---

## Definition of Done

- [x] Evidence document created
- [x] Algorithm documentation created
- [x] Tests implemented in canonical file
- [x] All MUST tests passing (12 tests)
- [x] All SHOULD tests passing (4 tests)
- [x] All COULD tests passing (2 tests)
- [x] Coverage classification complete: 0 missing, 0 weak, 0 duplicate
- [x] All SP scores hand-computed from theory, not taken from implementation output
- [x] Zero warnings
- [x] Zero assumptions
- [x] Checklist updated

---

# Addendum: Iterative Refinement (`MultipleAlignIterative`) — 2026-06-23

This addendum covers the iterative-refinement aligner added to remove the progressive method's
single-pass "once a gap, always a gap" limitation.

- **Canonical Method:** `Seqeron.Genomics.ClustalW.ClustalWAligner.MultipleAlignIterative(IEnumerable<DnaSequence>, ScoringMatrix?, int maxIterations)`
- **Type:** Canonical (deep evidence-based testing)
- **Status:** ☑ Validated (the 2026-06 checklist reset is superseded by the audit rounds of this review; see the audit sections of this file)
- **Canonical test file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAligner_MultipleAlignIterative_Tests.cs`

## Evidence Sources (addendum)

| Source | Type | URL |
|--------|------|-----|
| Edgar (2004) MUSCLE, NAR 32(5):1792-1797 — Stage 3 steps 3.1-3.4 | Primary (rank 1) | https://academic.oup.com/nar/article/32/5/1792/2380623 |
| Barton & Sternberg (1987) J Mol Biol 198:327-337 | Primary (rank 1) | https://pubmed.ncbi.nlm.nih.gov/3430611/ |
| Wallace, O'Sullivan & Higgins (2005) Bioinformatics 21(8):1408 | Primary (rank 1) | https://academic.oup.com/bioinformatics/article/21/8/1408/249176 |
| Wikipedia — Multiple sequence alignment (SP score) | rank 4 | https://en.wikipedia.org/wiki/Multiple_sequence_alignment |

## Invariants (addendum)

| ID | Invariant | Evidence |
|----|-----------|----------|
| INV-06 | Iterative SP score ≥ progressive seed SP score (monotonic non-decreasing). | Edgar 2004 step 3.4 ("kept ... if the SP score is improved") |
| INV-07 | Deterministic; converges within the cap; degaps to inputs; all rows equal length; no all-gap column. | Edgar 2004 convergence clause; Wikipedia MSA invariants |

## Test Cases (addendum)

### MUST

| ID | Test Name | Description | Expected | Evidence |
|----|-----------|-------------|----------|----------|
| M01 | `MultipleAlignIterative_NullInput_ThrowsArgumentNullException` | null guard | throws | .NET convention |
| M02 | `MultipleAlignIterative_NonPositiveMaxIterations_Throws` | cap must be positive | throws ArgOutOfRange | impl contract |
| M03 | `MultipleAlignIterative_EmptyCollection_ReturnsEmpty` | empty input | `Empty`, SP=0 | Wikipedia MSA edge |
| M04 | `MultipleAlignIterative_SingleSequence_ReturnsSameSequence` | single seq | verbatim, SP=0 | Wikipedia MSA |
| M05 | `MultipleAlignIterative_TwoSequences_EqualsProgressiveSeed` | no internal edge → equals seed | `ACGT`/`AC-T`, SP=2 | hand-derived |
| M06 | `MultipleAlignIterative_CorrectsEarlyGapPlacement_RaisesSpScore` | constructed gap-relocation correction | seed SP=−8 → refined SP=−6 (+2) | Edgar 2004 + hand-derived SP |
| M07 | `MultipleAlignIterative_SpScore_NeverBelowProgressiveSeed` | monotonicity over a panel | iter SP ≥ prog SP each | Edgar 2004 step 3.4 |
| M08 | `MultipleAlignIterative_Invariants_Hold` | equal length / degap / count / no all-gap col | invariants hold | Wikipedia MSA |
| M09 | `MultipleAlignIterative_AlreadyOptimal_ChangesNothing` | idempotence on identical seqs | gap-free, SP=24 | Edgar 2004 (strict-improve filter) |
| M10 | `MultipleAlignIterative_IsFixedPoint` | refining the refined result | same SP | Edgar 2004 convergence |
| M11 | `MultipleAlignIterative_ConvergesWithinCap` | maxIter 1 == maxIter 100 | SP=−6 both | Edgar 2004 convergence/cap |
| M12 | `MultipleAlignIterative_IsDeterministic` | repeated runs identical | byte-identical | impl contract (no RNG) |

### SHOULD

| ID | Test Name | Description | Expected | Notes |
|----|-----------|-------------|----------|-------|
| S01 | `MultipleAlignIterative_WithCustomScoring_UsesProvidedMatrix` | custom matrix honored | SimpleDna=4, BlastDna=8 | exact |
| S02 | `SiblingAligners_Unchanged_OnDiscriminatingInput` | star & progressive byte-for-byte unchanged | documented rows | additivity guarantee |
| S03 | `MultipleAlignIterative_RandomInputs_NeverRegressAndStayValid` | 500 random inputs: never regress, always valid | iter ≥ prog; degaps; equal len | property test (O(k·L²)+) |

## Coverage (addendum)

- ✅ Covered: 15 (12 MUST + 3 SHOULD) — all in the canonical iterative file.
- ❌ Missing: 0 | ⚠ Weak: 0 | 🔁 Duplicate: 0 | Remaining: 0

## Assumptions (addendum)

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Edge-partition refinement (MUSCLE) chosen over remove-one-sequence (Barton-Sternberg); identical accept semantics. | implementation structure |
| 2 | SP gap-gap = 0 / residue-gap = GapExtend (inherited from `ComputeSumOfPairsScore`). | SP scoring |

---

# Addendum: Consistency-based MSA (`MultipleAlignConsistency`, T-Coffee) — 2026-06-23

Adds the consistency-based aligner that optimises the **T-Coffee consistency objective** (a distinct
objective class from the SP score), via primary library + library extension + progressive alignment
on the extended library.

- **Canonical Method:** `Seqeron.Genomics.TCoffee.TCoffeeAligner.MultipleAlignConsistency(IEnumerable<DnaSequence>, ScoringMatrix?)`
- **Type:** Canonical (deep evidence-based testing)
- **Status:** ☐ In Progress (checklists reset)
- **Canonical test file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAligner_MultipleAlignConsistency_Tests.cs`

## Evidence Sources (addendum)

| Source | Type | URL |
|--------|------|-----|
| Notredame, Higgins & Heringa (2000) T-Coffee, J Mol Biol 302:205–217 | Primary (rank 1) | https://doi.org/10.1006/jmbi.2000.4042 |
| T-Coffee Technical Documentation (min() rule) | Project docs (rank 3) | https://tcoffee.readthedocs.io/en/latest/tcoffee_technical_documentation.html |
| Gotoh (1982) DP, J Mol Biol 162:705–708 | Primary (rank 1) | https://doi.org/10.1016/0022-2836(82)90398-9 |

## Invariants Under Test (addendum)

| ID | Invariant | Evidence |
|----|-----------|----------|
| INV-08 | Extended-library weight = primary weight + Σ min(W1,W2) over informative triplets; ≥ primary (extension never lowers). | T-Coffee p.209 (GARFIELD: 88 → 165) |
| INV-09 | A consistency-supported residue pair has strictly greater extended weight than an unsupported pair. | T-Coffee p.209 |
| INV-10 | Result is a valid MSA: rows equal length; degap recovers each input; no all-gap column; count preserved. | MSA definition |
| INV-11 | On a case engineered to mislead a single pairwise alignment, the consistency objective of the consistency alignment ≥ that of the plain progressive seed. (Not a universal guarantee: T-Coffee is a progressive heuristic; on arbitrary inputs a different UPGMA merge order can lower the total objective.) | T-Coffee central claim |
| INV-12 | Deterministic (no RNG); identical inputs → trivial gapless exact alignment. | T-Coffee identity corner case |

## Test Cases (addendum)

### MUST

| ID | Test Name | Description | Expected | Evidence |
|----|-----------|-------------|----------|----------|
| TM01 | `MultipleAlignConsistency_NullInput_ThrowsArgumentNullException` | null guard | throws | .NET convention |
| TM02 | `MultipleAlignConsistency_EmptyCollection_ReturnsEmpty` | empty input | `Empty`, SP=0 | MSA edge |
| TM03 | `MultipleAlignConsistency_SingleSequence_ReturnsSameSequence` | single seq | verbatim, SP=0 | MSA |
| TM04 | `ExtendedWeight_ConsistencyPair_ExceedsPrimaryWeight` | GARFIELD-style integer relation on the primary→extended weight of a pair supported through an intermediate | extended == primary + min(W1,W2) and > primary | T-Coffee p.209 (88→165) |
| TM05 | `ExtendedWeight_SupportedPair_GreaterThanUnsupportedPair` | a pair backed by an intermediate vs an inconsistent pair | supported > unsupported | T-Coffee p.209 |
| TM06 | `MultipleAlignConsistency_IdenticalSequences_TrivialExactAlignment` | 3 identical seqs | rows == input, gap-free | identity corner case |
| TM07 | `MultipleAlignConsistency_ValidMsa_Invariants` | equal length / degap / count / no all-gap col | invariants hold | MSA definition |
| TM08 | `MultipleAlignConsistency_ConsistencyObjective_NotBelowProgressiveSeed` | objective(consistency) ≥ objective(progressive seed) on a misleading case | ≥ holds | T-Coffee central claim |
| TM09 | `MultipleAlignConsistency_TwoSequences_EqualsPairwiseGlobal` | k=2: no triplets → pairwise global | rows == global align rows | extended=primary |
| TM10 | `MultipleAlignConsistency_IsDeterministic` | repeat runs identical | byte-identical | no RNG |

### SHOULD

| ID | Test Name | Description | Expected | Notes |
|----|-----------|-------------|----------|-------|
| TS01 | `SiblingAligners_Unchanged_WhenConsistencyAdded` | star / progressive / iterative byte-for-byte unchanged | documented rows | additivity guarantee |
| TS02 | `MultipleAlignConsistency_RandomInputs_AlwaysValidMsa` | random panel (100 trials): always a structurally valid MSA | equal length / degap / count / no all-gap col | property test (O(N³L²) extension path); objective dominance asserted only on the engineered TM08 case |

## Coverage (addendum)

- ✅ Covered: 12 (10 MUST + 2 SHOULD) — all in the canonical consistency test file.
- ❌ Missing: 0 | ⚠ Weak: 0 | 🔁 Duplicate: 0 | Remaining: 0

## Assumptions (addendum)

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Primary weight = ⌊100·identical / aligned (non-gap) columns⌋ of the pairwise alignment (T-Coffee `get_seq_sim` sim1); local entries from Smith–Waterman added by signal addition. | primary library |
| 2 | Guide tree = existing UPGMA (NJ in paper); affects merge order only. | progressive step |
| 3 | Progressive DP gap score = 0 (T-Coffee p.210); group columns use average extended-library score. | progressive DP |

---

## B09 re-validation addendum (2026-11-04)

Tests added (all lock oracle values: Biopython 1.88 pair optima and independent Python references, see Evidence addendum):

| ID | Test | Expected | Source |
|---|---|---|---|
| B01-B03 | `MultipleAlign_TwoSequences_IsOptimalPairwiseAlignment` ×3 | SP = Biopython optimum 24 / 27 / −3 (previous anchored stage: 9 / 22 / −35) | Biopython 1.88; Gusfield 1993 |
| B04-B06 | `MultipleAlign_{Three,Four,Five}Sequences_…MatchesIndependentCenterStar` | exact rows; SP −3 / −5 / 10 | independent Python center-star |
| B07 | `MultipleAlign_CenterIsTheSequenceWithBestTotalPairScore_NotTheFirst` | totals −2/4/2 → center S1 | Gusfield center |
| B08-B10 | determinism, random validity (150 sets), empty member inside set | invariants INV-01..05, INV-11 | MSA definition |
| B11-B14 | `MultipleAlignAnchored_*` | valid rows, ≤ optimum, identical → gap-free (SP 30) | approximate variant contract |
| C01-C07 | `AnchorBasedAligner_Tests` (`ChainAnchors`) | overlap trimming (0,0,10)+(6,20,10) → (0,0,10),(10,24,6); coverage over count; crossing anchors; random invariants | Abouelhoda & Ohlebusch 2005; Delcher 1999 |
| C08-C12 | `AlignWithAnchors_*` | identical; empty side = all-gap alignment; linear gap scoring; related pairs ≤ `GlobalAlign`; repeated blocks | MUMmer scheme |
| C13-C14 | `GlobalAlignLinearSpace_*` | Hirschberg score = NW optimum (24/27 Biopython; 200 random pairs × 4 schemes, forced recursion) | Hirschberg 1975 |
| T01 | `LibraryWeights_PercentIdentityExcludesGapColumns_AndExtensionAddsMinOfLegs` | primary 200, extended 385 | T-Coffee `get_seq_sim`, p.209 |
| T02 | `LibraryWeights_PairWithoutDirectSupport_GetsWeightThroughIntermediate` | primary 0, extended 133 | T-Coffee `residue_pair_extended_list` |
| T03 | `MultipleAlignConsistency_MatchesIndependentTCoffeeReference` | `-CTT`, `AC-T`, `-CAA` | independent Python T-Coffee |
| I01 | `MultipleAlignIterative_CorrectsEarlyGapPlacement_RaisesSpScore` (re-engineered for the ClustalW distance) | −7 → −3 | hand SP, Python refinement |
| M01-M08 | MCP: `multiple_align*` bindings, `global/local/semi_global_align_affine` | Biopython/parasail values (−17, 12 @ (7,12,0,5), 7 `--GA-TTACA--`) | SequenceAligner unit tests |


---

# Addendum: ClustalW guide-tree distance (audit A1-15, B09 F51)

**Class:** `SequenceAligner_ClustalWDistance_Tests` (17 tests) + `Seqeron.Mcp.Alignment.Tests.MultipleAlignTests` (2).
**Subject:** `Seqeron.Genomics.ClustalW.ClustalWAligner.ClustalWPairwiseAlign` (port of ClustalW 2.1 `FullPairwiseAlign`) and `MsaDistanceMode.ClustalWAffine` for `MultipleAlignProgressive/Iterative/Consistency` (additive `MsaOptions`, default `Linear` = unchanged).

| ID | Test | Source / oracle |
|----|------|-----------------|
| CW1 | printed Score, identity count and DP score equal the oracle on 3 600 pairs (ACGT, IUB codes, ≤ 320 nt) | installed `clustalw` 2.1 `-TYPE=DNA -ALIGN` ("Sequences (i:j) Aligned. Score: N" = ⌊100·identities/MIN(len1,len2)⌋) + line-by-line Python port asserted equal to the binary |
| CW2 | hand-run pairs: Score 91 / 40 / 26 (identities 32 / 12 / 8) | clustalw 2.1 binary |
| CW3 | rows spell the local region `s[Start..End]`; identical columns = `Identities`; empty result has −1 coordinates | invariant |
| CW4 | rows re-score to `Score` with the IUB×100 matrix (+1000/−900) and gap 3000 + 666·k (open charged once per gap run) | FullPairwiseAlign parameters |
| CW5 | empty input → distance 1, percent identity 0; lower case = upper case; `DnaSequence` overload = string overload | `FullPairwiseAlign.cpp` (`n == 0 \|\| m == 0 → 1.0`) |
| CW6 | gap penalties are parameters (free gaps bridge an insertion); invalid symbol / negative / NaN penalty / null throw | contract |
| CW7 | progressive and iterative rows with `ClustalWAffine` equal the independent Python on 140 sets × 4 schemes; ≥ 5 sets differ from `Linear` | independent Python (NW, profile DP, exact-rational UPGMA, tree-partition refinement) |
| CW8 | default options = historical behaviour (progressive, iterative, consistency); consistency with ClustalW distances spells its inputs; undefined mode throws; two sequences identical in both modes | regression |
| CW9 (MCP) | `distance = clustalw` gives the discriminating set's ClustalW rows, `linear` the old rows, bad value throws | Python oracle |


---

# Addendum: Affine-gap MSA (audit A1-10, B09 F52)

**Class:** `SequenceAligner_MultipleAlignAffine_Tests` (16 tests) + `Seqeron.Mcp.Alignment.Tests.MultipleAlignTests` (2 `gapModel` tests).
**Subject:** `MsaOptions.GapModel = MsaGapModel.Affine` on `MultipleAlign`, `MultipleAlignAnchored`, `MultipleAlignProgressive`, `MultipleAlignIterative`, `MultipleAlignConsistency` and the objective `SequenceAligner.SumOfPairsScore(rows, scoring, gapModel)` (natural affine sum of pairs, Altschul 1989). Default (`Linear`) unchanged.

| ID | Test | Source / oracle |
|----|------|-----------------|
| AF1 | `SumOfPairsScore` (linear and affine) equals the independent Python re-score on 453 random gapped MSAs; affine SP never exceeds the sum of the Biopython 1.88 pairwise optima | Altschul 1989 definition; Biopython `PairwiseAligner(mode='global')` |
| AF2 | hand-derived example and run semantics (gap-gap columns skipped, a gap in row i followed by a gap in row j = two runs, run continues across gap-gap columns) | definition |
| AF3 | SP of the optimal `GlobalAlignAffine` rows = `Score` (k = 2 objective = Gotoh score) | F1 |
| AF4 | rows of the exact optimum of 260 tiny sets score to the optimum under the C# objective | exact DP over (i, j, l, run state per pair), validated by exhaustive enumeration (lengths ≤ 4 in the generator) |
| AF5 | no method exceeds the exact optimum (5 methods x 260 sets); k = 2: star, progressive, iterative equal the optimum; 3-sequence optimum rate recorded (170 / 189 / 189 of 227) | same |
| AF6 | affine star / progressive / iterative / consistency rows equal the independent Python implementations on 150 sets x 7 schemes | independent Python (Gotoh, SWG, Gusfield merge, UPGMA, affine profile DP, edge refinement, T-Coffee extension) |
| AF7 | two sequences: star/progressive/iterative score and progressive rows equal `GlobalAlignAffine` (120 random pairs x 4 schemes) | F1 / Biopython |
| AF8 | a 10-nt indel costs one opening (affine 122 vs linear 138 on the hand-built trio) | hand-derived |
| AF9 | default options are linear and every method is unchanged; rows spell inputs, equal length, `TotalScore` = `SumOfPairsScore`; iterative ≥ progressive; GapOpen 0 makes both objectives equal; invalid model throws; empty/single trivial | contract |
| AF10 (MCP) | `gapModel=affine` honours `gapOpen` (66 + 2·(46 − 18) vs linear 66 + 2·(46 − 10)); invalid value throws on all five tools | hand-derived |


---

# Addendum: guide trees (audit A1-12, B09 F53) and anchor chaining (audit A1-16, B09 F54)

**Classes:** `SequenceAligner_GuideTree_Tests` (18 tests), `AnchorBasedAligner_ChainEquivalence_Tests` (5), `Seqeron.Mcp.Alignment.Tests.MultipleAlignTests` (2 `guideTree` tests).
**Subject:** `MsaOptions.GuideTree` (`Upgma` default / `NeighborJoining`), the canonical `PhylogeneticAnalyzer.BuildTreeFromMatrix` + `TreeBuildOptions` (`TieTolerance`, `TieOrder`), `Seqeron.Genomics.ClustalW.ClustalWAligner.BuildProgressiveGuideTree` / `BuildClustalWNeighborJoiningGuideTree` (internal); `AnchorBasedAligner.ChainAnchors`.

| ID | Test | Source / oracle |
|----|------|-----------------|
| GT1 | UPGMA guide tree equals the removed private implementation on 900 random / integer-tie / tenth-tie / ClustalW-like matrices (k = 2-14) | former code kept in the test as the oracle |
| GT2 | hand-run UPGMA ties: d(0,3) = d(1,2) → ((0,3),(1,2)); rounding-noise ties go to the lowest pair | hand-derived |
| GT3 | canonical NJ = Biopython 1.88 `DistanceTreeConstructor().nj` (edge by edge, ≤ 1e-6) and canonical UPGMA = scipy `linkage('average')` on 400 random matrices each | Biopython / scipy (`generate_guidetree_biopython_oracle.py`) |
| GT4 | ClustalW NJ: the unrooted tree (|b| < 1e-4 → 0, 5 decimals) equals the `.dnd` of `clustalw -ALIGN -MAXDIV=0 -NEWTREE` and the merge sizes of the rooted tree equal "Group n: Sequences: s" on 420 DNA sets | clustalw 2.1 (`generate_clustalw_guidetree_oracle.py`) |
| GT5 | the oracle covers 2-11 sequences, > 20 negative NJ branches, > 30 sets with duplicate sequences (tied distances) | coverage guard |
| GT6 | two sequences → the single step (0,1); fewer than two → ArgumentOutOfRange | contract |
| GT7 | `TreeBuildOptions`: default = parameterless overload (100 random matrices × UPGMA/NJ); `SecondIndexMajor` changes a tied NJ topology (5-taxon integer matrix found by exhaustive search; splits {0,4},{2,3} vs {1,3},{2,4}); tolerance turns 1e-12 noise into a tie | hand-run Saitou-Nei |
| GT8 | `GuideTree` default = Upgma, explicit Upgma identical rows (40 sets); NJ gives structurally valid MSAs for progressive / iterative / consistency, both distance modes (80 sets), iterative ≥ progressive; non-ultrametric 5-taxon example ((((4,3),2),(0,1)), steps 2,3,2,5); undefined enum throws | invariants |
| GT9 | `Phylogenetics` assembly does not reference `Alignment`, `Alignment` references `Phylogenetics` (plus the solution builds with 0 errors and the Architecture tests stay green) | layering |
| GT10 (MCP) | `guideTree=nj` returns the NJ rows (hand-set where UPGMA and NJ differ: SP 32 vs 28), `upgma` the old rows, aliases accepted, bad value throws on all three tools | library call |
| CH1 | `ChainAnchors` = the O(a²) scan (kept as oracle) on 1 500 random sets (coordinate ranges 6-600, lengths 4-80: dense overlaps and ties to sparse) | former code |
| CH2 | same on 400 MEM-like sets (backbone + repeat copies on shifted diagonals + noise) and 2 × 3 000 anchors | former code |
| CH3 | same on 12 adversarial shapes (identical anchors, same start, nested in one long anchor, anti-diagonal, staircase, shifted diagonals, one-sided overlaps, duplicates, empty, single, invalid entries) | former code |
| CH4 | 10⁵ anchors: chain strictly colinear and non-overlapping, completes in seconds (the O(a²) scan needs ~5·10⁹ tests) | timing / invariant |

---

# Addendum: ClustalW fast pairwise stage and ClustalW multiple alignment (audit A1-15b / A1-10b, B09 F55 / F56)

**Classes:** `SequenceAligner_ClustalWQuick_Tests` (10 tests), `SequenceAligner_ClustalWMultiple_Tests` (9), `SequenceAligner_GuideTree_Tests` (unchanged, now run on ClustalW's NJ arithmetic), `Seqeron.Mcp.Alignment.Tests.MultipleAlignTests` (2 new) and `ToolRegistrationContractTests` (`multiple_align_clustalw`).
**Subject:** `Seqeron.Genomics.ClustalW.ClustalWAligner.ClustalWQuickPairwiseAlign` / `MsaDistanceMode.ClustalWQuick` / `MsaOptions.QuickPairwise`, `Seqeron.Genomics.ClustalW.ClustalWAligner.MultipleAlignClustalW(sequences, ClustalWOptions?, ScoringMatrix?)`, `Seqeron.Genomics.ClustalW.ClustalWAligner.ClustalWNeighborJoining` (internal).

| ID | Test | Source / oracle |
|----|------|-----------------|
| CQ1 | printed `Score:` (or "Not Aligned") of `clustalw -QUICKTREE -ALIGN` equals `ClustalWQuickPairwiseAlign` on 8 257 pairs of 605 sets (k-tuple 1-4, -WINDOW/-TOPDIAGS/-PAIRGAP/-SCORE variants, IUB-N sets, "(Partial alignment)" sets) | installed `clustalw` 2.1 (`generate_clustalw_quick_oracle.py`) |
| CQ2 | the oracle covers k = 1-4, absolute scores, "Not Aligned", explicit pair gaps and reaches the partial-alignment exit | coverage guard |
| CQ3 | rows run with ClustalW's defaults (2 / 4 / 4 / 5) equal a parameterless call; the pair gap of `-KTUPLE=2` alone is 6 (27.5862 vs 25.8621 on a hand-run pair) | clustalw binary |
| CQ4 | hand run: 92.5926 / 27.7778 / 27.7778 | clustalw binary |
| CQ5 | score / distance consistency, defaults, contracts (null, invalid symbol, k-tuple range, window / topdiags / pair gap ≥ 1, maximum length < sequence length, empty, shorter than k) | contract |
| CQ6 | `MsaDistanceMode.ClustalWQuick` gives valid MSAs on 60 sets and changes some guide trees; options reach the guide stage; default distance unchanged | invariants |
| CM1 | rows of `MultipleAlignClustalW` equal `clustalw -TYPE=DNA -ALIGN -OUTPUT=FASTA -OUTORDER=INPUT` on 1 000 sets with option variants | installed `clustalw` 2.1 (`generate_clustalw_msa_full_oracle.py`) |
| CM2 | coverage guards: every option (-GAPOPEN, -GAPEXT, -TRANSWEIGHT, -MAXDIV, -NOWEIGHTS, -NEGATIVE, -QUICKTREE, -KTUPLE, -WINDOW, -TOPDIAGS, -PAIRGAP, -PWGAPOPEN, -PWGAPEXT) in > 20 sets, two-sequence sets, ≥ 14-sequence sets, IUB codes, duplicates | coverage guard |
| CM3 | each mechanism changes the rows on many oracle sets when switched off (weights, delayed divergent sequences, transition weight, negative matrix, gap penalties, fast pairwise stage) — equality is not an accident of easy inputs | discrimination |
| CM4 | hand-run three-sequence example; rows spell the inputs, equal length, input order | clustalw binary / invariant |
| CM5 | contracts (null, empty, single, invalid symbol, empty sequence, negative / NaN penalties, undefined mode, k-tuple range); `DnaSequence` overload = string overload = lower case; defaults = ClustalW DNA defaults; GAPEXT stored as float | contract |
| CM6 (MCP) | `multiple_align_clustalw` delegates (defaults and every option), bad distance / sequence / negative penalty throws; registered in the contract list | library call |
| TC1 | rows of `MultipleAlignTCoffee` equal `t_coffee -seq -lib -usetree -relax_lib {1,0} -output fasta_aln -n_core 1` on 800 committed sets (400 random DNA sets x relax 1/0; k = 3-6; libraries of this repository ("rand") and of the program ("binary")) | installed `t_coffee` 13.41 (`generate_tcoffee_oracle.py`) |
| TC2 | oracle coverage guard (rows >= 780, both relax modes, both library kinds, k = 3..6); rows spell the inputs with equal length; contracts (null, library size mismatch, empty sequence, tree not a permutation, pair outside sequence, self pair) | coverage / contract |
| TC3 | `MsaOptions.ConsistencyEngine` default = `PaperExtension` and unchanged; `TCoffeeLinked` yields a valid deterministic MSA; MCP `consistencyEngine` (`paper` default, `tcoffee`, bad value throws) | invariants |

---

## 2026-11 audit round 1 (A1-11, B09 F60): exact sum-of-pairs optimum

`SequenceAligner.MultipleAlignExact` / `MultipleAlignExactWithStatistics` (+ `MsaOptions.ExactMaxStateCells`, `ExactCarrilloLipman`, record `ExactMsaResult`; MCP `multiple_align_exact`). Class `SequenceAligner_MultipleAlignExact_Tests`, oracle `TestData/Alignment/msa_exact_oracle.tsv` (804 sets, k = 2..5, both objectives; two independent Python exact programs = exhaustive enumeration = Biopython for k = 2; `scripts/alignment/generate_msa_exact_oracle.py`).

| ID | Test | Expected | Source |
|----|------|----------|--------|
| EX1 | `Oracle_OptimalRows_ScoreToTheOptimum_UnderTheObjective` | the oracle's rows score (`SumOfPairsScore`) to its optimum | independent Python |
| EX2 | `ExactOptimum_EqualsTheIndependentOracle_WithAndWithoutCarrilloLipman` | optimum of all 804 sets with and without the bound; rows spell the inputs; visited <= lattice | oracle |
| EX3 | `TwoSequences_AreGlobalAlign_AndGlobalAlignAffine_RowForRow` | k = 2 rows and score = `GlobalAlign` / `GlobalAlignAffine` | canonical |
| EX4 | `Heuristics_NeverExceedTheExactOptimum_AndTheirOptimalShareIsRecorded` | star, progressive, iterative, consistency, anchored <= optimum; optimal share recorded (Evidence) | exact optimum |
| EX5 | `ExactOptimum_EqualsExhaustiveEnumeration_OfTinySets_LinearAndAffine` | 120 tiny k = 3, 4 sets vs an in-test enumeration of every column sequence | definition |
| EX6 | `CarrilloLipman_PrunesSimilarSequences_AndKeepsTheOptimum`, `CarrilloLipman_AgreesWithTheFullLattice_OnMediumSets` | similar k = 4 set: visited < 1 % of > 2 M cells; pruned = full lattice on 12 medium sets | Carrillo-Lipman 1988 |
| EX7 | `IdenticalSequences_ScoreIsPairCountTimesLengthTimesMatch`, `Result_IsDeterministic_AndExactMsaResultCarriesTheBound` | 5 identical sequences: 10 x len x match, one diagonal corridor; k = 4 has 75 states | hand |
| EX8 | `ComplexityGuard_ThrowsClearException_InsteadOfExhaustingMemory`, `TooManySequences_AndNullAndTrivialInputs` | clear `ArgumentException` naming `ExactMaxStateCells`; > 8 / > 6 sequences; null / empty / single / empty member | contract |
| EX9 (MCP) | `GlobalCoOptimalAndExactMsaTests.MultipleAlignExact_*` | >= heuristics, lattice / visited reported, k = 2 = `global_align_affine`, guard, validation | library call |

---

## 2026-11 audit round 1 (A1-14, B09 F61): protein / substitution-matrix multiple alignment

`MultipleAlign*(IEnumerable<ProteinSequence> | IEnumerable<string>, MatrixScoring, MsaOptions?)` for the star, anchored, progressive, iterative, consistency (both engines) and exact aligners, `MatrixSumOfPairsScore`, `MultipleAlignmentResult.ExactTotalScore`, `ExactMsaResult.ScoreScale`; MCP `type = dna | protein`, `matrix` on `multiple_align*`. Class `SequenceAligner_MultipleAlignMatrix_Tests`; oracles `TestData/Alignment/msa_matrix_sp_oracle.tsv`, `msa_matrix_exact_oracle.tsv`, `msa_matrix_oracle.tsv` (`scripts/alignment/generate_msa_matrix_oracle.py`, independent Python, exact rationals; Biopython 1.88 pairwise optima) and `tcoffee_protein_oracle.tsv` (`t_coffee`).

| ID | Test | Expected | Source |
|----|------|----------|--------|
| MX1 | `MatrixSumOfPairsScore_MatchesIndependentRescore_AndRespectsPairwiseOptimumBound`, `_HandDerivedExample`, `_Validation` | 420 random gapped protein / IUPAC-DNA MSAs: linear and affine SP equal the independent re-score and stay below the sum of the Biopython pairwise optima; BLOSUM62 hand examples incl. EMBOSS 10 / 0.5 (-10, -10.5); null / length / alphabet / model errors | independent Python, Biopython |
| MX2 | `MultipleAlignExact_EqualsTheOracleOptimum_AndItsRowsAchieveIt`, `_Rows_...`, `_PruningDoesNotChangeTheOptimum_AndStatisticsAreScaled` | optimum of 308 sets (k = 2: Biopython; k = 3, 4: lattice DP; tiny sets: enumeration) = `ExactTotalScore`, rows re-score to it, with and without Carrillo-Lipman; k = 2 rows = `GlobalAlign(Affine)`; `ScoreScale` 2 for gaps in halves | oracle |
| MX3 | `Aligners_EveryRowEqualsTheIndependentPythonImplementation` | star / anchored / progressive / iterative / consistency rows of 238 sets (BLOSUM62, PAM250, EDNAFULL; linear / affine; fractional gaps) equal the Python implementation (>= 1 150 row checks); `ExactTotalScore` = `MatrixSumOfPairsScore` of the rows | independent Python |
| MX4 | `TwoSequences_EveryMethodIsAnOptimalPairwiseAlignment`, `ConsistencyEngineTCoffeeLinked_...` | k = 2: star / progressive / iterative score = pairwise optimum, star rows = the pairwise alignment; TCoffeeLinked valid on protein | canonical / Biopython |
| MX5 | `MatrixPath_WithMatchMismatchMatrix_ReproducesTheScalarAligners` | a +2 / -3 matrix over ACGT with integer gaps gives the same rows, score and consensus as the scalar aligners for all six methods (40 sets x linear / affine) | no-second-implementation guard |
| MX6 | `Overloads_...`, `ConsensusIsTheColumnMajority_...`, `TrivialInputs_...`, `InvalidInput_...`, `ScoreIsExactForFractionalGaps_...` | protein = string overload = lower-case input; consensus ties; empty / single input; null, '-', digit, positive / NaN / too fine gap, bad iterations / gap model, > 8 sequences; 8.5 -> 9 rounding, cheap gaps beat a mismatch | contract / hand |
| TC4 | `MultipleAlignTCoffee_Protein_EveryRowEqualsTheProgram` | 320 rows of `t_coffee` 13.41 on 160 random protein sets (explicit libraries incl. the program's own BLOSUM library, random trees, relax 1 / 0) reproduced | installed `t_coffee` |
| MX7 (MCP) | `MultipleAlignTests.MultipleAlign_Protein_...`, `MultipleAlignExact_Protein_...`, `MultipleAlign_TypeAndMatrix_AreValidated` | every tool delegates to the matrix overload (default BLOSUM62, PAM250, EDNAFULL IUPAC DNA), `exactTotalScore` / `scoreScale`, type / matrix combinations validated, fractional gaps need a matrix | library call |

---

## 2026-11 audit round 1 (A1-15b part b, B09 F62): ClustalW PROTEIN pairwise stages

`ClustalWPairwiseAlign(a, b, ClustalWProteinPairwiseOptions)` (matrix GONNET / BLOSUM / PAM / ID, `GapOpen` 10, `GapExtend` 0.1), `ClustalWQuickPairwiseAlign(a, b, ClustalWSequenceType.Protein, ClustalWQuickOptions?, int?)`, `SubstitutionMatrix.ClustalWGonnet250 / ClustalWBlosum30 / ClustalWPam350 / ClustalWIdentity`, `MsaOptions.ClustalWProtein` (protein `MatrixScoring` + `MsaDistanceMode.ClustalWAffine | ClustalWQuick`); MCP `pwMatrix`, `pwGapOpen`, `pwGapExtend` (+ protein k-tuple defaults) on `multiple_align_progressive | iterative | consistency`. Class `SequenceAligner_ClustalWProtein_Tests`; oracles `TestData/Alignment/clustalw_protein_pairwise_oracle.tsv`, `clustalw_protein_quick_oracle.tsv`, `msa_matrix_clustalw_oracle.tsv`, `clustalw_protein_matrices_reference.tsv` (`scripts/alignment/generate_clustalw_protein_pairwise_oracle.py`, installed `clustalw` 2.1).

| ID | Test | Expected | Source |
|----|------|----------|--------|
| CP1 | `FullStage_PrintedScoreIdentitiesAndDpScore_MatchClustalW21Oracle` | printed `Score:`, identity count and DP score of 4 204 pairs (4 matrices x 10 gap variants, B/Z/X, low-complexity / repeat pairs) | installed `clustalw -TYPE=PROTEIN -ALIGN` + Python port with `matrices.h` |
| CP2 | `FullStage_AlignedRows_RescoreBelowOrToTheDpScore`, `FullStage_OracleCoversMatricesGapsAndResidues` | the Myers-Miller rows never re-score above the DP optimum, and equal it for gap-free / one-gap paths; oracle covers every matrix, >= 9 gap variants, ambiguity residues, the identity matrix (avg 0) branch and discriminates the matrix | invariant / coverage |
| CP3 | `FullStage_HandRunExample_PrintsSameScores`, `FullStage_Contracts` | 40 / 38 / 31 on three globin fragments; null, J, '*', digit, negative / NaN gap, undefined matrix, empty (distance 1), case, `ProteinSequence` overload, O/U accepted, protein defaults | clustalw binary / contract |
| CP4 | `MatrixTables_EqualTheirCanonicalReferences`, `MatrixTables_AreSymmetricWithTheClustalWAlphabet` | BLOSUM30 = EMBOSS EBLOSUM30 (23 x 23), GONNET250 = round(10 x Biopython GONNET1992) (20 x 20) = 929 cells; all four tables symmetric over `ABCDEFGHIKLMNPQRSTVWXYZ`; anchor values | EMBOSS / Biopython |
| CP5 | `QuickStage_PrintedScore_MatchesClustalW21Oracle`, `QuickStage_DefaultOptions_...`, `QuickStage_OracleCoversTheParameterSpace`, `QuickStage_HandRunExample_...`, `QuickStage_Contracts_AndDnaDelegation` | `Score:` of 3 774 `-QUICKTREE` pairs (k-tuple 1-2, window / topdiags / pairgap / absolute score, 357 "Not Aligned"); parameterless call = defaults 1 / 5 / 5 / 3; 34.0426 / 38.2979 / 26.2295 hand run; protein k-tuple <= 2, DNA type delegates | installed `clustalw -TYPE=PROTEIN -QUICKTREE -ALIGN` |
| CP6 | `ClustalWAffineDistance_ProteinMsaRows_EqualTheIndependentPythonImplementation`, `ClustalWAffineDistance_ChangesTheRowsOfManySets`, `QuickAndNeighbourJoining_ProteinMsa_AreValid_...`, `ProteinDistance_WithResiduesClustalWDoesNotRead_...` | progressive / iterative / consistency rows with the ClustalW protein distance (UPGMA) equal the independent Python implementation on 60 sets x 3 methods; the distance changes rows; quick / NJ variants valid; '*' rejected; EDNAFULL uses the DNA stage | independent Python |
| CP7 (MCP) | `MultipleAlignTests.MultipleAlign_Protein_ClustalWDistance_DelegatesWithTheProteinPairwiseOptions` | `pwMatrix` / `pwGapOpen` / `pwGapExtend` / protein k-tuple defaults reach the library; bad `pwMatrix` throws | library call |

## 2026-11 audit round 1 (A1-10c part b, B09 F63): ClustalW PROTEIN profile stage (`MultipleAlignClustalW` for amino acids)

`MultipleAlignClustalW(IEnumerable<ProteinSequence> | IEnumerable<string>, ClustalWProteinOptions, MatrixScoring?)` (matrix series `-MATRIX` GONNET / BLOSUM / PAM / ID chosen per profile pair by percent identity, `-GAPOPEN 10 -GAPEXT 0.2`, `-NOPGAP`, `-NOHGAP`, `-NOVGAP`, `-GAPDIST`, `-HGAPRESIDUES`, `-NEGATIVE`, `-MAXDIV`, `-NOWEIGHTS`, pairwise stage `-PWMATRIX/-PWGAPOPEN/-PWGAPEXT/-QUICKTREE/-KTUPLE/-WINDOW/-TOPDIAGS/-PAIRGAP`), `SubstitutionMatrix.ClustalWBlosum40 / 45 / 80`, `ClustalWPam20 / 60 / 120`, `ClustalWGonnet40 / 80 / 120 / 160 / 350`, MCP `multiple_align_clustalw type=protein`. Fixture `SequenceAligner_ClustalWProteinMultiple_Tests` (13 tests) + `MultipleAlignTests` (MCP, +1).

| ID | Test | Expected | Source |
|----|------|----------|--------|
| PM1 | `MultipleAlignClustalW_Protein_Rows_EqualClustalW21_OnAllOracleSets` | every output row of `clustalw -TYPE=PROTEIN -ALIGN -OUTPUT=FASTA -OUTORDER=INPUT` on 1 000 protein sets (2-25 sequences, <= 365 residues, 20 option variants; two `-NOVGAP` sets with the forced gdist of the uninitialised C++ member) | installed `clustalw` 2.1 |
| PM2 | `..._UninitialisedGdist_OnlyTheDocumentedSetsNeedAnOverride`, `..._UninitialisedGapDistances_AreIgnoredWithoutVariableRegionPenalties` | without any override exactly the sets 368 and 915 differ from the binary, both `-NOVGAP`; the override list is ignored without `-NOVGAP` | `-DEBUG=5` profile dumps of the binary |
| PM3 | `..._OracleCoversEveryOptionAndTheSpecialPaths`, `..._EachMechanism_ChangesRowsOnManyOracleSets` | > 20 oracle sets per option and per `-MATRIX`, 2-sequence / >= 14-sequence / >= 100-residue / B Z X O U / duplicate sets; for every mechanism (residue-specific, hydrophilic, variable-region penalties, gap distance, BLOSUM / PAM / ID series, negative, weights, delayed sequences, fast stage, gap penalties, pairwise matrix) many sets change rows when it is switched | coverage |
| PM4 | `..._HydrophilicResidues_AreTruncatedToNineLetters` | `MAXHYDRESIDUES` = 9: 12 letters = their first 9; empty / lower-case list keeps / equals the default | `UserParameters::setHydResidues` + clustalw.h |
| PM5 | `..._Invariants_...`, `..._ProteinSequenceOverload_EqualsStringOverload_AndLowerCase`, `..._Contracts`, `..._DefaultOptions_AreClustalWProteinDefaults`, `MultipleAlignClustalW_DnaStringOverload_StillSelectsTheDnaStage` | rows spell the inputs, equal length, input order; `ProteinSequence` = string = lower-case; null / J / `*` / empty / negative or NaN penalty / undefined enum / k-tuple 3 throw; defaults GONNET 10 / 0.2, pairwise 10 / 0.1, maxdiv 30, gapdist 4, `GPSNDQEKR`; the DNA overload is unchanged | contract |
| PM6 | `SeriesMatrices_EqualEmbossDataFiles_OnEveryCell`, `SeriesMatrices_GonnetTables_AreSymmetricAndOnTheClustalWAlphabet` | BLOSUM40 / 45 / 80, PAM20 / 60 / 120 / 350 and BLOSUM62 (= `blosum62mt2` / 2) equal EMBOSS EBLOSUM40/45/80/62, EPAM20/60/120/350 on all 8 x 529 cells; GONNET tables symmetric over `ABCDEFGHIKLMNPQRSTVWXYZ`, anchor values of `matrices.h` | EMBOSS data files |
| PM7 (MCP) | `MultipleAlignTests.MultipleAlignClustalW_Protein_DelegatesToTheProteinClustalWPort_AndParsesEveryOption` | default `type=protein` rows = clustalw (set 20); every option reaches the library; bad `type` / `matrix` / `pwMatrix` / `scoreMatrix` / residue J / negative gap throw; DNA defaults unchanged by the protein parameters | library call |


## 2026-11 audit round 1 (A1-10d file part, B09 F64): ClustalW user matrix files

`ClustalWUserMatrix.Parse` / `ClustalWMatrixFile.Parse` (`-MATRIX=file`, `-PWMATRIX=file`, `CLUSTAL_SERIES` files) feeding `ClustalWProteinOptions.UserMatrix / UserMatrixSeries` and `ClustalWProteinPairwiseOptions.UserMatrix`; test class `SequenceAligner_ClustalWUserMatrix_Tests` (15 tests), oracle `TestData/Alignment/clustalw_user_matrix_oracle.tsv` (240 sets, matrix files embedded).

| ID | Test | Expected | Source |
|----|------|----------|--------|
| UM1 | `MultipleAlignClustalW_UserMatrixFiles_Rows_EqualClustalW21_OnAllOracleSets` | every output row of `clustalw -TYPE=PROTEIN -ALIGN -MATRIX=file / -PWMATRIX=file` on 240 sets (single, series, pairwise, both; integer / float / unlabelled / tab / subset / shuffled / junk-triangle / quirk matrices; option variants) | clustalw 2.1 binary |
| UM2 | `ClustalWPairwiseAlign_UserMatrixFile_Scores_EqualClustalW21_OnAllOraclePairs` | the printed `Sequences (i:j) Aligned. Score:` of > 2 000 pairs (full stage) | clustalw 2.1 binary |
| UM3 | `UserMatrixOracle_CoversEveryFormatAndPath`, `UserMatrixFiles_ChangeRowsAgainstBuiltInMatrices_OnManyOracleSets`, `SeriesAndSingleMatrix_AreDistinctPaths_OnTheOracle` | > 60 series / > 30 single / > 60 `-PWMATRIX` sets, float / tab / comment layouts, quick and negative variants; user matrices change the rows of > 20 % of the sets; series and first-entry-only differ | oracle design |
| UM4 | `Parse_NcbiLayout_GivesTheCanonicalMatrix`, `Parse_LabelledAndUnlabelledRows_AreTheSameMatrix`, `Parse_FloatingPointRows_AreScaledByTenAndTruncated_PerRow`, `Parse_OnlyTheLowerTriangleIsRead`, `Parse_CommentsBlankLinesAndTrailer_AreSkipped` | BLOSUM62 file = `SubstitutionMatrix.Blosum62` on 23 x 23 cells; per-row x10 and truncation (25, -5, 30, 1, 0, 4); upper triangle ignored; `#` / `!` handling | `SubMatrix::readUserMatrix` |
| UM5 | `Parse_MalformedFiles_AreRejectedLikeClustalW`, `Parse_UnknownHeaderLetters_AreAcceptedWithAShiftedTable_AsInClustalW`, `MatrixFile_Series_ParsesEntriesAndFollowsClustalWsRules`, `MatrixFile_Series_ReadsAtMostTenMatrices` | no `*` row / header only / series where one matrix is expected / short row -> `FormatException` (the messages of the installed binary); J header = `Cross -1`; limits, ignored lines, 10-entry cap | binary + source |
| UM6 | `FromSubstitutionMatrix_EqualsTheParsedFile_AndDrivesTheAlignmentIdentically` | a canonical `SubstitutionMatrix` = the equivalent file | API |
| UM7 (MCP) | `MultipleAlignTests.MultipleAlignClustalW_Protein_UserMatrixFiles_EqualClustalW_AndAreValidated` | `matrixFile` + `matrixFiles` (series) = clustalw rows of oracle set 11; `matrixFile` / `pwMatrixFile` single; missing series file / no header / series as `pwMatrixFile` throw | oracle + library call |

## 2026-11 audit round 1 (A1-10d part 2, B09 F67): ClustalW end-gap options of the profile stage + the program's abort

`ClustalWOptions` / `ClustalWProteinOptions` `UseEndGaps` (`UserParameters::useEndGaps`) and `EndGapPenalties` (`endGapPenalties`), and `ClustalWAbortedException` (first-pass profile score < 0 -> ClustalW writes no output); test class `SequenceAligner_ClustalWEndGaps_Tests` (9 tests), oracle `TestData/Alignment/clustalw_end_gaps_oracle.tsv` (340 sets x 4 modes = 1 360 rows; 68 of them `ABORT`), produced by the user-run Docker package `docs/Validation/review-2026-09/handoff/A1-10d` (`clustalw` 2.1+lgpl-7 with one edit: the `-ENDGAPS` handler reads `CW_USEENDGAPS` / `CW_ENDGAPPEN`; control runs = installed binary on 340 / 340 sets).

| ID | Test | Expected | Source |
|----|------|----------|--------|
| EG1 | `MultipleAlignClustalW_EndGapModes_RowsEqualClustalW_OnAll340Sets` (control, useendgaps) | every output row of the 340 sets (120 DNA + 220 protein, option variants incl. `-QUICKTREE`) | patched clustalw 2.1 |
| EG2 | `MultipleAlignClustalW_EndGapPenaltyModes_RowsEqualClustalW_OnAll306SetsAndAbortOn34` (endgappen, both) | 306 sets: every row; the 34 sets (31 DNA + 3 protein) without an output file raise `ClustalWAbortedException` | patched clustalw 2.1 (MSA.cpp 150-155, Clustal.cpp 205-208) |
| EG3 | `Abort_IsRaisedExactlyForTheProgramsNoOutputSets_AndNeverWithoutEndGapPenalties`, `Abort_ScoresOfAbortingSetsAreNegativeIntegers` | `Score` <= -1 and `Group` >= 1 in the exception and its message; the same sets align without end-gap penalties | source + oracle |
| EG4 | `OracleHasEveryModeForEverySet`, `OracleDiscriminatesTheOptions`, `ControlMode_EqualsTheDefaultOptions` | 340 x 4 rows, 68 aborts; `useendgaps` changes > 100 sets, `endgappen` / `both` > 150; defaults = control | oracle design |
| EG5 (MCP) | `MultipleAlignTests.MultipleAlignClustalW_EndGapOptions_DelegateAndAbortIsExplicit` | `useEndGaps` / `endGapPenalties` = library rows of oracle sets; the aborting set fails with the 'abandons the alignment' error | oracle + library call |

## 2026-11 audit round 1 (A1-10d part 3, B09 F68): ClustalW nucleotide matrices (`-DNAMATRIX`, `-PWDNAMATRIX`, `-TRANSWEIGHT`)

`ClustalWOptions.DnaMatrix / PairwiseDnaMatrix / UserDnaMatrix / PairwiseUserDnaMatrix / UserDnaMatrixUse`, `ClustalWDnaPairwiseOptions`, `Seqeron.Genomics.ClustalW.ClustalWAligner.ClustalWPairwiseAlign(.., ClustalWDnaPairwiseOptions)`; test class `SequenceAligner_ClustalWDnaMatrix_Tests` (9 tests), oracle `TestData/Alignment/clustalw_dna_matrix_oracle.tsv` (360 sets: 125 command-line runs, 235 interactive-menu runs, matrix files embedded).

| ID | Test | Expected | Source |
|----|------|----------|--------|
| DM1 | `MultipleAlignClustalW_DnaMatrices_Rows_EqualClustalW21_OnAllOracleSets` | every output row of 345 sets (IUB / CLUSTALW built-ins, command-line files = ignored, menu files = applied, 13-17 letter headers); the short-header (undefined behaviour) sets: all but <= 2 equal | clustalw 2.1 binary |
| DM2 | `MultipleAlignClustalW_DnaMatrices_GroupScores_EqualClustalW21_OnAllOracleSets` | the 1 393 printed first-pass `Group g: Sequences: n Score: s` / `Delayed` lines (pin the profile matrix and the 0.66 gap scale) | clustalw 2.1 binary |
| DM3 | `ClustalWPairwiseAlign_DnaMatrices_Scores_EqualClustalW21_OnAllOraclePairs` | 3 485 printed pairwise `Score:` (full stage; IUB / CLUSTALW / user pairwise matrices, `-TRANSWEIGHT`, gap variants) | clustalw 2.1 binary |
| DM4 | `MalformedMatrixFiles_AreRejectedLikeClustalW` | the 15 files that end clustalw (no `*` row, short row, series file, empty, too few rows) -> `FormatException` | clustalw 2.1 binary + F64 reader |
| DM5 | `Oracle_CoversEveryModeMatrixAndLayout`, `Oracle_DiscriminatesTheMatrixOptions`, `CommandLineUse_IgnoresTheFile_AppliedUses_It` | >= 330 sets / > 100 command-line (125) / > 150 menu (235); every option > 20 sets; tab / float / comment / short-header layouts; user matrices change the rows of > 1/3 and the group scores of > 2/3 of the menu sets, command-line files change nothing (all 75), CLUSTALW changes > 1/4 | oracle design |
| DM6 | `UserMatrixEqualToIub_BehavesLikeTheBuiltInMatrix`, `PairwiseOptions_Defaults_AndContracts` | a file holding `swgapdnamt` in packing order = the built-in IUB (profile and pairwise); defaults 15 / 6.66 / 0.5 / IUB / Applied; null / negative / NaN / unknown-enum contracts | API |
| DM7 (MCP) | `MultipleAlignTests.MultipleAlignClustalW_DnaMatrices_DelegateAndFollowClustalWsCommandLineAndMenu` | `dnaMatrixFile` = clustalw menu rows of oracle set 244 (applied), `commandline` = rows without the file, `dnaMatrix` / `pwDnaMatrix` = `clustalw`; bad names / series file / malformed file throw `ArgumentException` | oracle + library call |

## 2026-11 audit round 1 (A1-10c part a, B09 F65): MUSCLE 3.8.1551 progressive alignment

`MultipleAlignMuscle(...)` (`-maxiters 1 | 2`) with `MuscleOptions`; test class `SequenceAligner_Muscle_Tests` (20 tests). **The row-for-row oracle (the MUSCLE 3.8.1551 binary, user-run Docker package `handoff/A1-10c-muscle`) was returned and is equal on 420 / 420 sets: `SequenceAligner_MuscleOracle_Tests` (below).** Locked besides it:

| ID | Test | Expected | Source |
|----|------|----------|--------|
| MU1 | `LogExpectationScore_OfSingleResidueColumns_IsLnOfTheVtml200Entry_MinusCenter`, `LogExpectationScore_IsWeightedByOccupancy` | `ln(VTML_LA[a][b]) + 0.52` (A-A 2.25080, C-C 15.79469, A-C 1.31180); occupancy 0.5 halves the score | Edgar 2004 + `scorepp.cpp` / `params.cpp` |
| MU2 | `NucleotideScore_IsTheBlastzMatrixPlusCenter`, `WildcardCounts_FollowMsa2Cpp_IncludingTheNucleotideAxRQuirk` | A-A 91 + 60 ... ; B -> D + N, Z -> E + Q, X -> 1/20; DNA X -> G + A, N / R -> 0.05 x 4 | `nucmx.cpp`, `msa2.cpp` |
| MU3 | `KimuraDistance_FollowsTheFormulaAndTheDayhoffTable`, `Upgma_OnTheSourceTestMatrix_BuildsTheExpectedTree`, `Upgmb_UsesTheBiasedLinkage`, `ClustalWWeights_OnTheSourceExample`, `KmerDistance_IsZeroForIdenticalAndThreeWhenNoSextetIsShared` | `-ln(1 - p - p²/5)`, table entries 195 / 250 / 988, `10` above 93 %; `((0,1),(2,3)),4)` with edge lengths 1 1 2 2 6 5 3 10; 0.1 avg + 0.9 min; weights 0.2 0.2 1.0 1.1 / 2.5; k-mer distance 0 / 3 | source comments (`msadistkimura.cpp`, `upgma2.cpp`, `clwwt.cpp`) |
| MU4 | `NwSmall_FindsAnOptimalPath_ComparedWithExhaustiveEnumeration`, `NwSmall_AlignsIdenticalProfilesWithoutGaps_AndPlacesASingleDeletionAsOneGapRun` | the DP path is a best alignment under the position-specific open / close / extension model on 480 random profile pairs (enumeration of all paths) | `nwsmall.cpp` semantics |
| MU5 | `MultipleAlignMuscle_Rows_SpellTheInputs_HaveEqualLength_AndAreDeterministic`, `..._ProteinAndDnaOverloads_EqualTheStringOverload`, `..._TwoSequences_Stop...`, `..._MethionineHack_LetterRules_AndTreeOrder`, `..._Iteration2_RealignsOnlyChangedSubtrees_ButKeepsEveryRowValid`, `..._Options_AreValidated`, `..._ScoreModels_AndGapParameters_ProduceValidAlignments` | invariants, overloads, two sequences, M hack, letter rules, iteration 2 changes some drafts and `MaxTrees 0` = draft, option validation (`MaxIterations 3` -> `NotSupportedException`), LE / SP / SV / RNA sets | API contract |
| MU6 (MCP) | `MultipleAlignTests.MultipleAlignMuscle_DelegatesToThePort_ParsesEveryOption_AndValidates` | tool = library for every option, `auto` type, errors | library call |

### Addendum (audit A1-10c a + a2, B09 F69 / F70)

| ID | Test | Expected | Source |
|----|------|----------|--------|
| MO1 | `SequenceAligner_MuscleOracle_Tests.OracleHas420Sets_AllRun`, `Rows_EqualMuscle3` x420, `OutputOrder_EqualsMuscle3` x420 | rows (input order) and the order MUSCLE writes equal the MUSCLE v3.8.1551 binary on 420 sets (270 protein / 110 DNA / 40 RNA; `-maxiters 1|2`, `-le/-sp/-sv`, gap / center parameters, `-distance1`, `-cluster1/-cluster2`, `-sueff`, `-maxtrees 0`) | user-run Docker oracle `muscle3_oracle.tsv` |
| MO2 | `SequenceAligner_MuscleOptions_Tests`: `HenikoffWeights_...`, `HenikoffPbWeights_...`, `NoneWeights_...`, `GscWeights_...`, `ThreeWayWeights_...` | weights 0.375 / 0.25 / 0.375 (Henikoff, Henikoff-PB), uniform, GSC 0.25 / 0.25 / 0.5, three-way 0.2 / 0.2 / 0.6 (hand traces of `henikoffweight*.cpp`, `setgscweights.cpp`, `threewaywt.cpp`) | source; the program's weights verified on the round-2 oracle (MO10) |
| MO3 | `ObjScoreSp_...`, `ObjScoreSp_TerminalGaps_...`, `ObjScore_XpSpfAndSp_AreConsistent`, `FindAnchorCols_...` | SP objective 3.25 / 0.75, `-termgaps half / full / ext`, XP / SPF = SP, anchors 4 / 12 / 20 / 28 / 36 | `objscore2.cpp`, `spfast.cpp`, `anchors.cpp` |
| MO4 | `DistKmer20_4_...`, `DistKmer20_3_...`, `DistKbit20_3_CountsTheUnionOfTheBitVectorsPlusTheSecondVector`, `ScoreDist_...` | 0.25 / 0.99, 0.8 / 1, 8/9 / 1 (union of the bit vectors + the bits of the second vector again, as `CommonBitCount` does: verified by the round-2 oracle), 0 for identical | `fastdistkmer.cpp`, `fastdistjones.cpp`, `fastdistkbit.cpp`, `scoredist.cpp` |
| MO5 | `NeighborJoining_ReproducesAnAdditiveMatrix`, `FixRoot_PreservesPathLengths_AndRootsAsDocumented`, `DiffTrees_FindsTheMarriedSubtreesOfTheSourceExample` | path lengths = input matrix; root at the midpoint of the longest span; the program's min-average relation; diffs k, C, D | `clust.cpp`, `phy3.cpp`, `difftrees.cpp` |
| MO6 | `FormatG_...`, `MuscleRun_WritesTheTreeAndDistanceFilesInTheProgramFormat`, `MuscleRun_ComputeWeights_...`, `ParseUserTree_...`, `MuscleRun_UserTree_...`, `ReadMatrixFile_...`, `MuscleRun_UserMatrix_...` | `%g`, file formats, node numbering of the Newick reader, `-usetree` skips iteration 2, `-matrix` incl. the lost last column | `phytofile.cpp`, `phyfromfile.cpp`, `readmx.cpp` |
| MO7 | `Diags_Hydro_DoubleAffine_AndResourceOptions_HaveNoEffect`, `Iterations3AndAbove_*`, `ClusteringDistanceAndRootOptions_*`, `DistanceOfTheWrongKind_*`, `Brenner_*` | rows unchanged by the compiled-out options; valid alignments for 72 objective x weighting x anchors and 17 clustering / distance / root combinations | `muscle.h` (`VER_3_52 = 0`), `refinehoriz.cpp` |
| MO8 | `ProfileAlign_*`, `Refine_*`, `ScoreAlignment_*`, `NucleotideOnlyModes_*`, `LocalAlign_*`, `RefineWindows_*` | the MSA command lines; protein `-ppscore/-sw/-refinew` rejected (the program crashes) | `profile.cpp`, `refine.cpp`, `dosp.cpp`, `ppscore.cpp`, `local.cpp`, `refinew.cpp` |
| MO9 (MCP) | `MultipleAlignTests.MultipleAlignMuscle_NewOptions_AreParsedAndDelegated`, `MuscleMsaCommand_RunsEveryMode_...` | tool = library, every option parsed, errors | library call |

| MO10 | `SequenceAligner_MuscleOracleRound2_Tests.OracleHas630Sets_AllKindsPresent`, `Align_RowsWrittenOrderAndFiles_EqualMuscle3` x441, `CommandLine_EqualsMuscle3` x189 | rows in MUSCLE's written order, names, `-tree1/-tree2/-distmx1/-distmx2/-computeweights` files, `SP=%.4g`, `Score=%.4g`, the `-maketree` file and the `-profile/-refine/-refinew/-sw` rows equal the MUSCLE v3.8.1551 binary on 630 recorded sets (every option of MO2-MO8, `-maxiters` 3-16 and the default 8); the 23 runs the program refuses or crashes on are refused by the port with the matching exception (crash / `-stable` -> `NotSupportedException`, `Invalid DISTANCE_n` -> `ArgumentException`, `Clust::SetLeafCount(1)` / `g_MuscleWeights = 0` -> `InvalidOperationException`) | user-run Docker oracle `muscle3_r2_oracle.tsv` (`handoff/A1-10c-muscle-r2`, 638 sets, 8 of them recorded in round 3) |
| MO11 | `SequenceAligner_MuscleOracleRound3_Tests` (`Oracle_Has60Sets_TheIdsOfThePackage`, `TheEightRoundTwoGapIdsAreNowInTheRound3Oracle`, `Align_RowsWrittenOrderAndFiles_EqualMuscle3` x37, `CommandLine_EqualsMuscle3` x23) + `SequenceAligner_MuscleOptions_Tests.MuscleRun_UserMatrix_OnNucleotides_...` | the 8 `-matrix blosum62nostar` sets, `-matrix` on DNA / RNA (nucleotide alphabet then amino-acid SP run, MO11 R638-R645), one- / two-sequence profiles / trees / scores / refinements / alignments (the 10 crashes / errors are refused), `-le -sp -sv -spn` on both alphabets: equal on 60 / 60 sets of the muscle3 3.8.1551 binary (a crash of the program on a nucleotide `-matrix` run must come with `MuscleRunResult.ReferenceBehaviourUndefined`) | local run of the Debian `muscle3` package: `muscle3_r3_oracle.tsv` (`handoff/A1-10c-muscle-r3`, `scripts/alignment/generate_muscle3_r3_oracle.py`); fresh sample (uncommitted comparison) `scripts/alignment/muscle3_fresh_sample.py`: 1 800 / 1 800 |
| MO12 | `SequenceAligner_ConsistencyOptions_Tests` (5), MCP `multiple_align_consistency` | `MsaOptions.PrimaryLocalAlignments` (top-N Lalign alignments at their own identity, signal-added; 1 = the old library exactly) and `MsaOptions.SequenceWeights = TCoffee` (extended weight x min(w_i, w_j); mean weight 1; both engines) | independent re-derivation from `LocalAlignTopN` (EMBOSS matcher oracle, F47) and the program path's weight function (t_coffee oracle, F66); the paper engine as a whole has no t_coffee equivalent (audit A2-16, F93) |
| MO13 | `SequenceAligner_ClustalWTypeGuess_Tests` (500 oracle sets + hand cases), `SequenceAligner_ClustalWUpgma_Tests` (5), MCP `ClustalWAutoTypeUpgmaTests` (2) | `GuessClustalWSequenceType` (second sequence decides, >= 85 % A/C/G/T/U/N) equals the unit printed by the installed clustalw 2.1 on 500 sets; `-CLUSTERING=UPGMA` source port locked to hand-derived joins / heights / float weights (NO row oracle: the installed clustalw segfaults on every UPGMA run; Docker package `handoff/A2-14-clustalw-upgma`) | clustalw 2.1 `clustalw_type_oracle.tsv`; source of `tree/UPGMA` (audit A2-14, F92) |

**The options of MO2-MO8 are verified against the binary (MO10: 630 / 630 recorded sets equal after the fixes F76).** Round 3 (MO11, audit A2-1 / F89): 60 / 60 equal, `-matrix` for nucleotides implemented; a fresh sample of 1 800 sets is 1 800 / 1 800 equal.

## Addendum (audit A1-13b, B09 F66): T-Coffee 13.41 program pipeline

Class `SequenceAligner_TCoffeeProgram_Tests` (13 tests), oracle = installed `t_coffee` 13.41 (`scripts/alignment/generate_tcoffee_program_oracle.py`; TestData `tcoffee_program_library_oracle.tsv` 820 sets, `tcoffee_program_msa_oracle.tsv` 1 480 sets, `tcoffee_program_big_oracle.tsv` 2 sets of 100 / 101 sequences).

| ID | Test | Scenario | Expected | Source |
|----|------|----------|----------|--------|
| TP01 | `OracleFiles_AreComplete` | counts per method / type / sequence number | >= 60 libraries per (type, method), >= 200 alignment sets per headline profile | oracle |
| TP02 | `PrimaryLibrary_EveryPairEqualsTheProgram` | `-lib_only -out_lib` of slow_pair, lalign_id_pair, proba_pair and merges, DNA + protein | every pair, weight, count equal | `t_coffee` 13.41 |
| TP03 | `PrimaryLibrary_TwoMethods_IsNotTheUnion_WorkedExample` | GGATCACAG / CTACACTG, `-lalign_n_top 5` | the program's 9 / 13 / 10 entries (not the union of 14) | `t_coffee` 13.41 |
| TP04 | `SlowPair_MyersMiller_PlacesTheGapInside_WorkedExample` | TTTCAACTC vs TTTTCAACTC | `T-TTCAACTC` (library pairs 1-1, 2-3, ...) | `t_coffee` 13.41 |
| TP05 | `LalignTopAlignments_AreNonIntersecting_AndInScoreOrder` | TTTTCGAACTTC vs TTTTCAACTC, 4 alignments | scores 790 / 500 / 400 / 370, first alignment rows, no pair reported twice | `t_coffee` 13.41, Waterman-Eggert definition |
| TP06 | `GuideTree_EqualsTheProgram_OnEveryOracleSet` | trees of all sets of >= 3 sequences | equal | `t_coffee` 13.41 `Group` log |
| TP07 | `MultipleAlignTCoffeeProgram_EveryRowEqualsTheProgram` | 1 480 sets | every row equal | `t_coffee` 13.41 |
| TP08 | `..._HundredSequences_FastNeighborJoining_EqualsTheProgram` | 100 / 101 sequences | tree and rows equal | `t_coffee` 13.41 |
| TP09 | `..._RowsSpellTheInputs_AndHaveEqualLength` | DNA example, plain + slow,lalign | rows spell the inputs | invariant |
| TP10 | `..._Example_EqualsTheProgram` | 18-nt example, `slow_pair,lalign_id_pair` | the program's four rows | `t_coffee` 13.41 |
| TP11 | `..._DegenerateInputs`, `..._Contract_Errors` | none / one / two sequences, empty / gapped / RNA input, bad `lalign_n_top` | defined results / exceptions | contract |
| TP12 | `TCoffeeKtupSimilarity_IdenticalSequencesAre100_DisjointTuplesAre70` | `ktup_dist_mat` formula | 100 / 70 | source |


## Addendum (audit A1-13c / A1-13d, B09 F71-F75): command-line options of the T-Coffee 13.41 program

Oracle: `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/tcoffee_program_options_oracle.tsv` (`scripts/alignment/generate_tcoffee_options_oracle.py`, the installed `t_coffee` 13.41, `-n_core 1 -no_warning`): `feature`, `type`, the flag string, the sequences, the rows (input order; the output-file order for `-outorder aligned`) and the sequence names. `TCoffeeProgramOptions.FromCommandLine(flags)` (+ `Names`) is run on every row of the file.

| ID | Test (`SequenceAligner_TCoffeeOptions_Tests`) | Sets | Expected | Oracle |
|----|-----------------------------------------------|------|----------|--------|
| OP01 | `Rna_EveryRowEqualsTheProgram` | 430 RNA sets (U), 5 method mixes | every row equal (A1-13c: RNA pair-HMM, `get_tot_prob`) | `t_coffee` 13.41 |
| OP02 | `RelaxAndFilterLib_EveryRowEqualsTheProgram` | 500 | `-relax_lib 0 / 2 / 3`, `-filter_lib 20 / 100` | `t_coffee` 13.41 |
| OP03 | `GapPenaltiesAndNoMatch_EveryRowEqualsTheProgram` | 560 | `-gapopen`, `-gapext`, `-cosmetic_penalty`, `-nomatch`, `-do_normalise` | `t_coffee` 13.41 |
| OP04 | `TreeModeAndDistanceMatrixMode_EveryRowEqualsTheProgram` | 730 | `-tree_mode upgma`, `-distance_matrix_mode fast / idscore / no`, `-distance_matrix_sim_mode` | `t_coffee` 13.41 |
| OP05 | `SequenceWeights_EveryRowEqualsTheProgram` | 470 | `-seq_weight t_coffee`, weight files, `-weight no` | `t_coffee` 13.41 |
| OP06 | `NameOrder_EveryRowEqualsTheProgram` | 560 | `-inorder aligned / input`, `-outorder aligned`, shuffled / prefix / s0..s12 names | `t_coffee` 13.41 |
| OP07 | `Matrix_EveryRowEqualsTheProgram` | 675 | `-matrix` for DNA / RNA / protein, `proba_pair` and `slow_pair` | `t_coffee` 13.41 |
| OP08 | `MethodParameterOverrides_EveryRowEqualsTheProgram` | 390 | `slow_pair@EP@GOP@..`, `lalign_id_pair@EP@MATRIX@..`; the 3 sets on which `t_coffee` core-dumps (SIM edit-script overflow, `lalign_id_pair@EP@GOP@-5`) raise `TCoffeeAbortedException` | `t_coffee` 13.41 |
| OP09 | `ClustalwPair_EveryRowEqualsTheProgram` | 400 | `clustalw_pair` through the ClustalW 2.1 ports | `t_coffee` 13.41 + `clustalw` 2.1 |
| OP10 | `FromCommandLine_ParsesMethodsAndRejectsUnknownFlags`, `..._MatrixAndMethodParameters` | - | every supported flag parsed; unknown flags / values rejected by name | contract |
| OP11 | `ClustalwPair_MixedAlphabets_EveryRowEqualsTheProgram` | 230 | `clustalw_pair` on sets from different alphabets: the external clustalw guesses the type of every pair file itself (the second sequence), a protein letter in DNA mode scores 0 (A2-7, F107) | `t_coffee` 13.41 + `clustalw` 2.1 |
| OP12 | `NoMatchOnLargeSets_FloatSumOrder_EveryRowEqualsTheProgram` | 260 | 6-10 protein sequences with `-nomatch 40 / 52 -gapext -1`, `-seq_weight t_coffee`: the single-precision pair list sums in ascending sequence-index order (A2-7, F107) | `t_coffee` 13.41 |
| OP13 | `BiphasicPair_EveryRowEqualsTheProgram` | 390 | `biphasic_pair` (DNA / protein / RNA, with `slow_pair`, `@EP@`, `proba_pair` + upgma; A2-3, F108) | `t_coffee` 13.41 |
| OP14 | `LalignRsSPair_EveryRowEqualsTheProgram` | 390 | `lalign_rs_s_pair` (SIM on every pair incl. each sequence against itself; A2-4, F108) | `t_coffee` 13.41 |
| OP15 | `PromoAndBlastrPair_EveryRowEqualsTheProgram` | 405 | `promo_pair`, `blastr_pair` (dinucleotide alphabet, lossy shared sequence array, weight `extend_sim`; A2-4, F108) | `t_coffee` 13.41 |
| OP16 | `RefusedMethods_RaiseTCoffeeAbortedException_AsTheProgramFails` | 160 | `clean_slow_pair`, `hash_pair`, `subop1_pair`, `subop2_pair`, `cfast_pair`: every set is a program failure (exit status 1) and raises `TCoffeeAbortedException` (`Reason`, `ExitStatus`); one sequence: no refusal (A2-3 / A2-4, F108) | `t_coffee` 13.41 |
| OP17 | `ExtendAndUnextendSeq_FollowReformatC` | hand-derived | `extend_seq` / `unextend_seq` of `reformat.c`: ac -> e, last residue kept, n / x, u, gaps, protein letters -> j | source |
| OP18 | `DistanceSimModeIdscore_GapsInTheFirstRowSegfault_OtherwiseEveryRowEqualsTheProgram` | 260 + 280 | `-distance_matrix_sim_mode idscore*` with `-distance_matrix_mode fast`: a gap in the FIRST aligned row = segmentation fault (exit 11; heap dependent after the first 12 pair alignments, 5 sets survived), a gap in the second row reads 0 (23 of 24 sets; 1 heap-dependent difference); all other rows equal (A2-6, F109) | `t_coffee` 13.41 |
| OP19 | `DistanceSimModeGroups_EveryRowEqualsTheProgram` | 265 | the residue groups of `make_group_aa` (simple, mafft, clustalw, polarity, vasiliky, make_all, unknown name) selected by the sim mode (A2-6, F109) | `t_coffee` 13.41 |
| OP20 | `TreeAndDistanceModesTheProgramRefuses_RaiseTCoffeeAbortedException` | 360 | `-tree_mode cwph / kmeans / unknown` (3+ sequences: exit 11 / 0 without alignment / 11; two sequences ignore the mode), `-distance_matrix_mode aln` (exit 11), `ktup2`, unknown (exit 1): every failure row raises `TCoffeeAbortedException`; `random` is not reproducible (`NotSupportedException`) (A2-6, F109) | `t_coffee` 13.41 |
| OP21 | `FastPair_EveryRowEqualsTheProgram` | 510 | `fast_pair` = `fasta_gotoh_pair_wise` (k-tuple diagonals, z-score threshold, banded Gotoh DP); `-nomatch` / `-ndiag` do not reach library methods (A2-2, F110) | `t_coffee` 13.41 |
| OP22 | `DistanceModesOfTheRelaxedLibrary_EveryRowEqualsTheProgram` | 430 + 356 + 340 + 470 | `-distance_matrix_mode slow / cscore / clustalw / very_fast` and `-quicktree`, computed between relaxation and re-weighting (A2-6, F111) | `t_coffee` 13.41 |
| OP23 | `GeometricDistance_EveryRowEqualsTheProgram` | 310 | `-distance_matrix_mode geometric` (fasta_pair_wise, pam250mt, identity vectors against the first three sequences; A2-6, F111) | `t_coffee` 13.41 |
| OP24 | `ExonPairs_EveryRowEqualsTheProgram` | 420 + 220 | `exon_pair` / `exon2_pair` / `exon3_pair` with `_G_` templates (exon2mt, subset letters, process-wide residue groups fixed by `fix_seq_seq`; 87 empty-library failures raise; A2-4, F112) + the library of `-lib_only -out_lib` of a hand-made pair | `t_coffee` 13.41 |
| OP25 | `GenericDpModes_EveryRowEqualsTheProgram` | 800 + 480 + 790 | `-dp_mode gotoh_pair_wise / ssec / gotoh_pair_wise_test / myers_miller_pair_wise / default / fasta / cfasta / very_fast_pair_wise` with `-extend_mode` very_fast / slow / triplet / fast_triplet, `-max_n_pair`, `-tg_mode`, `-ndiag`, gap penalties (A2-5, F113); 2 sets are the program's heap-overflow aborts (exit 6) of gotoh_pair_wise, checked against the necessary condition alignment length = 8 (mod 16) | `t_coffee` 13.41 |
| OP25b | `BiphasicAndGlocalDp_EveryRowEqualsTheProgram` | 550 | `-dp_mode biphasic_pair_wise` / `glocal_pair_wise` on the column scores (A2-5, F113); 6 sets are the row-writer overflow of the program | `t_coffee` 13.41 |
| OP25c | `GotohLgpDp_EveryRowEqualsTheProgram` | 620 | `-dp_mode gotoh_pair_wise_lgp` (position specific gap opening / closing penalties of `aln2local_penalties`) with `-gapopen` / `-gapext`, `-nomatch`, `-extend_mode`, weights, UPGMA (A2-5, F115); 2 sets are the row-writer overflow | `t_coffee` 13.41 |
| OP25d | `KtupAndPrecomputedDp_EveryRowEqualsTheProgram` | 250 + 220 + 120 | `ktup_pair_wise` (rows unchanged), `precomputed_pair_wise` (equal-length sets: rows unchanged; 120 unequal sets stop with exit status 1) (A2-5, F115) | `t_coffee` 13.41 |
| OP25e | `LocalAndTestDp_EveryRowEqualsTheProgram` | 500 + 420 | `gotoh_pair_wise_sw` (best local columns only; 50 undefined behaviour) and `test_pair_wise` (98 null allocations raise, 50 equal, 272 row overflows) (A2-5, F115) | `t_coffee` 13.41 |
| OP25f | `ProcoffeeDp_EveryRowEqualsTheProgram` | 460 | `-dp_mode procoffee_pair_wise` (sparse linked DP, `cl2diag_cap390` over the list with the borders, groups swapped) (A2-5, F115) | `t_coffee` 13.41 |
| OP25g | `ViterbiDp_EveryRowEqualsTheProgram` | 420 | `-dp_mode viterbi_pair_wise` (Viterbi path of the protein pair-HMM on the frequency profiles); 1 set = row-writer overflow (A2-5, F115) | `t_coffee` 13.41 |
| OP26b | `PcMixtAndGCoffeeExtendModes_EveryRowEqualsTheProgram` | 760 | `-extend_mode pc / mixt / g_coffee / g_coffee_quadruplets` on gotoh / myers_miller / fasta dp modes; 6 sets = row-writer overflow (A2-5, F115) | `t_coffee` 13.41 |
| OP26d | `QuadrupletExtendMode_EveryRowEqualsTheProgram` | 360 | `-extend_mode quadruplet` (`get_dp_cost_quadruplet`, `fast_get_dp_cost_quadruplet`, nomatch twice); 1 set = row-writer overflow (A2-5, F115) | `t_coffee` 13.41 |
| OP26c | `TestAndRnaExtendModes_EveryRowEqualsTheProgram` | 470 | `-extend_mode test` (raw sum x 10 / (ns1 x ns2)) and `rna` / `rna1-4` without a contact library (= rna0); 3 sets = row-writer overflow (A2-5, F115) | `t_coffee` 13.41 |
| OP29 | `MusclePair_EveryRowEqualsTheProgram` | 460 | `-method muscle_pair` (MUSCLE 3.8.1551 on every pair, `-maxiters 8`) with `slow_pair` / `proba_pair`, UPGMA, no relaxation, mixed alphabets (A2-11, F114) | `t_coffee` 13.41 + `muscle3` |
| OP30 | `MafftPair_EveryRowEqualsTheProgram` (was `MafftPair_OracleCommitted_PortWaitsForMafft`) | 460 | `-method mafft_pair` / `mafft_mixed` rows equal the program (the pair stage of MAFFT is ported, A2-19 / F119) | oracle |
| OP31 | `TMalignPair_EveryRowEqualsTheProgram` / `MustangPair_EveryRowEqualsTheProgram` | 160 + 160 | `TMalign_pair` / `mustang_pair` on synthetic CA-only PDB files: `fill_P_template` acceptance, the glue of `tc_generic_method.pl` (TMalign `tail -4`, mustang exit status 0), `proba_pair` fallback for pairs without two structures (A2-10, F116) | `t_coffee` 13.41 + `TMalign` + `mustang` |
| OP32 | `SapPair_IsTMalignWhenSapIsNotInstalled`, `DaliAndFuguePair_TheProgramStopsBecauseTheAlignersAreNotInstalled` | 150 + 8 + 60 + 60 | `sap_pair` = TM-align (SAP absent), `-mode 3dcoffee` 7 / 8 = `proba_pair,sap_pair` (the mode raises), `dali_pair` stops at the first pair of two structures, `fugue_pair` stops (A2-12, F116) | `t_coffee` 13.41 |
| OP32b | `SequenceAligner_TCoffeeSap_Tests`: `RealSap_EveryRowEqualsTheProgram`, `RealSap_IsNotTheTMalignReplacement`, `SapAlignedResidues_*` | 130 | `sap_pair` with the REAL SAP 1.1.3 (user-run Docker package A2-12): the glue `sap_pair` of util_dp_drivers.c reads SAP's `.sap_results` (second "Percent" token, `sscanf " %c %*d %*f %*d %c"`, weight 100, `fix_seq_seq` with blosum62mt for a library-file sequence set); 15 stops (10 empty libraries, 5 pairs without a SAP file); MCP `MultipleAlignTCoffee_SapPair_WithTheRealSapResults` (A2-12, F296) | `t_coffee` 13.41 + SAP 1.1.3 |
| OP33 | `TMalignAlignment_IsTheFirstAndThirdOfTheLastFourLines_EachWithAFinalGap`, `MustangAlignment_IsTheFirstTwoFastaRecords` | - | the glue parsers (contract) | script `tc_generic_method.pl` |
| OP34b | `TblastxMsa_EveryRowAndLibraryEqualsTheProgram` | 106 | `tblastx_msa`: the library from the HSPs of the local all-against-all `tblastx` XML (every nucleotide of the query range, reverse frames mirrored, hits of later sequences only); 5 sets without a hit stop the program (A2-9, F117) | `t_coffee` 13.41 + `blastall` |
| OP34 | `BlastpMsa_EveryRowEqualsTheProgram`, `BlastpMsa_LibraryEqualsTheProgram` | 170 + 85 | `blastp_msa`: the library from the HSPs of the local all-against-all BLAST XML (weights = truncated HSP identity, self hits, CONS 0); rows and `-lib_only -out_lib` libraries (A2-9, F117) | `t_coffee` 13.41 + `blastall` |
| OP26 | `ExtendModes_EveryRowEqualsTheProgram_RelativeTripletIsUndefinedBehaviour` | 340 | `-extend_mode rna0` (= slow_triplet), `pc` / `mixt` / `relative_triplet` on the linked DP (no effect); `relative_triplet` with a generic dp mode reads past a library list (UB: `NotSupportedException`, or SIGFPE exit 8 = `TCoffeeAbortedException`; equal on every set without such a read) | `t_coffee` 13.41 |
| OP27 | `DpAndExtendModesTheProgramRefuses_RaiseTCoffeeAbortedException` | 760 | the dp modes / extend modes the program refuses or dies on (exit 1 / 6 / 11), with the one-sequence exceptions | `t_coffee` 13.41 |
| OP28 | `FromCommandLine_FastaOptionsQuicktreeAndTemplates` | - | `-quicktree` anywhere on the line, `-template_file @t0,t1,..` (empty = none), `-ndiag`, `-ktuple`, `-tg_mode`; a template count that does not match the sequences is rejected | contract |

All committed sets of the file (20 011 since WP30: A2-5 added 4 600 dp / extend-mode sets (lgp 620, sw 500, ktup 250, precomputed 340, test 420, procoffee 460, viterbi 420, extend modes pc / mixt / g_coffee* 760, quadruplet 360 and test / rna* 470) + 40 refused, A2-11 920 (muscle_pair 460, mafft_pair oracle 460); the new file `tcoffee_external_oracle.tsv` holds 874; 14 451 since WP29: A2-2 / A2-4 / A2-5 / A2-6 added 6 736; 7 715 before) are compared exactly (A2-7: `KnownDifferences` and the `crashed <= 5` tolerance of the first version were removed; the three former differences were the ascending-index order of the pair-list sums (2 sets) and the sequence type of the clustalw pair file (1 set), F107). The only tolerated deviations are the documented heap-dependent undefined behaviours of the idscore sim mode (<= 6 of 540 sets, `TCoffeeAbortedException.HeapDependent` or a second-row gap) - an abort of the program is asserted as a `TCoffeeAbortedException` on every committed `FAIL` row.

---

## 2026-11 audit round 2 (A2-38, A2-39, A2-40, A2-41, A2-42; B09 F81-F86): input contract, size guards, parallel exceptions, cancellation

| ID | Test | Input | Expected | Source |
|----|------|-------|----------|--------|
| IC-1 | `SequenceAligner_InputContract_Tests.NullElement_*` | null element on every ClustalW (4), MUSCLE (3), T-Coffee program and Seqeron aligner overload; null collection | `ArgumentNullException` naming the index (was `NullReferenceException` on the ClustalW / MUSCLE DNA overloads and `DnaRows`) | contract |
| IC-2 | `MalformedUserTreeBranchLength_*`, `MalformedTCoffeeMethodAndWeightValues_*`, `ClustalWUserMatrixParse_StaysFormatException_ByDocumentedDesign` | `UserTree = "(0:abc,1:1,2:1);"`, `-method slow_pair@EP@GOP@abc`, `-seq_weight @1,x,3` | `ArgumentException` (was `FormatException`); `ClustalWUserMatrix.Parse` keeps `FormatException` (documented) | contract |
| IC-3 | `EmptyMember_ThreeProgramPorts_ShareOneMessage`, `EmptyMember_SeqeronAligners_ReturnAnAllGapRow` | one empty member | ClustalW / MUSCLE / T-Coffee: one message naming the program and the aligners that accept empty members; star / progressive / iterative / consistency: an all-gap row | the programs refuse empty input (ClustalW cannot read it, MUSCLE ignores empty FASTA records) |
| SG-1 | `TCoffeeProba_RefusesAnOversizedPair_BeforeAllocating`, `MuscleProfileDp_RefusesAnOversizedProfilePair_WithAClearArgumentException` | 9 000 x 9 000 protein (405 M floats > 2^28); 40 000 x 40 000 profile columns (> 1e9 cells) | `ArgumentException`; `TCoffeeProbaMaxMatrixFloats` = 2^28, `MuscleProfileMatrixMaxCells` = 1e9; 30 000 x 30 000 still accepted | t_coffee `util_dp_suboptimal_nw.c` (32-bit `l = (len1 + 1)(len2 + 1) NumMatrixTypes`), MUSCLE 3.8.1551 `nwsmall.cpp` (one byte per cell) |
| PX-1 | `ExceptionInTheParallelPairStage_KeepsItsType_ForEveryK` | k = 2, 3, 5, linear + affine; the range guard fires inside a worker | `ArgumentException` (never `AggregateException`) | `ExceptionDispatchInfo`, lowest failing index |
| PX-2 | `MaxDegreeOfParallelism_ChangesNothing_AndIsValidated` | 1, 2, 8, -1; 0 and -2 | identical rows / score; `ArgumentOutOfRangeException` | contract |
| CN-1 | `SequenceAligner_Cancellation_Tests.PreCancelled_*` | pre-cancelled token on star / anchored / progressive / iterative / consistency / exact, ClustalW (DNA, protein), MUSCLE, T-Coffee program, `WithCancellation` over top-N / co-optimal / affine / general-gap, the four `GenomicAnalyzer` scans | `OperationCanceledException`, no result | contract |
| CN-2 | `CancelledWhileRunning_*` | 100 ms token on calls that run for seconds-minutes (5 x 6 kb star affine, 2 x 30 kb ClustalW, 2 x 20 kb MUSCLE, 2 x 2.5 kb protein T-Coffee proba, 4 kb top-N / affine, 1.2 kb general gap, 3 Mb ORFs) | `OperationCanceledException` within 15 s | row-boundary polls |
| CN-3 | `UncancelledToken_GivesTheSameResultAsNoToken_AndTheScopeDoesNotLeak` | live token; then a cancelled call; then the plain call | identical rows / score; the scope is restored | contract |

## Round 2 additions (audit A2-36, F100)

MCP `PortStageToolsTests` (Seqeron.Mcp.Alignment.Tests): `ClustalWPairwiseAlign_Protein_ReproducesTheClustalWScores`, `ClustalWPairwiseAlign_Dna_DelegatesToTheLibrary`, `ClustalWQuickPairwiseAlign_ReproducesTheHandRun`, `TCoffeeSlowPairAlign_PlacesTheGapInside_WorkedExample`, `TCoffeeLalignTopAlignments_ScoresInOrder`, `TCoffeeKtupSimilarity_And_GuideTree`, `TCoffeePrimaryLibrary_DelegatesAndOrdersEntries`, `SumOfPairsScore_LinearAffineAndMatrix`.

## Audit A2-14 (B09 F101 / F102 / F103): ClustalW UPGMA oracle, iteration, profile commands

Tests (`Seqeron.Genomics.Tests`): `SequenceAligner_ClustalWUpgmaOracle_Tests` x3 (the rows of the DNA and PROTEIN `MultipleAlignClustalW` with `Clustering = Upgma` and the `-NEWTREE` text equal the unmodified Debian source built at `-O0` on 600 / 600 user-run sets), `SequenceAligner_ClustalWUpgma_Tests` (hand-derived joins / heights / float weights), `SequenceAligner_ClustalWIteration_Tests` x6 (`-ITERATION=tree | alignment -NUMITER` rows and "FINAL score" lines equal the installed clustalw 2.1 on 700 / 700 sets, > 300 of them differing from the non-iterated alignment; defaults 3 iterations / none; validation `NumIterations <= 0`, undefined mode; two sequences never iterated; UPGMA + iteration integrity), `SequenceAligner_ClustalWProfile_Tests` x4 (`AlignClustalWProfiles` / `AlignClustalWSequencesToProfile` rows equal clustalw `-PROFILE` / `-SEQUENCES` on 1 200 / 1 200 sets; inputs kept in order; empty profile, invalid residue and `Iteration = Tree` refused). MCP (`Seqeron.Mcp.Alignment.Tests`): `ClustalWAutoTypeUpgmaTests` (`type = auto`, `clustering = upgma`, `iteration` / `numIterations` equal the library and validated), `ClustalWProfileToolsTests` x3 (`clustalw_profile_align` / `clustalw_sequences_to_profile` equal clustalw on the documented example; protein / options; bad input). Oracles: `clustalw_upgma_oracle.tsv`, `clustalw_iteration_oracle.tsv`, `clustalw_profile_oracle.tsv` (`scripts/alignment/generate_clustalw_*_oracle.py`). Test status: the `ClustalW|MultipleAlign` targeted tier 1 396 passed, MCP.Alignment 174 passed.



## Audit A2-14b / c / e (B09 F104 / F105 / F106): guide-tree files and row order, output formats and command line, secondary-structure masks

Tests (`Seqeron.Genomics.Tests`, all against the installed `clustalw` 2.1): `SequenceAligner_ClustalWCommands_Tests` x19 - the oracle `clustalw_commands_oracle.tsv` (3 300 sets: `-ALIGN -NEWTREE`, `-NEWTREE`, `-USETREE` with valid / odd / malformed trees, `-PROFILE`, `-SEQUENCES` with `-USETREE1/2`, `-NEWTREE1/2`; rows, `-OUTORDER` order, guide-tree text and the refusals as `ClustalWTreeFileException`), the five-sequence worked example, the two-sequence tree line, case-insensitive name matching, seven typed refusals, input validation, `ClustalWFixed` ties (`0.015625` -> `0.01562`). `SequenceAligner_ClustalWOutput_Tests` x14 - `clustalw_output_oracle.tsv` (2 611 files, 373 per format (330 aligned, 43 `-CONVERT`), byte for byte), oracle coverage, MSF and CLUSTAL worked examples, the other formats, `-RANGE` / `-SEQNO_RANGE`, refusals. `SequenceAligner_ClustalWStructure_Tests` x9 - `clustalw_structure_oracle.tsv` (1 200 profile pairs, CLUSTAL and GDE profile files), a hand-run helix / strand example incl. `-HELIXGAP=9`, the readers' rules (first structure line wins, missing line in a later block), `-NOSECSTR1`. `ClustalWCommandLine_Tests` x8 - option spelling, `findMatch`, ranges, verbs, refusals, `ClustalWProgram.Run`. MCP (`Seqeron.Mcp.Alignment.Tests`): `ClustalWCommandToolTests` x3, contract test +`clustalw_command`. Undefined behaviour of the program (nested trichotomy, text ending inside a name, node / leaf overflow, single-child nodes) is classified, not claimed: 21 hang / crash rows of the oracle accept any refusal.

## Audit A2-20 (B09 F118): Kalign 3.3.5

Tests (`Seqeron.Genomics.Tests`, all against the installed Debian `kalign` 1:3.3.5-1 AVX2 build): `SequenceAligner_KalignOracle_Tests` x527 (`kalign_oracle.tsv`: 526 runs - DNA / RNA / protein families with lower-case runs, ambiguity codes, gap characters and sequences without residues; every `--type`, every `--gpo / --gpe / --tgpe` combination incl. the extremes and the quirk cells; `-n 1 / 2 / 4`; sets of more than 500 columns, 255 - 520 residues, 30 - 90 sequences, 99 / 100 / 101 / 110 / 120 / 150 / 200 / 1 000 sequences (UPGMA / bisecting k-means); the 5 refusals: rows equal, or `ArgumentException`), `SequenceAligner_KalignProgram_Tests` x88 (`kalign_command_oracle.tsv`: 83 command lines - type words, `atof` / `atoi` prefixes, `getopt_long_only` forms and abbreviations, two inputs, missing file, mismatch, one sequence, 60-column output; exit status and text equal), `SequenceAligner_Kalign_Tests` x25 (Myers bit-parallel distance against an independent semi-global edit-distance DP for pattern lengths 1 ... 300 incl. the 255 limit and 2 / 4 / 13 letters, the `--tgpe` quirk, `DnaInternal` = DNA with terminal extension 8, dropped sequences, alphabet detection, case / gap handling, contracts, the one-thread hand-run). MCP `KalignTests` x4 (`multiple_align_kalign`, `kalign_command`).


## Audit A2-20b (B09 F222): Kalign 3.3.5 formats, inputs and non-quiet output

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `kalign` under the time shim `scripts/alignment/faketime.c`): `SequenceAligner_KalignFormatsOracle_Tests` x2 - `kalign_formats_oracle.tsv` (251 command lines from `scripts/alignment/generate_kalign_formats_oracle.py`: `--format msf|clu|fasta|fa` to stdout / `-o` / `-o dir/x`, names up to 300 characters, widths around multiples of 60, non-quiet runs with `-n 1 / 2`, aligned / unaligned input warnings, empty sequences, MSF / Clustal inputs written by the program and by other tools, a Clustal line without white space, MSF without `Name:` lines (the program segfaults), several inputs of two formats and alphabets, a file of unknown format, `-h`, `--showw`, `-n 0`): exit status, standard output (the text after `CPU Time:` normalised) and the `-o` file equal on 251 / 251; `SequenceAligner_KalignProgram_Tests.MsfAndClustalOutput_AreWritten_AsTheProgramWritesThem`; MCP `KalignTests` unchanged.

## Audit A2-19 (B09 F119): MAFFT 7.505, stage 1 (two sequences)

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `mafft` 7.505-1): `SequenceAligner_MafftPair_Tests` x886 (`mafft_pair_oracle.tsv`: 884 runs - 220 protein and 200 nucleotide pairs, 160 with IUPAC codes / unusual symbols (digits, `*`, `#`, `.`, B Z J O U) under `--anysymbol`, mixed alphabets, `-` in the input, `--op`, `--ep`, `--bl` 30 ... 0, `--nuc` / `--amino`, `--retree`, `--fft`, `--nofft`, `--reorder`, 60 plain-command pairs, 47 pairs of 400 - 1 500 residues: rows equal; the plain command returns nucleotides in lower case), `SequenceAligner_Mafft_Tests` x6 (the scoring matrices and integer penalties against the matrices `disttbfast -d` prints: BLOSUM62 default, BLOSUM80 with `--op 2 --ep 0.1`, the Kimura matrix; hand runs of the program; free end gaps; contracts), T-Coffee `MafftPair_EveryRowEqualsTheProgram` (the 460 `mafft_pair` / `mafft_mixed` sets of the program, replaces the OP30 "port waits" test). MCP `MafftTests` x2.

## Audit A2-27 (B09 F120): EMBOSS `-aformat` writers

Tests (`Seqeron.Genomics.Tests`, against the installed EMBOSS 6.6.0): `SequenceAligner_EmbossFormats_Tests` - `emboss_aformat_oracle.tsv` (needle / water / stretcher x 29 formats x 114 alignment sets, 3 303 files byte for byte, faked run dates), `emboss_seqout_oracle.tsv` (`seqret`, 11 sequence-set formats, 1 309 files), >= 100 cases per format, format-name parsing, a hand-written `pair` layout, argument contracts. MCP `EmbossFormatTests` (`write_alignment`, `stretcher_align`).

## Audit A2-28 (B09 F121 / F122): stretcher, needle options, water

`SequenceAligner_Stretcher_Tests` (689 oracle pairs: rows and score, optimum bound, defaults, contract), `SequenceAligner_Needle_Tests` (887 pairs incl. `-endweight` / `-endopen` / `-endextend`, `ajRoundFloat`, bound against the affine optima), `SequenceAligner_Water_Tests` (860 pairs: rows, starts, scores).

## Audit A2-27b (B09 F126): Biopython Bio.Align text formats
`AlignmentFormats_Tests` (`biopython_msa_oracle.tsv`, Biopython 1.88): writers byte for byte (fasta, a2m, clustal, phylip, nexus, stockholm; 210 alignment sets each, multi-alignment files, quoted / duplicate ids, descriptions, Stockholm annotation, nexus interleave) and readers equal to `Bio.Align.parse` on every file Biopython can read (>= 100 per format); MCP `FormatParameterTests`.

## Audit A2-23 (B09 F127): ProbCons 1.12

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `probcons` 1.12-14): `SequenceAligner_ProbConsOracle_Tests` x408 (`probcons_oracle.tsv`: 407 command lines run by `scripts/alignment/generate_probcons_oracle.py` - 50 default runs, `-c 0 ... 5`, `-ir 0 ... 1000`, `-clustalw`, `-a`, `-annot`, `-pairs`, `-viterbi`, `-co`, `-go` / `-ge` on equal-size merges, `-pre 1 ... 4`, `-t` / `-e` on one to three files, `-p` trained parameter files, `-v`, FASTA oddities (CRLF, no trailing newline, wrapped lines, spaces / `.` / `-` inside, empty sequences, one residue, unknown character), MSF / Clustal inputs, several files, 200 - 400 residues, tiny / identical sets, 21 error exits: exit code, stdout, stderr (heading, parameter set at `%.10g`, tree, `-v` lines) and every written file byte for byte), `SequenceAligner_ProbCons_Tests` x13 (the program's default rows and tree, `-annot` scores, `-a` order, Viterbi pairs, glibc `rand()` values 1804289383 ..., `CFormat.General`, default parameters = `Defaults.h` and the parameter-file round trip, training file layout, option validation, one sequence, the Clustal writer, the Debian patch message, `strtol` base 0), MCP `ProbConsTests` x3 (`multiple_align_probcons`, `probcons_command`). The T-Coffee `proba_pair` tests (`TCoffee`) pin the shared pair-HMM engine after its refactoring.

## Audit A2-26 (B09 F128): POA 2.0

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `poa` 2.0+20060928): `SequenceAligner_PoaOracle_Tests` x360 (`poa_oracle.tsv`: 359 command lines run by `scripts/alignment/generate_poa_oracle.py` - protein families with BLOSUM80 and the truncated / decaying gap model of `blosum80_trunc`, nucleotide families with four lower-case matrices (`GAP-PENALTIES`, `GAP-PENALTIES-X`, `GAP-TRUNCATION-LENGTH`, `GAP-DECAY-LENGTH`), default (iterative local), `-do_global`, `-do_progressive` (local / global), `-read_pairscores`, `-fuse_all`, `-hb` / `-hbmin` / `-best`, `-preserve_seqorder`, `-tolower` / `-toupper`, unknown letters, odd FASTA (CRLF, comments, `*` lines, long names, empty records, one residue), `-v`, `-printmatrix`, 150 - 300 residue sets, error exits: exit code, standard output and the PO / PIR / CLUSTAL files byte for byte), `SequenceAligner_Poa_Tests` x9 (rows / PIR / CLUSTAL / PO head of the program's default run, heaviest bundle, progressive + permutation + `-v`, matrix parser and printer, letters outside the matrix, validation, usage, FASTA reader), MCP `PoaTests` x3 (`multiple_align_poa`, `poa_command`).



## Audit A2-26b (B09 F223): POA MSA / PO file input

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `poa` 2.0+20060928): `SequenceAligner_PoaMsaOracle_Tests` x2 - `poa_msa_oracle.tsv` (687 command lines from `scripts/alignment/generate_poa_msa_oracle.py`: single / two MSAs, MSA + FASTA, `-read_msa_list`, `-subset` / `-remove` for both files, PO / PIR / CLUSTAL inputs the program wrote and hand-made ones (comments, digits, CRLF, wrapped rows, blank lines, 510-character `fgets` pieces, empty / garbage files, PO files with unusual fields), every option, error exits): exit status (non-zero = non-zero; rows where the program crashes or loops stop here), standard output, `...` lines of standard error and the three written files equal on 687 / 687; `SequenceAligner_Poa_Tests.Program_Usage_AndMissingMsaFileStopsTheRun`.

## Audit round 3 (B09 F129 - F135, WP35): input contract, resource limits, penalties, cancellation, MUSCLE default, T-Coffee `random`

| ID | Test | Locks |
|----|------|-------|
| A3-1a | `SequenceAligner_ProbCons_Tests.GapCharactersInTheInput_AreDroppedLikeTheProgramsReader`, `AnAllGapSequence_IsRefused...`; `probcons_oracle.tsv` rows `gapin` (7) | `-` / `.` / blanks dropped, `*` kept, all-gap record refused by the API (dropped by the program): rows = installed probcons 1.12 |
| A3-1b | `SequenceAligner_Poa_Tests.NonAsciiCharacters_AreReadAsUtf8BytesLikeTheProgram`; `poa_oracle.tsv` rows `utf8` (5) | byte view: U+017F / U+0131 = two residues each = `A`, NBSP / NEL not white space, ASCII-only case folding |
| A3-2 | `SequenceAligner_ResourceLimits_Tests` (13) | `NeedleMaxCells` 2^27, `WaterMaxCells` 2^28, `SupermatcherMaxPathCells`, `PoaMaxMatrixCells` 2^27, `ProbConsProfileMaxCells` 2^26 + pair-HMM guard with ProbCons wording (T-Coffee wording kept), `MafftMaxPairCells`, `Ksw2Aligner.MaxTracebackBytes`: `ArgumentException` of one style raised with < 64 MB allocated; wide band = no band; PHYLIP / NEXUS / Stockholm header counts |
| A3-3 | same class | NaN / +-Infinity of every EMBOSS penalty and `MatrixScoring.Emboss` -> `ArgumentOutOfRangeException`; stretcher path score < 2^28; dual-affine `int.MinValue`; ksw2 `q` 0..127, `e` 1..127 |
| A3-4 | `SequenceAligner_InputContract_Tests.EmptyList_SixProgramPorts_ShareOneMessage_MafftReturnsEmpty`, `SequenceAligner_Mafft_Tests.SingleSequence_IsWrittenBackLikeTheProgram` (7), MCP `KalignTests` / `MultipleAlignTests` | empty list: six refusals, one message; MAFFT empty result (exit 0 of the program) and single sequence written back |
| A3-5 | `SequenceAligner_Cancellation_Tests` (+10: pre-cancelled for 12 entry points, mid-run for needle / water, stretcher, supermatcher, needleall, ksw2 x4 + dual affine, T-Coffee Myers-Miller, `TcGotohProfile`, MUSCLE refinement, anchors, distmat; every mid-run test asserts the poll frame in the stack trace), MCP `CancellationTokenTests` (2) | the ambient token is polled at row / iteration boundaries of every ported program and the MCP wrappers pass it |
| A3-6 | `SequenceAligner_TCoffeeOptions_Tests.RandomDistance_EveryRowEqualsTheProgram_WithDebugSrand` (310 sets of `tcoffee_program_options_oracle.tsv`, feature `dist_random`), `RandomDistance_SeedIsAnOption_...` | `-distance_matrix_mode random` = glibc `rand() % 100` per pair, seed 10 (`DEBUG_SRAND`), `TCoffeeProgramOptions.RandomSeed` |
| A3-7 | `SequenceAligner_MuscleDefaultIterations_Tests` (`muscle3_default_iters_oracle.tsv`) | the program default of `-maxiters` is 8 (not the stale `-help` 16, not the options default 2): `MuscleOptions.ProgramDefaults` |

## Audit A3-9a (B09 F150): nucmer clustering

| ID | Test | Oracle / what | Verdict |
|---|---|---|---|
| A3-9a | `NucmerClusters_Tests.Cluster_EqualsMgaps_AllRows`, `WorkedValues_RunOnTheBinary`, `Validation` | 758 mgaps 3.23 runs (`mgaps_oracle.tsv`) | as specified |
| A3-9a | `GenomicAnalyzer_NucmerClusters_Tests.FindNucmerClusters_EqualsMummerPipedIntoMgaps_AllRows`, `ForwardOnly_AndDefaults` | 700 `mummer | mgaps` pipelines (`nucmer_clusters_oracle.tsv`), three match modes, both strands | as specified |

## Audit A3-9c (B09 F151): minimap2 chaining

| ID | Test | Oracle / what | Verdict |
|---|---|---|---|
| A3-9c | `Chain_EqualsMinimap2_AllCases` | 450 minimap2 2.26 runs (`minimap2_chain_oracle.jsonl`): chains from minimap2's own anchors, PAF `cm` / `s1` | as specified |
| A3-9c | `CollectAnchors_EqualsTheSeedArrayOfMinimap2_AllCases`, `MapChains_EqualsTheChainsOfMinimap2_FromTheSequences` | the same runs from the sequences: anchor arrays (order included) and chains | as specified |
| A3-9c | `SmallChain_ScoreIsTheSumOfAnchorSpansMinusGapPenalties`, `CollectAnchors_FrequentMinimizers_AreNotPorted_AndValidation`, `Validation_AndSorting` | hand values, the documented limitation, guards | as specified |

## Audit A4-4 (B09 F156): option boundaries

`OptionBoundaries_Oracle_Tests` (`option_boundary_oracle.json`, `generate_option_boundary_oracle.py`): 30 minimap2 2.26 option values (`MinimapChainOptions`: chain score + anchors equal to the program's PAF `s1` / `cm`, NaN / infinite / huge scales through the C float-to-int conversion), `KmerSize` outside 1 - 28 refused (`mm_check_opt`, `mm_sketch` assertion), `q_occ_frac` NaN / -1 / inf = filter off, 17 mgaps 3.23 option values (`NucmerClusterOptions`: negative / zero / NaN / infinite / huge values accepted, the C `(long)` conversion = LONG_MIN reproduced).

## Audit A4-1 (B09 F157): cancellation

`SequenceAligner_Cancellation_Tests` (`PreCancelled_A4_1_...`, one `CancelledWhileRunning_...` test per class) and the MCP `CancellationTokenTests` / `EmbossProgramToolsTests`: `Minimap2Chaining.Chain` / `CollectAnchors`, `NucmerClusters.Cluster` poll the ambient token (a mid-run cancel stops with `OperationCanceledException` inside the named poll) and the MCP tool takes the request token.

## Audit A4-2 (B09 F158): resource guards

`SequenceAligner_ResourceLimits_Tests`: `Minimap2Chaining.CollectAnchors` / `Chain` (`MinimapMaxAnchors`), `NucmerClusters.Cluster` (`NucmerMaxClusterMatches`) - documented limit constants (`SequenceAligner.ResourceLimits.cs`), the exception of the `SequenceAligner.ResourceLimit` style raised before the allocation in 64-bit arithmetic, and a low-allocation assertion per limit.

## Audit A4-7 (B09 F165 / F166): minimap2 seeding options, frequent minimizers, primary / secondary hits, long join, RMQ

| ID | Test | Locks |
|---|---|---|
| A4-7 | `Minimap2Seeds_Tests.CollectSeeds_EqualsMinimap2_AllGroups` | 1 980 `--print-seeds` runs (`minimap2_seed_oracle.jsonl.gz`, six groups of 330: default frequent minimizers, `-f` / `-U` / `-e` / `--q-occ-frac`, `-H`, `-T`, `-X`, `--for-only` / `--rev-only`): anchors, `RS` repeat length and `mid_occ` equal |
| A4-7 | `Minimap2Seeds_Tests.FrequentMinimizers_AreHandledLikeTheProgram_NotRefused` | the old `NotSupportedException` is gone: poly-A key dropped, `RepeatLength > 0`, `CollectAnchors` = `CollectSeeds` anchors |
| A4-7 | `Minimap2Map_Tests.Map_SecondaryChainMarking_EqualsMinimap2` / `Map_ChainingOptions_EqualMinimap2` / `Map_LongJoinRechaining_EqualsMinimap2` / `Map_RmqChaining_EqualsMinimap2` | 1 320 PAF runs (`minimap2_map_oracle.jsonl.gz`, four groups of 330): columns 3 - 12 and `tp cm s1 s2 dv rl` of every line (secondary marking, `-N` / `-p` / mask options, `-r b,B` long join, `--rmq`, `-g -n -m` and the chain scales) |
| A4-7 | MCP `Minimap2ChainsTests.Minimap2Chains_PafMode_IsThePafLineOfMinimap2`, `..._FrequentMinimizers_...` | the `paf` mode and the new options of `minimap2_chains` |

## Audit A5-1 / A5-2 (B09 F167 / F168): minimap2 query-name hash, T-Coffee pair-DP limits and cancellation

| ID | Test | Locks |
|---|---|---|
| A5-1 | `Minimap2Map_Tests.Map_NonAsciiAndNulQueryNames_EqualMinimap2` | group `qname` of `minimap2_map_oracle.jsonl.gz` (330 PAF runs, names with a first byte >= 0x80 (189), 3- / 4-byte UTF-8 characters, U+0000 (99); references with 2 - 4 identical copies of the query): the hash of the name (`__ac_X31_hash_string`: signed `char`, C string) orders equal-score chains like `minimap2 2.26` |
| A5-2 | `SequenceAligner_TCoffeeLimits_Tests.BiphasicPair_Above2GiB_...` / `FastPair_FlaggedDiagonalBand_IsRefused` / `GotohPairWise_TracebackMatrix_...` / `ViterbiPairWise_IsRefused_...` | `TCoffeePairDpMaxBytes` (2 GiB): one `ArgumentException` of the `ResourceLimit` style per pair DP (`biphasic_pair_wise` 48 bytes per cell, `glocal_pair_wise` 40, `gotoh_pair_wise_lgp` 32, `gotoh_pair_wise` / `_sw` traceback 4, `viterbi_pair_wise` 44, FASTA band 20 per row x flagged diagonal), 64-bit arithmetic (the largest int lengths do not overflow), raised before the allocation (< 64 MB allocated) |
| A5-2 | `LalignTopAlignments_IntMaxValue_MeansEveryAlignment`, `FracMinHashSketch_KAboveTheSequenceLength_IsAnEmptySketch_NotAnOutOfMemory` | the lazily grown vertex list of `lalign_id_pair`; `KmerAnalyzer.CreateFracMinHashSketch` with `k = int.MaxValue` |
| A5-2 | `BiphasicPair_Cancels_...`, `GlocalGotohSwAndGotohProfile_Cancel_...`, `FastPair_Cancels_...`, `LgpAndViterbiDpModes_Cancel_...`, `LalignAndSlowPair_Cancel_...` | a pre-cancelled token and a cancellation at the middle poll INSIDE each pair method (`PollCancellation`: the call is run once to record its polls, then cancelled at the poll of the named method: no sleep) |

## Audit A5-3 / A5-4 / A5-5 (B09 F169 / F171 / F170): null contract, deterministic cancellation, MCP documents

| ID | Test | Locks |
|---|---|---|
| A5-3 | `SequenceAligner_NullContract_Tests` (MUSCLE stage methods, Kalign / POA / ProbCons runners, `Minimap2Chaining.Map`, T-Coffee k-tuple / primary library / pair stages, `Ksw2Aligner.SimpleMatrix`, `AlignmentFormats` a2m, POA name / matrix) + MCP `NullContractTests` | a null list / element, a character the matrix cannot index, an out-of-range size -> `ArgumentException` family with the parameter name (before: NullReference / IndexOutOfRange / KeyNotFound / Overflow); the programs' own argument handling is untouched (usage screen exit 255, unknown option exit 1) |
| A5-4 | `SequenceAligner_Cancellation_Tests.CancelledWhileRunning_*` (every test names its poll site) | `PollCancellation`: the token is cancelled at the 3rd poll of the named method, the call stops with `OperationCanceledException` (no sleep, thread or time bound) |
| A5-4 | `Minimap2Seeds_Tests.FrequentMinimizers_...`, MCP `Minimap2ChainsTests`, `SequenceAligner_ResourceLimits_Tests` | exact values of the installed programs instead of `> 0` / `Is.Not.Empty`: `mid_occ = 10`, `RS 24`, 35 / 1 866 anchors (`minimap2 --print-seeds`), stretcher score 20, seqmatchall 282 lines, dotmatcher plot (397 segments, first segment) |
| A5-5 | `ToolDocsContractTests` (MCP.Alignment.Tests: 76 tools; MCP.Analysis.Tests: the B09 tools) over `ToolDocsContractTestsBase` | description, parameter names / order / type / default / description, `required`, the `.md` Input Schema table equal the reflection metadata of the tool; `python3 scripts/docs/sync_mcp_tool_docs.py [--check]` regenerates / checks the same fields |

## WP42 additions (A5-9 / A5-10)
- `Minimap2Presets_Tests` (11 presets x 220 oracle cases, `-F` / `-G`, the options.c tables, `FormatPaf`), `MashCommands_Oracle_Tests` (bounds / dist / triangle: 660 oracle rows) and the MCP tests `Minimap2PresetToolsTests`, `MashToolsTests`; sources and numbers in docs/Evidence/ALIGN-MULTI-001-Evidence.md.

## Audit round 6 / WP43 (B09 F177 - F183)

| ID | Test | Locks |
|---|---|---|
| A6-1 | `KmerAnalyzer_SketchStreaming_Tests` | the streaming MinHash / FracMinHash builders equal the previous string-per-k-mer implementation on 1 200 + 1 200 random inputs (k 1 .. 60, canonical / forward, case / N / IUPAC / U, null and short records) and on all 65 536 UTF-16 code units; a 4 Mbp genome allocates < 16 MB; the token is observed between records and inside a record |
| A6-2 | `EmbossAcdCommandLine_Oracle_Tests` (16), `EmbossSequenceQualifiersText_Oracle_Tests` (16), `EmbossSequenceQualifiers_CommandLine_Tests` (9), MCP `EmbossSequenceQualifiersToolsTests` | the qualifier text resolves as the ACD library of the program resolves it: 2 080 ACD-log rows (`emboss_acd_args_oracle.tsv`) and 640 report rows (`emboss_seqopts_text_oracle.tsv`) equal; the forms of the audit (`-sbegin1 5` on one input, `-sbegin 3` after the files, `=`, abbreviations, ambiguity) with the program's messages |
| A6-3 | `SequenceAligner_MatcherGap_Tests` | `matcher -gapopen` below `-gapextend`, 0 / 1 / 100, reset warnings and refusals: 872 rows of `matcher_gap_oracle.tsv` |
| A6-4 | `EmbossNullContract_Tests` (5), `MashCommands_Oracle_Tests.Dist_And_Triangle_RefuseNullInputs_...` | typed exceptions with the parameter name and the index for null set members / `Name` / `Residues`, hits without `EmbossStart`, an undefined report format, null report fields, null Mash inputs |
| A6-5 | `SequenceAligner_SupermatcherWordLength_Tests` | `-wordlen` around / above the targets: stderr `Error: no kmers found`, error file, alignments equal on 260 rows; `int.MaxValue` returns at once; sibling programs |
| A6-6 | `MashCommands_Oracle_Tests.FilesWithoutARecordOfKSymbols_AreRefused_...` | 80 `error` rows of `mash_commands_oracle.jsonl.gz` (status 1 messages, the SIGFPE of `dist -i`) |
| A6-7 | `Minimap2Presets_Tests` (11 presets x 260 cases), MCP `Minimap2PresetToolsTests` | `-x PRESET` followed by `-k -w -g -r -n -m -p -N -e -f -U --rmq --secondary -H --no-long-join` (half with the default value): 2 860 PAF texts; whole PAF lines of `-x asm5 -k 15`, `-w 10 -m 40 -n 3`, `-x ava-ont -m 40` |
| A6-8 | MCP wiring tests, `GenomicAnalyzer_ProteinPatterns_Oracle_Tests`, `SequenceAligner_MultipleAlignAnchored_Scenarios_Tests` | the program's whole result instead of `Any(...)` / `Is.Not.Empty`; exact counters |
| A6-10 | MCP `EmbossReportSingleSearchTests` | the report mode runs the search once (the same number of polls as without `reportFormat`) |

## Audit round 7 (WP45): minimap2 2.26 base-level alignment, paired reads, program options (A3-9c2, A5-9b, A5-9c; F187 - F190)

| ID | Test | Locks |
|---|---|---|
| A3-9c2 | `Minimap2Align_Tests` (12 groups + 1) | the whole stdout of `minimap2 [options] r.fa q.fa` as text on 2 700 command lines (`minimap2_align_oracle.jsonl.gz`): `-c` with `cg` / `cs` / `MD` / `--eqx` and the tags `NM ms AS nn ts de zd` for the presets `map-ont` / `map-hifi` / `map-pb` (homopolymer-compressed) / `asm5` / `asm10` / `asm20` (150 each), random alignment options (300), SAM (300: flags 0 / 16 / 256 / 2048, MAPQ, `SA`, clipping, header with `@PG CL`, `-Y -L --secondary-seq --sam-hit-only -R -y -Q`), the short-read mode (300), spliced alignment (300: `-x splice`, `-u -J -C --junc-bonus --junc-bed --splice-flank -G`, `ts`, `N` / `~` in `cg` / `cs`), repeat families with secondary hits (300), Z-drop and inversion rescue (300: `tp:A:I`, `zd`); the oracle contains the features it claims (`OracleContainsTheFeaturesItClaims`) |
| A3-9c2 | `Ksw2SpliceLocal_Tests` (6) | the C `ksw_ll_i16` (score, query end and target end including the zero-scored padding lanes), `ksw_exts2_sse`, `ksw_extz2_sse`, `ksw_extd2_sse` of minimap2 v2.26 (`gcc -msse4.1`, `scripts/alignment/ksw2/`) on 4 x 500 random inputs, every field of `ksw_extz_t` and the CIGAR (`ksw2_c_oracle.tsv`); an intron as `30M100N30M`; the local score of identical sequences |
| A3-9c2 | `SequenceAligner_ResourceLimits_Tests.Ksw2_GapPenalties_FollowTheHeaderOfKsw2` | `ExtendD2` accepts `e2 = 0` (`-E 2,0`), refuses `e2 < 0` |
| A5-9b / A5-9c | `Minimap2Pair_Tests` (7 groups + 1) | the whole stdout of the paired mode on 2 100 command lines (`minimap2_pair_oracle.jsonl.gz`): two query files and an interleaved file, PAF without / with `-c` (`mm_pair`), SAM (flags 0x1 0x2 0x8 0x20 0x40 0x80, mate position, TLEN, MAPQ), `--frag=yes` without a preset (forward-forward), options `-F -N -p -k -w -A -B -O -E -s -z --end-bonus --no-pairing -r -g -n -m -M --secondary=yes --heap-sort=no -t -K -I -2` |
| A5-9d | `Minimap2Options_Tests` (9 groups) | 2 401 command lines (`minimap2_options_oracle.jsonl.gz`): index parts (`-I`) and `--split-prefix`, chaining / seeding options with `-c`, output options and `-o FILE`, `--alt` / `--alt-drop`, `--qstrand`, all-vs-all with `-c`, unusual input (lower case, IUPAC, U, empty and very short reads, CRLF, blank lines, multi-line FASTA / FASTQ, comments), a query of 610 kb with more than 65 535 operations (`CG:B:I`), option errors / help / version (stdout, stderr at `-v 2`, exit status) |
| A3-9c2 .. A5-9d | MCP `Minimap2MapToolTests`, `ToolRegistrationContractTests`, `ToolDocsContractTests` | `minimap2_map`: `-c` PAF with `cg` and the tags (whole line prefix), SAM header with the command line, a proper pair (flags 99 / 147, TLEN +-450), exit status and error text, `-o` file, `-I` warning, argument validation; `ksw2_extend` variants `exts2` (`30M100N30M`) and `ll` (score 20 at target 9); tool documents equal the metadata of the code |


## Audit A3-9b (B09 F199): nucmer `postnuc` and the whole pipeline

| Item | Tests | Oracle | Status |
|---|---|---|---|
| A3-9b | `MummerNucmer_Oracle_Tests.Nucmer_FilesEqualTheProgram_AllRows` | 434 `nucmer` 3.23 runs (`nucmer_oracle.jsonl.gz`, `generate_nucmer_oracle.py`): `out.delta` / `out.cluster` text equal, 5 abort rows | as specified |
| A3-9b | `MummerNucmer_Oracle_Tests.LibstdcxxSort_...`, `SwAlign_MatchScore...`, `Postnuc_ReadsTheMgapsTextOfTheProgram` | libstdc++ `std::sort` order (stable below 17 elements), the +3 / -7 score, the program's output for one mgaps text | as specified |
| A3-9b | MCP `EmbossProgramToolsTests.Nucmer_WritesTheDeltaFileOfTheProgram`, `ToolRegistrationContractTests` | `nucmer -l 15` of the F150 example | as specified |

## Audit A3-9b (B09 F200 - F202): the delta programs

| Item | Tests | Oracle | Status |
|---|---|---|---|
| A3-9b | `MummerShow_Oracle_Tests.DeltaPrograms_OutputEqualsTheProgram_AllRuns` | 2 442 runs of `delta-filter`, `show-coords`, `show-aligns`, `show-snps`, `show-diff`, `show-tiling` (+ files), `dnadiff` (`mummer_show_oracle.jsonl.gz`, `generate_mummer_show_oracle.py`): every output text / file equal (dnadiff's hash-ordered lines as sets) | as specified |
| A3-9b | MCP `EmbossProgramToolsTests.MummerDeltaPrograms_...`, `Dnadiff_...`, `ToolRegistrationContractTests`, `ToolDocsContractTests` | the installed programs on the three-substitution and two-contig examples | as specified |

## Audit A3-9d / A3-9e / A3-9f (B09 F204 - F209): the other programs of the MUMmer package

| Item | Tests | Oracle | Status |
|---|---|---|---|
| A3-9e | `MummerCli_Oracle_Tests` (2) | 700 `mummer` runs (`mummer_cli_oracle.jsonl.gz`, `generate_mummer_cli_oracle.py`): stdout and the deterministic stderr lines equal, 47 error runs, option conflicts refused | as specified |
| A3-9d | `MummerPromer_Oracle_Tests.Promer_AllStagesEqualTheProgram_AllRows`, `Translate_...`, `Prepro_...`, `Postpro_...` | 320 `promer` runs (`promer_oracle.jsonl.gz`): delta / cluster / coords / stderr and the temporary files equal; the `prepro` examples (`A*AAAAA*A`, `-m 5`, `-m -3`), the `compdna [-1]` rule | as specified |
| A3-9d | `MummerPromer_Oracle_Tests.DeltaPrograms_OnPromerDeltaFiles_...` | 105 PROMER delta cases (`promer_show_oracle.jsonl.gz`): `delta-filter` 210, `show-coords` 315, `show-aligns` 210, `show-snps` 315, `show-diff` 210, `show-tiling` 234 runs equal | as specified |
| A3-9e | `MummerGaps_Oracle_Tests` (4) | `gaps` 259 + the crash, `delta2blocks` 226 + 20 crashes, `mummer-annotate` 230 (+ 14 undefined, valgrind), `run-mummer1` 55 + 60 failing (`mummer_gaps_oracle.jsonl.gz`) | as specified |
| A3-9e | `MummerDelta2Maf_Oracle_Tests` (2) | 375 `delta2maf` runs (`delta2maf_oracle.jsonl.gz`) | as specified |
| A3-9e / A3-9f | `MummerPerl_Oracle_Tests` (2) | 260 `nucmer2xfig` runs; 170 `nucmer -p` runs: files and stderr equal on 123 | as specified |
| A3-9d .. A3-9f | MCP `MummerProgramToolsTests` (9), `ToolRegistrationContractTests`, `ToolDocsContractTests` | the installed programs on the small examples (`mummer`, `promer`, `show_aligns` / `show_snps` on PROMER, `mummer_gaps`, `delta2blocks`, `mummer_annotate`, `run_mummer1`, `delta2maf`, `nucmer2xfig`, `nucmer` prefix) | as specified |

## Audit A3-9e2 / A3-9e3 / A3-9e4 (B09 F210 - F213): `combineMUMs`, `run-mummer3`, `repeat-match`, `exact-tandems`, `mapview`, `mummerplot`

| Item | Tests | Oracle | Status |
|---|---|---|---|
| A3-9e2 | `MummerCombineMums_Oracle_Tests.CombineMums_AndRunMummer3_EqualTheInstalledPrograms_AllRows` | `combinemums_oracle.jsonl.gz` (`generate_combinemums_oracle.py`): `combineMUMs` >= 200 and `run-mummer3` >= 200 runs equal (files, stdout, stderr), the failing runs fail, the undefined runs are skipped | as specified |
| A3-9e3 | `MummerRepeatMatch_Oracle_Tests.RepeatMatch_AndExactTandems_EqualTheInstalledPrograms_AllRows`, `..._ListsTheMatchesInTheOrderOfTheSuffixTreeOfTheProgram`, `ExactTandems_TheInstalledScriptIsBroken_...` | `repeatmatch_oracle.jsonl.gz` (`generate_repeatmatch_oracle.py`): `repeat-match` >= 200, `exact-tandems` installed >= 200 and intended >= 200 runs equal | as specified |
| A3-9e4 | `MummerMapview_Oracle_Tests` (2) | `mapview_oracle.jsonl.gz` (`generate_mapview_oracle.py`): >= 200 runs equal incl. >= 30 `-f pdf / ps` | as specified |
| A3-9e4 | `MummerPlot_Oracle_Tests` (3) | `mummerplot_oracle.jsonl.gz` (`generate_mummerplot_oracle.py`): >= 200 runs equal incl. the dies of the script | as specified |
| A3-9e2 .. A3-9e4 | MCP `MummerProgramToolsTests` (+ 8), `ToolRegistrationContractTests`, `ToolDocsContractTests` | the installed programs on the small examples (`combine_mums`, `run_mummer3`, `repeat_match`, `exact_tandems`, `mapview`, `mummerplot`) | as specified |


## Audit A2-27c (B09 F224): Biopython coordinate formats bed / psl / chain

Tests (`Seqeron.Genomics.Tests`, against Biopython 1.88): `AlignmentCoordinateFormats_Tests` x3 - `biopython_coord_oracle.tsv` (957 rows from `scripts/alignment/generate_biopython_coord_oracle.py`: writer rows with every `bedN`, PSL `header` / `mask` / `wildcard`, strands of query and target, protein / translated DNA, known and unknown residues, two alignments per file; reader rows over the writers' own text, PSLX, comments, blank lines between chain blocks, 13-column chains, 10 / 11-column BED and other texts Biopython refuses): writers byte for byte (390 / 390), readers equal to `Bio.Align.parse` (567 / 567); MCP `CoordinateAlignmentTests` x3.

F226 (maf): the same test class covers `maf` (`maf` rows of `biopython_coord_oracle.tsv`: 257 rows - writers with header metadata, annotations, empty regions and reverse-strand rows byte for byte; readers incl. refusals); the oracle now holds 1 214 rows (510 writer, 704 reader).

F227 (mauve): `mauve` rows of the same oracle (266 rows: writers with separate files / one combined file and header metadata byte for byte, readers incl. refusals); the oracle now holds 1 480 rows (620 writer, 860 reader). Rows of different printed widths are excluded (uninitialised memory in Biopython's parser).

F228 - F231 (WP53): `AlignmentCoordinateFormats_Tests` now covers sam (318 rows), exonerate (472), msf (306), emboss (202), hhr (258), tabular (203) and the 61 PSLX CDS rows in the same oracle (3 332 rows in all; the readers compare the iterator's metadata, targets and warnings too). MCP `CoordinateAlignmentTests.Write_And_Parse_Sam_And_Exonerate_EqualBiopython`.

F232 (WP53): `SpoaProgram_Oracle_Tests` x3 (`spoa_oracle.tsv`: 441 command lines of the installed spoa 4.0.8 compared by exit status, standard output, standard error and the DOT file, with the 256-bit and the 128-bit engine), `SpoaProgram_Tests` x5 (known GFA / MSA / consensus of a three-read set, version / help / getopt errors, the invalid-FASTA abort, the DOT file), MCP `SpoaTests` x2.

F233 (WP53): `EmbossMultiRowAlignment_Oracle_Tests` x2 (`emboss_multirow_oracle.tsv`: 1 200 runs of the installed `aligncopy` - 800 byte-equal outputs of `unknown` / `multiple` / `simple` / `srs` and 400 refusals of the pair-markup formats), MCP `EmbossFormatTests.WriteAlignment_ThreeRows_SimpleHasTheConsensusMarkup_PairFormatsRefuseLikeTheProgram`.

F234 - F236 (WP53): `AlignmentCoordinateBigBed_Tests`, `AlignmentCoordinateBigMaf_Tests`, `AlignmentCoordinateBigPsl_Tests` (3 each: >= 200 writer rows byte for byte with the zlib calls of Biopython injected, >= 200 reader rows structurally equal to `Bio.Align.parse`, refusals with the same outcome), MCP `BigFormatTests` x4.

F237 (WP53): `TCoffeeScoreAscii_Oracle_Tests` x2 (`tcoffee_score_oracle.tsv`: 300 alignments scored by the installed t_coffee 13.41, the whole `score_ascii` file compared; the refusals), MCP `BigFormatTests.TCoffeeEvaluate_AsTheProgram`.



## Audit A2-19b (B09 F283): MAFFT 7.505, stage 2 (three and more sequences, the progressive strategies)

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `mafft` 7.505-1): `SequenceAligner_MafftProgressive_Tests` x33 (`mafft_progressive_oracle.tsv.gz`, `scripts/alignment/generate_mafft_progressive_oracle.py`: **6 530 sets in 28 strategy groups, at least 210 each**; one test per group compares for every set the rows and the program's standard error (SHA-256 of the whole text, the full text for 253 sets): FFT-NS-2 (protein, DNA, 21 - 45 sequences, one-residue to 14-residue and unrelated sequences, `--anysymbol` with unusual symbols and `-` in the input, 20 refusals of the plain command on letters outside the alphabet), FFT-NS-1 (`--retree 1`), NW-NS-2 (`--nofft`), NW-NS-1, `--retree 3`, `--6merpair`, `--10merpair`, `--op` / `--ep`, `--exp`, `--opdist`, `--bl` 30 / 45 / 80, `--jtt`, `--tm`, `--kimura`, `--kappa`, `--fmodel`, `--nwildcard`, `--leavegappyregion`, `--termgappenalty`, `--unweight`, `--averagelinkage`, `--minimumlinkage`, `--mixedlinkage`, `--reorder`, `--fft`, `--thread 4` (rows only: the program's progress text with threads is written by competing threads), `--nuc`, `--amino`; plus `Oracle_HasEveryStrategy`, `Threads_DoNotChangeTheAlignment`, `Reorder_PutsTheSequencesInTheOrderOfTheGuideTree`, `HandRun_ThreeProteins_FftNs2`, `Contracts` (`--retree 0` refused, tuple size 10 for amino acids refused, bad `--bl`, empty residues, cancellation, `Quiet`, the strategy text)), `SequenceAligner_MafftPair_Tests` x886 and `SequenceAligner_Mafft_Tests` x6 (the pair path now runs through the same engine: unchanged), T-Coffee `MafftPair_EveryRowEqualsTheProgram` (460), MCP `MafftTests` x4 (three sequences, `--retree 0`, the standard error, formatted output).

| ID | Test | Sets | Behaviour | Source |
|----|------|------|-----------|--------|
| MP1 | `RowsAndStandardError_EqualMafft(<strategy>)` | 6 530 | rows and standard error equal the program | oracle |
| MP2 | `Oracle_HasEveryStrategy` | - | >= 5 000 sets, every group >= 200, >= 25 groups, >= 10 refusals, >= 150 full texts of standard error, up to 45 sequences | shape |
| MP3 | `Threads_DoNotChangeTheAlignment` | 40 | `Threads = 4` and `0` give the same rows | oracle (`--thread 4` rows) |
| MP4 | `Reorder_PutsTheSequencesInTheOrderOfTheGuideTree` | 20 | same rows, other order | property |
| MP5 | `HandRun_ThreeProteins_FftNs2` / `Contracts` | - | letters preserved, equal lengths; refusals; `Quiet`; strategy text | hand / contract |

## Audit A2-19c (B09 F284): MAFFT 7.505, stage 3 (`--maxiterate`, FFT-NS-i / NW-NS-i)

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `mafft` 7.505-1): `SequenceAligner_MafftIterative_Tests` x26 (`mafft_iterative_oracle.tsv.gz`, `scripts/alignment/generate_mafft_iterative_oracle.py`: **5 360 sets in 23 strategy groups, at least 210 each**; one test per group compares the rows and the standard error (SHA-256 of the whole text, the full text for every 25th set) with the program: `--maxiterate` 1 / 2 / 5 / 1000, `--nofft`, `--retree 1`, `--bl`, `--jtt`, `--tm`, `--op` / `--ep`, `--exp`, `--leavegappyregion`, `--unweight`, linkage options, `--reorder`, `--kappa`, `--fmodel`, `--nwildcard`, `--6merpair` / `--10merpair`, `--thread 4 --threadit 0` (rows only), `--anysymbol`, `--nuc` / `--amino`, two sequences), the shape test, the refusal of `Threads > 0` with an iteration (the program is non-deterministic there: ten runs, ten different alignments), the strategy text; `SequenceAligner_MafftProgressive_Tests` x33 (shared helpers, unchanged oracle), MCP `MafftTests` x5 (+ `maxIterate`).

| ID | Test | Sets | Behaviour | Source |
|----|------|------|-----------|--------|
| MI1 | `RowsAndStandardError_EqualMafft(<strategy>)` | 5 360 | rows and standard error equal the program | oracle |
| MI2 | `Oracle_HasEveryStrategy` | - | >= 5 000 sets, every group >= 200, >= 20 groups, two-sequence group >= 200 | shape |
| MI3 | threads refusal | - | `Threads > 0` with `MaxIterate > 0` and no `ThreadsIterate = 0`: `NotSupportedException` | proof of non-determinism |
| MI4 | strategy text | - | "FFT-NS-i (Standard)" / "Accurate but slow" / "Iterative refinement method (max. N iterations)" | program text |

## Audit A2-19c part 2 (B09 F285): MAFFT 7.505, stage 4 (`--globalpair` / `--localpair` / `--genafpair`, G-INS-1 / L-INS-1 / E-INS-1)

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `mafft` 7.505-1): `SequenceAligner_MafftPairLibrary_Tests` x62 (`mafft_pairlib_oracle.tsv.gz`, `scripts/alignment/generate_mafft_pairlib_oracle.py`: **13 386 sets in 57 strategy groups, at least 210 each**; one test per group compares the rows and the standard error (SHA-256 of the whole text, the full text for every 25th set) with the program: for each of G-INS-1, L-INS-1, E-INS-1 the default, `--op` / `--ep`, `--exp`, the library's own gap options, `--weighti`, `--bl`, `--jtt`, `--tm`, `--kappa`, `--fmodel`, `--nwildcard`, `--leavegappyregion`, `--termgappenalty`, `--unweight`, `--reorder`, `--thread 4` (rows only), `--nuc`, `--amino`, two sequences), the shape test, the hand-run degenerate case, threads, contracts, strategy text; MCP `MafftTests` x6 (+ `pairLibrary`).

| ID | Test | Sets | Behaviour | Source |
|----|------|------|-----------|--------|
| MQ1 | `RowsAndStandardError_EqualMafft(<strategy>)` | 13 386 | rows and standard error equal the program | oracle |
| MQ2 | `Oracle_HasEveryStrategy` | - | >= 9 000 sets, every group >= 200, >= 57 groups, >= 3 000 sets per pair library, >= 10 refusals | shape |
| MQ3 | `NegativeDistances_ShiftTheMatrixOfEveryStep` | 1 | `--globalpair --fmodel` on six short DNA sequences keeps the sequences apart, like the program | hand run of mafft 7.505 |
| MQ4 | `Threads_DoNotChangeTheAlignment` | 30 | `Threads = 4` and `0` give the same rows | oracle (`-thread` rows) |
| MQ5 | `Contracts` / `Strategy_Text_NamesThePairLibrary` | - | the iterative refinement with a pair library and `--weighti 0` are refused; letters outside the alphabet; cancellation; `Quiet`; the strategy texts of G / L / E | contract |

## Audit A2-19c part 3 (B09 F286): MAFFT 7.505, stage 5 (`--maxiterate` with `--globalpair` / `--localpair` / `--genafpair`, G-INS-i / L-INS-i / E-INS-i)

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `mafft` 7.505-1): `SequenceAligner_MafftPairLibraryIterative_Tests` x63 (`mafft_pairlib_iterative_oracle.tsv.gz`, `scripts/alignment/generate_mafft_pairlib_iterative_oracle.py`: **13 620 sets in 60 strategy groups, at least 210 each**; one test per group compares the rows and the standard error (SHA-256 of the whole text, the full text for every 25th set) with the program: for each of G-INS-i, L-INS-i, E-INS-i `--maxiterate` 1000 / 1 / 2 / 5, the library's gap options, `--op` / `--ep`, `--weighti`, `--bl`, `--jtt`, `--tm`, `--kappa`, `--fmodel`, `--nwildcard`, `--leavegappyregion`, `--unweight`, `--reorder`, `--thread 4 --threadit 0` (rows only), `--nuc`, `--amino`, two sequences), the shape test, the refusal of threads in the iterative step, the strategy texts.

| ID | Test | Sets | Behaviour | Source |
|----|------|------|-----------|--------|
| MR1 | `RowsAndStandardError_EqualMafft(<strategy>)` | 13 620 | rows and standard error equal the program | oracle |
| MR2 | `Oracle_HasEveryStrategy` | - | >= 9 000 sets, every group >= 200, >= 60 groups, >= 3 000 sets per pair library, >= 10 refusals | shape |
| MR3 | threads refusal | - | `Threads > 0` with an iteration and a pair library: `NotSupportedException`; `ThreadsIterate = 0` equals the single-thread run | proof of non-determinism (F284) |
| MR4 | strategy text | - | "G-INS-i (Suitable for sequences of similar lengths, very slow)" / "L-INS-i ..." / "E-INS-i ..." with "(<N)" | program text |

## Audit A2-19c part 4 (B09 F287): MAFFT 7.505, stage 6 (`--auto`)

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `mafft` 7.505-1): `SequenceAligner_MafftAuto_Tests` x13 (`mafft_auto_oracle.tsv.gz`, `scripts/alignment/generate_mafft_auto_oracle.py`: **2 508 sets in 11 strategy groups, at least 220 each**, every branch of the rule); one test per group compares the rows and the standard error (SHA-256 of the whole text, the full text for every 25th set) with the program.

| ID | Test | Sets | Behaviour | Source |
|----|------|------|-----------|--------|
| MA1 | `RowsAndStandardError_EqualMafft(<strategy>)` | 2 508 | rows and standard error equal the program | oracle |
| MA2 | `Oracle_HasEveryBranchOfTheRule` | - | >= 2 000 sets, every group >= 200, sets of 100 - 199, 200 - 499 and 500+ sequences, refusals, full texts | shape |
| MA3 | `Rule_PicksTheStrategyOfTheScript` | 4 | 5 / 100 / 200 / 500 sequences: L-INS-i (<16), L-INS-i (<2), FFT-NS-i (2 iterations), FFT-NS-2 | strategy text |

## Audit A2-14d (B09 F297): ClustalW UPGMA with iteration and the profile commands

`SequenceAligner_ClustalWUpgmaIteration_Tests` (`clustalw_upgma_iteration_oracle.tsv`, 800 sets of the user-run `-O0` build): inventory (250 align-alignment, 200 align-tree, 175 profile, 175 sequences; 400 DNA), rows equal the program per mode (`MultipleAlignClustalW` with `Clustering = Upgma` + `Iteration`, `AlignClustalWProfiles`, `AlignClustalWSequencesToProfile`), and UPGMA differs from NJ on > 20 of the 450 align sets (the oracle is not vacuous).


## Audit A2-19c stage 4 (B09 F312 - F314): MAFFT 7.505, `--parttree` / `--dpparttree` / `--fastaparttree`, `--retree 0`, `--treeout` / `--nodeout` / `--distout`

Tests (`Seqeron.Genomics.Tests`, against the installed Debian `mafft` 7.505-1 and the user's run 3 with the real `fasta34`):
- `SequenceAligner_MafftPartTree_Tests` (`mafft_parttree_oracle.tsv.gz`, `scripts/alignment/generate_mafft_parttree_oracle.py`: sets in 14 groups of at least 200; `parttree` and `dpparttree` with `--partsize`, `--groupsize`, `--reorder`, `--treeout`, `--retree` 0 / 1 / 3, `--anysymbol`, model options): one test per group compares rows, output order and names (`Group-n` labels), the guide tree file and the standard error (SHA-256 of the whole text, the full text for every 25th set up to 40 sequences) with the program; shape of the oracle; contracts (strategy text, the refused combinations, `TreeFile`).
- `SequenceAligner_MafftTreeOut_Tests` (`mafft_treeout_oracle.tsv.gz`, `generate_mafft_treeout_oracle.py`: 1 029 sets in 5 groups): rows, order, `input.tree` (with `--nodeout` densities and nodes), `input.hat2` and standard error of `--retree 0`, `--treeout`, `--nodeout`, `--distout`.
- `SequenceAligner_MafftFastaPartTree_Tests` (`mafft_fastaparttree_oracle.tsv.gz`, `import_fastaparttree_run.py`: the 60 sets of the user's run 3): rows equal; contracts. The raw `fasta34` battery (`handoff/A2-19c-fasta34-battery`) is integrated in WP71 (F323 / F324).

F315 - F321 (WP70): `SequenceAligner_MafftProgram_Tests` (`mafft_command_oracle.tsv.gz`: 3 036 command lines of the installed mafft 7.505-1 in 15 groups - format, scoring, iterative, pairlib, auto, parttree, treeout, treeout-iter, treeout-pair, weighti0, passthrough, threads, edge, add, contract - compared by return code, standard output, files and standard error (SHA-256, full text for every 25th case); one test per group, oracle shape, `SplitCommandLine`, contracts), MCP `MafftCommandTests`. Updated contracts: `--retree 0` with a pair library and `--weighti 0` now align; gap-only and non-ASCII sequences are accepted as by the program.

F322 - F325 (WP71): `SequenceAligner_TCoffeeSapDaliRuns_Tests` +2 (`DaliPair_RealDaliLite33_EveryRowEqualsThePortFedWithTheStandardOutputOfEveryCall`: the 60 rows of run 10, 272 calls, 45 alignments + 15 stops; `DaliLite33_WritesTheAlignmentToHtmlFilesOnly_NeverToTheStandardOutput`), `SequenceAligner_MafftFasta34Battery_Tests` (4; `fasta34_battery_oracle.tsv.gz`, `convert_fasta34_battery_returned.py`: 340 raw outputs, 4 931 printed lines), `SequenceAligner_MafftFastaPartTreeFull_Tests` (2; `mafft_fastaparttree_full_oracle.tsv.gz`: 200 sets without `--quiet`, rc / rows / names / tree / standard error). Registered (DOABLE-awaiting-user, README STATUS): `handoff/A2-12b-s5-stderr`, `handoff/A2-12b-s6-dalilite-old`, `handoff/A2-19c-fastapair`.

F326 - F329 (WP72): `SequenceAligner_MafftCompactTree_Tests` (`mafft_compacttree_oracle.tsv.gz`: 3 414 sets in 16 groups - pileup, randomchain, large, memsavetree, memsavetreex, stepadd, youngestlinkage, treeext-misc, treein, treein-err, treein-keyword, treein-auto, treein-iter, treein-pair, treein-pair-err, large-pair; `mafft_memsave_oracle.tsv.gz`: memsave, memsave-pair, memsave-other, longcols, longparttree; `mafft_auto20k_oracle.tsv.gz`: `--auto` with 20 000 sequences; `scripts/alignment/generate_mafft_compacttree_oracle.py`): oracle shape (every group at least 200 sets, the heavy groups 3 / 4 / 1), one test per group (return code, standard output, files, standard error), `CScanner` = glibc `sscanf`, `printf` of NaN / infinity, contracts (the refusals with a random temporary directory or a process id, a wrong tree), the library options equal the command line. `SequenceAligner_MafftProgram_Tests` shares `Verify` / `Load`.

F330 - F333 (WP72, A2-19c-s5): `SequenceAligner_MafftS5_Tests` (`mafft_s5_oracle.tsv.gz`: `skipiterate` 210, `core` 209, `aamatrix` 209, `additer` 210, `addprofile` 210 sets of the installed mafft 7.505-1, `scripts/alignment/generate_mafft_s5_oracle.py`): every group at least 200 sets, the warning path and the fixed subalignments are present, one test per group (return code, standard output, files, the whole standard error).

F334 - F338 (WP73): `SequenceAligner_MafftWp73_Tests` (`mafft_wp73_oracle.tsv.gz`: `nan` 324, `core-anysymbol` 240, `add-pairlib` 330, `add-large` 330, `smoothing` 323 sets of the installed mafft 7.505-1, `scripts/alignment/generate_mafft_wp73_oracle.py`): oracle shape (every group at least 200 sets, the NaN / infinity spellings, the stops of `dvtditr`, the tree format error, `--genafpair`, the stops of `--addprofile`, `--keeplength` / `--mapout`), one test per group (return code, standard output, files, the whole standard error), `CommonIpState` (allocation sizes, zeroed on growth, shared and not cleared, the switch to the memory-saving program), `DpCapacity` (`ll = max( 1.3 lgth, orlgth ) + 100`), the minimal NaN cases, `--add` with `--localpair` keeps the old columns. `scripts/alignment/verify_mafft_lhlimit_divided.py` (one divided node, heavy: not in the suite).

F340 (WP74): `SequenceAligner_MafftMerge_Tests` (`mafft_wp74_merge_oracle.tsv.gz`: `merge` 330, `merge-pair` 330, `merge-iter` 330, `merge-err` 300, `merge-tree` 330 sets of the installed mafft 7.505-1, `scripts/alignment/generate_mafft_wp74_oracle.py merge merge-pair merge-iter merge-err merge-tree`): oracle shape (every group at least 200 sets; negative table numbers, `--treeout` / `--distout` files, the file `GuideTree`, the stops "must be aligned", "appears in different groups", "does not exist in the input sequence file", "Format error?", the copy of `infile.tree` that fails), one test per group (return code, standard output, files, the whole standard error), `TwoSubalignments_KeepTheirColumns`, `SubalignmentThatIsNoGroupOfTheTree_StopsDisttbfastWithStatusZeroAndLeavesTheGuideTree`, `TableNumberFarBehindTheBlock_IsRefused` (valgrind proof in B09.md F340).

F341 (WP74): `SequenceAligner_MafftText_Tests` (`mafft_wp74_text_oracle.tsv.gz`: `text` 206, `text-format` 210, `text-pair` 210, `text-iter` 210, `text-matrix` 210, `text-err` 210 sets, `generate_mafft_wp74_oracle.py text text-format text-pair text-iter text-matrix text-err`): oracle shape (bytes above 127, control characters, CLUSTAL / PHYLIP, the "Score(...)" lines, '=' '<' '>' in a sequence, `--text` with `--anysymbol`, malformed matrix lines, a negative average of the diagonal), one test per group, `Text_AlignsEveryCharacterAsALetter`, `TextMatrix_ScoresTheFileSets`, `OneIterationWithText_IsRefused`.

F342 (WP74): `SequenceAligner_MafftSeed_Tests` (`mafft_wp74_seed_oracle.tsv.gz`: `seed` 210, `seed-multi` 210, `seedtable` 210, `seed-err` 210, `seed-opt` 245, `seed-large` 213 sets of the installed mafft 7.505-1, `scripts/alignment/generate_mafft_wp74_oracle.py seed seed-multi seedtable seed-err seed-opt seed-large`): oracle shape (every group at least 200 sets; the seeds in the output, `--anysymbol`, pair libraries, `--maxiterate`, `--treeout`, the warning box of the script, the standard error of `multi2hat3s`, two or three seed files, blocks of kind 'k' and 'h', the stops "Use either one of seedtable and seed", "At least 2 sequences should be input!", the nodepair branch with `--large` / `--memsavetree` / `--stepadd`), one test per group (return code, standard output, files, the whole standard error), `Multi2Hat3s_WritesTheSeedsAndTheBlocksOfEveryPair`, `Seed_KeepsTheSeedsAndAlignsTheInputToThem`, `SeedWithPartTree_IsImpossible`, `Clustal_ColumnOfCAndU_GetsNoMark`, `SeedWithMemSave_StopsInTbfast`, `TenMerPairOnProtein_StopsWithTheMessageOfDisttbfast`, `SeedTable_WithAShortLine_IsRefused` (valgrind proof in B09.md F342).

F343 (WP74): `SequenceAligner_MafftShift_Tests` (`mafft_wp74_shift_oracle.tsv.gz`: `shift` 260 sets of the installed mafft 7.505-1, `scripts/alignment/generate_mafft_wp74_oracle.py shift`): oracle shape (x below 10 with `--maxiterate`, `--retree`, `--large` / `--memsavetree` / `--stepadd`, `--weighti`; x of 10 or more; the script's stops "supported only with the --globalpair option" and "shiftpenalty must be >1."), every set equal (return code, standard output, files, the whole standard error), `ShiftPenaltyOfOne_ChangesTheAlignment`, `ShiftPenaltyBelowOne_StopsTheScript`, `ShiftPenaltyWithLocalPair_StopsTheScript`.

F344 (WP74): `SequenceAligner_MafftUnalign_Tests` (`mafft_wp74_unalign_oracle.tsv.gz`: `unalign` 300 sets of the installed mafft 7.505-1, `scripts/alignment/generate_mafft_wp74_oracle.py unalign`): oracle shape (`--allowshift`, `--unalignlevel x`, with a shift penalty, nodepair, a user tree, `--weighti`, tree / distance files; the script's stops), every set equal (return code, standard output, files, the whole standard error), `AllowShift_ChangesTheAlignment`, `UnalignLevel_LeavesTheDistantPartUnaligned`, `UnalignLevelAbove1_StopsTheScript`, `UnalignLevelWithTheIterativeRefinement_IsNotPortedYet`.

F345 (WP74): `SequenceAligner_MafftUnalignIter_Tests` (`mafft_wp74_unaligniter_oracle.tsv.gz`: `unalign-iter` 330 sets of the installed mafft 7.505-1, `scripts/alignment/generate_mafft_wp74_oracle.py unalign-iter`): oracle shape (`--allowshift`, `--unalignlevel x`, every successful set iterative, `--skipiterate`, `--shiftpenalty`, `--treein`, `--core`, `--weighti`; the script's stops: other methods, `--large` with the iterative refinement), every set equal (return code, standard output, files, the whole standard error), `AllowShiftWithIteration_ChangesTheAlignment`, `UnalignLevelWithIteration_ReportsTheClassesOfDistance`.

F346 - F349 (WP75): `SequenceAligner_MafftFastaPair_Tests` (5; `fasta34_align_oracle.tsv.gz` + `mafft_fastapair_oracle.tsv.gz`, `scripts/alignment/convert_fastapair_returned.py`, the user's run of `handoff/A2-19c-fastapair`): `Oracle_Shape` (180 sets, 886 calls, 62 segmentation faults of `dndfast7`, 41 "count (fasta34 -z 3)" stops, 162 histograms, 724 uninitialised statistics), `EveryRawFasta34Output_EqualsThePort_ByteForByte` (886 raw outputs of `fasta34 [-A] -z3 -m10 [-n] -Q -b500000 -E500000 -d500000`), `Dndfast7_Hat2Hat3StandardErrorAndExitStatus_EqualTheProgram_OnEverySet` (179 + 1 refused), `Dndfast7_TheProgramReadsAnUnassignedScore_IsRefused` (set 161: the stored score is 32767 = the upper half of a stack address), `EveryMafftRun_ReturnCodeRowsNamesTreeHat2AndStandardError_EqualTheProgram` (`MafftProgram.Run`, 179 + 1 refused). Registered (DOABLE-awaiting-user, README STATUS): `handoff/A2-19c-fastapair2` (240 sets, the success path of the nucleotide reader).

F351 (WP76): `SequenceAligner_TCoffeeSapDaliRuns_Tests.DaliPair_FifteenStops_StandardErrorOfTheProgramEqualsTheMessageOfThePort` (+1): the 15 stopped `dali_pair` sets of run 10 re-run with t_coffee's standard error (run 11, section `s4g`): each row is the same set as in run 10 (`FAIL:1`), the recorded block equals `TCoffeeAbortedException.NoMethodStandardError(commandLine)` byte for byte, the port fed with that set's DaliLite output throws `TCoffeeAbortedException` (exit status 1, `Reason` starts with `NoMethodMessage` = "You have not provided any method or enough Sequences[FATAL]").

F352 - F354 (WP76): `SequenceAligner_MafftAddSingle_Tests` (`mafft_wp75_oracle.tsv.gz`, `scripts/alignment/generate_mafft_wp75_oracle.py`, 1 730 sets of the installed mafft 7.505-1 in 8 groups): `Oracle_HasEveryGroup` (shape: every group >= 200 sets, `--addtotop`, `--keeplength`, `--codonpos`, `--codonscore`, `--treeout`, `--treein`, the stops), `Group_EqualsMafft` x 8 (return code, standard output, files and the whole standard error), `SingleReferenceWithTreeOut_TreeFileStartsWithNullPointer`.
F355 - F356 (WP76): `SequenceAligner_MafftDirection_Tests` (`mafft_wp76_oracle.tsv.gz`, `scripts/alignment/generate_mafft_wp76_oracle.py`, 840 sets of the installed mafft 7.505-1 in 4 groups `dir`, `dir-add`, `dir-merge`, `anchors`): `Oracle_HasEveryGroup` (shape: every group >= 200 sets, `_R_` titles, both modes, `--anysymbol`, `--merge`, the stops, the anchor files), `Group_EqualsMafft` x 4 (return code, standard output, files and the whole standard error), `ReverseComplementedMember_GetsRPrefixAndIsAlignedAsForward`, `DirMerge_TurnedMemberOfASubalignment_StopsWithTheMessageOfSetdirection`.
F357 (WP77): `SequenceAligner_MafftSp_Tests` (`mafft_wp77_oracle.tsv.gz`, `scripts/alignment/generate_mafft_wp77_oracle.py`, 1523 sets of the installed mafft 7.505-1: `sp` 210, `sp-opt` 210, `sp-iter` 227, `sp-pair` 210, `sp-tree` 210, `sp-unalign` 210, `sp-add` 246): `Oracle_HasEveryGroup` (shape), `Group_EqualsMafft` x 7 (return code, standard output, files, the whole standard error), `Sp_FourProteins_EqualsTheInstalledMafft`, `SpWithParttree_SplittbfastDoesNotKnowTheOptionAndStops`, `SpAdd_TheCheckReadsTheMatrixBeforeItsFirstRow_IsRefusedWithTheProof`, `MaxiterateWithScoreout_IsRefusedAsTheProgramReadsAFreedBlock` x 2, `SpWithTwoSequencesAndUnalignlevel_TakeTheDistancesFromTheOnlyNodeOfTheTree` x 2. F358 (WP77): no test until the user's run of the Docker package `handoff/A2-19c-last` is returned (the planned `SequenceAligner_MafftLast_Tests` / `SequenceAligner_LastCalls_Tests` are in B09.md Leftovers).

F359 (WP78): `SequenceAligner_MafftHybridPair_Tests` (`mafft_wp78_oracle.tsv.gz`, `scripts/alignment/generate_mafft_wp78_oracle.py`, 1 199 sets of the installed mafft 7.505-1: `hybrid` 224, `hybrid-opt` 232, `hybrid-iter` 222, `hybrid-tree` 219, `hybrid-add` 302): `Oracle_HasEveryGroup`, `Group_EqualsMafft` x 5, `HybridPair_FourProteins_...`, `HybridPair_WithoutAddedSequences_...`, `ScoreoutWithTbfast_IsRefusedAsTheProgramReadsAReleasedTable` x 3, `ThreadsWithoutAddedSequences_AreRefusedAsPairlocalalignReadsAJobThatDoesNotExist` x 2, `MissingParameterFile_...` x 2. F362 (WP78): `SequenceAligner_MsaGuideDistance_Tests` (117 baseline families `msa_baseline_wp78.tsv.gz` equal after the exact speed-ups, `LinearIdentityCount` against the alignment on 600 random pairs, the k-tuple distance on the identity scale, the work limit `MsaOptions.FastDistanceCells`).

F369 (WP81): `SequenceAligner_MafftFastaPair_Tests` parametrised over both oracles (run 1: 180 sets, 886 calls; run 2 = `fasta34_align2_oracle.tsv.gz` + `mafft_fastapair2_oracle.tsv.gz`: 253 sets of the user's second run, 551 raw `fasta34` calls, `scripts/alignment/convert_fastapair_returned.py <zip> [<zip> ...] 2`): `Oracle2_Shape` (253 sets, 551 calls, 205 with `-n`, 152 with `-A`, 9 sets with named files, 199 segmentation faults, 6 "count" stops, 48 normal runs, 253 complete runs of `mafft` from run 3: 47 exit 0 with rows, 206 exit 1), `EveryRawFasta34Output_EqualsThePort_ByteForByte("2")` 551 / 551, `Dndfast7_Hat2Hat3StandardErrorAndExitStatus_EqualTheProgram_OnEverySet("2")` 253 / 253, `EveryMafftRun_ReturnCodeRowsNamesTreeHat2AndStandardError_EqualTheProgram("2")` (F373, WP82, run 3 integrated: exit status 253 / 253, rows + names of the 47 finished runs, standard error 253 / 253 equal; tree and hat2 file are empty in all 253 runs (no `--treeout` run finished, `mafft` removes `hat2`), so those two comparisons are vacuous until run 4; the test also compares the raw standard output (CLUSTAL / PHYLIP / ...) and the output files of the run (`.map`, `.tree` ...) where the oracle has them - run 4 of the package, sets 254 - 288 - and the FASTA parser of the test ignores lines before the first header).
F373 (WP82): `convert_fastapair_returned.py` accepts the 10-column `results.tsv` of the corrected package (error column), the raw `<k>.stdout.gz` and `<k>.files.json.gz`; `Oracle2_Shape` counts the complete runs.
F375 (WP84): `Oracle2_Shape` = all 288 sets / 695 raw calls (run 4 = sets 254 - 288: CLUSTAL, PHYLIP, FASTA, `--add` family, `--seed`, `--merge`, `--treein`, `--parttree`, `--text`, `--core`, `--thread 2`; 35 raw standard outputs, 1 output file); `EveryMafftRun_..("2")` compares exit status, rows, names, tree, hat2, raw standard output, output files and standard error of all 288 sets; `--thread n` (n > 1): `NormaliseThreadSchedule` removes only the scheduler-dependent thread numbers and order of the STEP / Reallocating lines (the set of steps and the list of buffer sizes stay compared). Port: `treebasethread` progress text (`TreeBase(.., threadsTb)`, `alloclen <= len1 + len2`).
F370 - F372 (WP81): no code test (Docker packages `A2-19c-rna`, `A2-12b-s6b-dalilite-snapshots`, `A2-19c-last` corrected; `convert_last_returned.py` normalises the random names and knows the group `last-crash`).
F376 (WP85): `LastCalls_Oracle_Tests` (`Seqeron.Genomics.Last.Tests`, the test project of the GPL assembly): 724 / 724 `lastal` outputs and 827 / 827 `lastdb` calls of `last_calls_oracle.tsv.gz` byte for byte (header, ambiguity scores, alignment lines); `SequenceAligner_MafftLast_Tests` on `mafft_last_oracle.tsv.gz`: `Oracle_HasEveryGroup` (204 runs; `last-plain` 33, `last-plain-thread` 2, `last-add` 39, `last-protein` 23, `last-stop` 7, `last-crash` 100), equality of return code / standard output / files / standard error per group (104 / 104), the refusal of the 100 `last-crash` runs (message names `putlocalhom_last`, valgrind, `Invalid write of size 4`), `ThePortRefusesExactlyTheRunsInWhichValgrindSeesInvalidWrites` (`last_valgrind_oracle.tsv`, 204 sets), `WithoutLast_TheScriptStopsWithItsInstallText`; MCP `Seqeron.Mcp.Last.Tests` (`mafft_command_last`, registration + docs contract + 3 behaviour tests).

F374 (WP83): `SequenceAligner_MafftRna_Tests` (`mafft_rna_oracle.tsv.gz` via `scripts/alignment/convert_rna_returned.py`, 150 sets of the user's run 2; `mafft_rnaalifold_oracle.tsv.gz` via `scripts/alignment/generate_mafft_rnaalifold_oracle.py`, 100 sandbox sets): `Oracle_Shape`, `StopsOfTheExtendedInstallation_EqualMafft` x 4 groups (return code, standard output and the whole standard error of 51 sets), `ComputedRuns_AreRefusedNotGuessed` x 3 (the computed runs are not answered with a different alignment), `SandboxRnaalifoldOracle_Shape_AndTheRunsAreRefusedNotGuessed`, `DebianInstallation_RefusesEveryRnaOption` x 5. `MafftProgram.Run(arguments, MafftInstallation, ...)`: the programs of the installation decide which options stop at "Install ...".

F377 (WP86): `SequenceAligner_MafftRna_Tests` now compares the complete runs of run 3 (`mafft_rna_oracle.tsv.gz`, converter groups `contrafold` 16, `dafs-error` 8, `dafspair-stop` 8, `scarnapair-stop` 18, `mccaskill-stop` 1, `mccaskill` 73, `rnaalifold` 25 + 1 abort): `StopsOfTheExtendedInstallation_EqualMafft` x 5 groups (the 16 `--contrafold` runs and the 34 stops: rc, standard output, whole standard error byte for byte), `ExtensionsOnlyInstallation_StopsAtTheInstallTextOfRun2` x 3 (`MafftInstallation.WithExtensionsOnly`: run 2's "Install DAFS" / "Install CONTRAfold"), `DafsWithProtein_StopsWithNucOnly`; the sandbox oracle `mafft_contrafold_oracle.tsv.gz` (`scripts/alignment/generate_mafft_contrafold_oracle.py`: the installed Debian mafft with a private library directory in which `contrafold` / `mxscarnamod` are programs of our own that answer with made-up tables; the real `contrafoldwrap`, `mccaskillwrap`, `tbfast`, `pairlocalalign` run): `CannedContrafold_EqualsMafft` (96 `--contrafold` + 42 `--mccaskill` runs with a non-zero structure weight: foldrna, Lalignmm_hmout, hat4, options), `_WithIterativeRefinement_IsRefusedNotGuessed` (9), `_Shape`. `ContrafoldProgram_Tests` (13 cases): the output format, inside / outside agreement of the log partition coefficient on random sequences (5), posterior sums, hairpin, cutoff, unknown letters; the byte-for-byte comparison with `contrafold predict` waits for run 4 of the Docker package (`out/probes.json`). `MafftCommandTests.MafftCommand_Contrafold_RunsOnlyWithTheParameter` (MCP `mafft_command`, parameter `contrafold`).
F378 (WP87): no C# test (Docker package `A2-12b-s6b-dalilite-snapshots` corrected, run 3; the package's own test is `handoff/A2-12b-s6b-dalilite-snapshots/selftest_mock.py` against a local mock of the Internet Archive). The F322 / F351 locks of the 60 `dali_pair` sets (`StructureAlignerOutputs[DaliPair]`, real DaliLite 3.3) are unchanged.
F379 (WP88): `SequenceAligner_MafftDash_Tests` (191 cases) against `mafft_dash_oracle.jsonl.gz` (run 3 of `handoff/A2-19c-dash`: 209 runs, 427 distinct HTTP exchanges of the real DASH server; the server is the injected `IDashService`, the tests answer from the log): `Client_EqualsTheProgram` - the Go client `dash_client` (`MafftDashClient`) on 35 direct runs: return code, standard output, standard error, `dashsequences`, `hat3.seed` and the requests (the domain pair lines up to order and orientation: the Go program takes the domains from a map) equal; `Mafft_EqualsTheProgram` - `mafft --dash ...` (`MafftInstallation.WithDash`) on 122 runs (105 complete runs, 11 stops of the programs after the structure step, 4 HTML answers of the server, 2 nucleotide stops; return code, standard output, standard error, `.tree` / `.hat2` / `GuideTree` files, number of requests); `LoopingRuns_AreRefusedWithProof` (5 runs with `--dashserver` without the final slash: the client sends the logged 404 / 599 requests, the retries carry no body, no pause, and asks once more - for ever), `HangingRuns_AreRefusedWithProof` (2 direct runs: a request the server never answered), `UnloggedLiveRuns_ReplayedFromTheLoggedSibling` (45 runs that talked to sysimm.org unlogged: 39 equal to the replay of the sibling, 6 differ by the server only: retry lines, other templates, status 21); `DashWithSeed_StopsBeforeTheClientIsCalled_AsTheScriptDoes` (4 command lines checked against the installed mafft 7.505-1: "The combination of --seed and --dash is impossible at present."), `WithoutAService_TheScriptPrintsItsInstallText_AndNothingIsSent` and `ServerWithoutAnswer_IsNeverContactedByTheLibrary` (no implementation of `IDashService`, no reference to `System.Net.Http` in the assembly), `Client_TransportFailure_IsRetried12Times_ThenFatal`, `Client_StatusThatIsNot200_IsSentAgainAtOnce_WithoutBody` (the two rules of `http_query`), `GoJson_SyntaxErrors_HaveTheTextsOfEncodingJson` (15 texts), `GoAtoi_Texts`, `Client_StructuralAlignmentsOfTwoDomains_GiveBlocksOfKindK` (a synthetic two-template query: requests, `hat3`, `dashsequences`, the messages). Package part 4 (`DASH_PART=4`) registered for `--originalseqonly` with the other output formats, more options and the flags of the client.

F382 (WP91): part 4 of `handoff/A2-19c-dash` (100 `mafft --dash` runs, 36 client runs with 12 flag sets, 2 828 exchanges; merged into `mafft_dash_oracle.jsonl.gz`, 512 distinct exchanges, 345 runs): `SequenceAligner_MafftDash_Tests` 340 cases - `Mafft_EqualsTheProgram` on the 98 replayable `mafft4/` runs, `ClientFlags_EqualTheProgram` on the 36 `clientflags/` runs (usage text and exit status 2 of `-bogus`, `-help`, `-structure-only`, `-slice=false`, `-threshold`, `-length`, `-lookaround`, `-filter`, `-scale`, `-alpha`), `ClientRetryAfter599_SendsAnEmptyBody_AndTheRunEndsWithStatus21` (`lookaround2.mix-00`), `SegfaultRuns_AreRefusedWithProof` (2 runs of `--excludehomologs --merge`: tbfast writes behind its table, the shell message has a process id), `GoFlagValues_EqualTheGoStandardLibrary` (575 strings of the oracle `go_flagvalue_oracle.tsv.gz` made by an own Go program), `ClientFlags_Mistakes_AreReportedLikeGoFlagPackage`, `ClientFlags_ValidValues_AreAccepted`, `ClientFlags_DoubleMinus_EndsTheFlags`. `SequenceAligner_MafftF2clDash_Tests` (289): `mafft --originalseqonly` = `f2cl -d` with the stale bytes behind the shortened rows (CLUSTAL / PHYLIP / FASTA, `-N` / `-E`, 288 outputs of the installed f2cl, `f2cl_dash_oracle.jsonl.gz`). `SequenceAligner_MafftSingleSequence_Tests` (161): one input sequence in plain and `--seedtable` runs, 160 command lines of the installed mafft 7.505-1 (`mafft_single_sequence_oracle.jsonl.gz`; the 8 lines with `--treeout` / `--distout` are refused: random temporary name).

F380 (WP89): `ContrafoldProgram_Tests` compares the port with the real CONTRAfold on the 111 probes of run 4 (`contrafold_probes_oracle.tsv.gz`: output file of `predict --posteriors 0.01` and standard output of `predict`, byte for byte; `Posteriors_EqualTheRealProgram_OnAll111Probes`, `PredictedStructure_EqualsTheRealProgram_OnAll111Probes`, shape and nested-structure checks, `T_IsReadAsU_AsTheProgramDoes`, `FilterSequence_*` after SStruct.cpp). `SequenceAligner_MafftRna_Tests`: `MxscarnamodProbes_Shape` (111 outputs), `RealTables_Shape` (72 `contrafold-real` + 28 `mccaskill-real`), `RealTables_Contrafold_PortOfTheProgram_EqualsMafft`, `RealTables_Mccaskill_WithTheRecordedMxscarnaOutput_EqualsMafft` (`mafft_contrafold_real_oracle.tsv.gz`, `--weightr` > 0 with the real tables). Expected values come from the programs' own output, never from the code.

F381 (WP90): no C# test (Docker package `A2-12b-s6b-dalilite-snapshots`: run 3 analysed, run 4 prepared; the package's own test is `handoff/A2-12b-s6b-dalilite-snapshots/selftest_mock.py`, scenario 7 = run 4 against the local mock of the Internet Archive). The F322 / F351 locks of the 60 `dali_pair` sets and of `TCoffeeDaliLiteAlignment` are unchanged.

F383 (WP92): no C# test (Docker package `A2-12b-s6b-dalilite-snapshots`: run 4 analysed by `scripts/alignment/analyse_dalilite_snapshots_run4.py`, run 5 prepared; the package's own test is `handoff/A2-12b-s6b-dalilite-snapshots/selftest_mock.py`, scenario 8 = run 5 against the local mock of the Internet Archive: PDFs behind ASCII85 / LZW, a host nobody asked, a name matrix). The F322 / F351 locks of the 60 `dali_pair` sets and of `TCoffeeDaliLiteAlignment` are unchanged.

F384 (WP93): no C# test (Docker package `A2-12b-s6b-dalilite-snapshots`: run 5 analysed by `scripts/alignment/analyse_dalilite_snapshots_run4.py --run5-full`, run 6 prepared; the package's own test is `handoff/A2-12b-s6b-dalilite-snapshots/selftest_mock.py`, scenario 9 = run 6 against the local mock of the Internet Archive: pages of part a with a link to an archive, a round-2 page, a URL known to earlier runs, a 404, a non-text answer, PDFs, a live PDF; part c = CDX + name matrix; part b = per-chain pages; `DALI_RUN6_PARTS=b`). The F322 / F351 locks of the 60 `dali_pair` sets and of `TCoffeeDaliLiteAlignment` are unchanged.

F385 (WP94): no C# test (Docker package `A2-12b-s6b-dalilite-snapshots`; product code unchanged). The package's own test `handoff/A2-12b-s6b-dalilite-snapshots/selftest_mock.py` (SELFTEST OK) keeps scenarios 1 - 9 and adds scenarios 10 - 14 and a network-down stop against the local mock archive: malformed hrefs (`casp5.html `, `Andreas Heger`, no-break space, fragment, `[ ] | { }`) queued normalised and answered at once with the real back-off scale 1 (the old code waited 33 min per link), raw hrefs kept in the log, `BADHREF` for a host with a space, curl rc 3 = `BADURL` after one request; a 503 retried and answered, a persistent connection reset = `GIVEUP` after 3 retries (counted, listed in `out/run6_gaveup.txt`); `./run.sh run6 resume`: answered requests are not asked again, the GIVEUP is, a second resume asks nothing, a part A in the old log format is resumed; `scripts/alignment/analyse_dalilite_snapshots_run4.py --run6` reads a two-part run 6.

F386 (WP95): no C# test (Docker package `A2-12b-s6b-dalilite-snapshots`; product code unchanged). The package's own test `handoff/A2-12b-s6b-dalilite-snapshots/selftest_mock.py` (SELFTEST OK) keeps scenarios 1 - 14 and adds scenario 15 (run 7 against the local mock archive: only the listed URLs are asked, the links of newly read pages are followed with the filter "Holm-group host or dali / holm / fssp path" to a fixed point (rounds 1 - 4), a URL known to runs 2 - 6, an image, a query string, a presentation, an EBI page without a dali path and a university page are not asked, an archive linked from a round-2 page is probed and kept, a 404 is counted, `run7_*` SUMMARY fields; the analysis script reads run 6 alone (`repaired form NOT ASKED YET`, verdict NOT COMPLETE) and run 6 + run 7 (verdict complete), derives `run7_pages.tsv` from a synthetic run 6 with `--run6-full --emit-run7`, and its `normalize_url` equals the package's). The F322 / F351 locks of the 60 `dali_pair` sets and of `TCoffeeDaliLiteAlignment` are unchanged: the audit question (an older DaliLite that prints `Query` / `Sbjct` to standard output) is still not settled, run 7 asks the last 22 unasked URLs.

F387 (WP96): `SequenceAligner_TCoffeeSapDaliRuns_Tests.DaliLite33_ShimRule_LinesOfIndexHtmlFeedTheGlueRegexesExactlyAsTheWholePage` (+1): the rule of the shim `handoff/A2-12b-s7-dali-shim/dali_shim.py` (print, after the real standard output, the lines of the program's own `index.html` that read `Query <letters> <count>` / `Sbjct <letters> <count>`, tags removed, entities unescaped) restated on the 272 REAL pages of run 10 (the remaining `index.html` of every call): DaliLite's own standard output + the selected lines read through `TCoffeeAligner.TCoffeeDaliLiteAlignment` give exactly the rows the whole page gives (48 blocks = 96 lines, one alignment of one chunk each; the 224 pages without an alignment add no line). The package's own test `selftest_shim.py` (SELFTEST OK, no network) runs the shim script itself (the same 272 pages, a mock program, stale / absent / rewritten page, tags, entities, other shapes, several alignments and chunks, missing program, removed working directory, unwritable log), `merge_deterministic.py` and `scripts/alignment/convert_tcoffee_dali_shim_returned.py` on a synthetic run. NOT added (DOABLE-awaiting-user, README STATUS): the tests that compare every row of the real run (real t_coffee + real DaliLite 3.3 behind the shim, 60 sets x 2 runs) with the port fed with the shim standard output (`integration/SequenceAligner_TCoffeeDaliShim_Tests.cs.skeleton`): they need the user's data and are added together with it (no skipped tests, no fake oracle). The F322 / F351 locks are unchanged.

F389 (WP98): new class `SequenceAligner_TCoffeeDaliShim_Tests` (`Seqeron.Genomics.TCoffee.Tests`, oracle `TestData/Alignment/tcoffee_dali_shim_oracle.tsv.gz`, +3): `DaliPair_ShimmedDaliLite33_EveryRowEqualsThePortFedWithTheShimOutputOfEveryCall` (the 60 rows of the shim run equal the port fed with the shim standard output of every call: 48 alignments byte for byte, 12 stops with exit status 1, the recorded `stop` block = `TCoffeeAbortedException.NoMethodStandardError`; per call arguments, return code 0, `index_state` read, no unmatched line, stdout = real stdout + block lines; constants: 60 sets, 48 alignments, 12 stops, 272 calls, 48 calls with Query / Sbjct accepted by the glue, 17 sets with a block, 17 reached, 43 calls with lowercase letters), `DaliPair_ShimmedDaliLite33_OnlyTheSetsWithABlockDifferFromRun10` (the 43 sets without a block equal their run-10 row; the 17 sets with a block, the 10 changed rows (0, 11, 14, 18, 28, 29, 38, 44, 45, 53) and the 3 stops of run 10 that now align (18, 29, 38)), `DaliPair_ShimmedDaliLite33_RunProvenanceIsRecorded` (merge counts 60 / 60, smoke 24 / 24, t_coffee version, DaliLite tarball and shim sha256). Product change: `TcPairJobEntries` gets the `DaliPair` case (rows -> library entries) it lacked; the helpers of `SequenceAligner_TCoffeeSapDaliRuns_Tests` are `internal` and shared. Limit: the shim moves DaliLite 3.3's own block lines to standard output (no real release prints them there).

F390 (WP99): no test added (no data yet; no skip, no fake oracle). Prepared for the integration WP after the user's `./run.sh lib` run of `handoff/A2-12b-s7-dali-shim`: `DaliPair_ShimmedDaliLite33_LibraryOfTheSuccessPathEqualsThePortLibrary` (for each of the 20 sets and for the full-run library and the `-lib_only` library: the library file t_coffee wrote parsed to `a:p:b:q:weight:count` equals the port library fed with the shim `Query` / `Sbjct` block of every call; a set with no file = no entry and `TCoffeeAbortedException`; the final alignment of the run with `-out_lib` equals the port's; counts from the data) and `DaliPair_ShimmedDaliLite33_LibraryRunsKeepTheAlignmentsOfTheFirstRun` (rows and blocks equal `tcoffee_dali_shim_oracle.tsv.gz` by idx), see `docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim/integration/SequenceAligner_TCoffeeDaliShimLibrary_Tests.cs.skeleton`; port step: `TCoffeeProgramLibraryEntries(sequences, TCoffeeProgramOptions)` factored out of `MultipleAlignTCoffeeProgram`.

F391 (WP100): new class `SequenceAligner_TCoffeeDaliShimLibrary_Tests` (`Seqeron.Genomics.TCoffee.Tests`, oracle `TestData/Alignment/tcoffee_dali_shim_library_oracle.tsv.gz`, +5 tests, no existing lock changed): the library run of the package (`./run.sh lib`, WP99) did NOT reach the structure aligners (248 of 248 DaliLite calls exit 255 on 1-byte extracts; TMalign failed too), so the data are the oracle of the FAILURE path, not of the success path. (1) `DaliPair_ShimLibraryRun_EveryStructureAlignerCallFailedOnEmptyFiles_ProvenDifferenceFromTheFirstRun` pins the proven difference to the first run (exit 255, `pdb_bytes` 1 / 1, no block / `index.html`; the 4 sets 1, 2, 5, 37 equal the first run, the 16 others differ; the 11 `dali_pair` sets equal run 10, the 9 TMalign sets do not); (2) `..._FinalAlignmentsAndStopsEqualThePortWithFailingStructureAligners` (11 alignments + 9 stops equal the port; the recorded standard errors equal `NoMethodStandardError`); (3) `..._LibraryFileEqualsThePortLibrary` (22 library files, 6832 entries, full run = `-lib_only`, 9 stopping sets without file in 18 runs); (4) `TCoffeeProgramLibraryEntries_WithoutStructures_EqualsThePrimaryLibraryOfTheSameMethods`; (5) provenance. New public API `TCoffeeAligner.TCoffeeProgramLibraryEntries(sequences, options)` (one constraint-list builder shared with `TCoffeeProgramRows`). The tests of the success-path library stay in `integration/SequenceAligner_TCoffeeDaliShimLibrary_Tests.cs.skeleton` until `./run.sh lib2` returns.

F392 (WP101): no test or data added, no existing lock changed. The lib2 run of the package (`./run.sh lib2`, returned 2026-12-07) failed its health check in all four kinds of run; the cause of the dead lib / lib2 runs is found and fixed in the package (not in the port): `run.sh` handed the mode to the container as the environment variable `MODE`, which the embedded perl script `extract_from_pdb` of t_coffee (`use Env;`, global `$MODE`) reads, so every `pdb1.pdb` / `pdb2.pdb` had 1 byte (reproduced with the real t_coffee 13.41 package; fixed: `S7_RUN_MODE`, `MODE` hidden from t_coffee, pre-flight that aborts a dead run). The failure-path oracle of F391 (`SequenceAligner_TCoffeeDaliShimLibrary_Tests`) stands unchanged: it records exactly what t_coffee does with empty structures. The success-path library awaits `./run.sh lib3` (DOABLE-awaiting-user); its tests (`integration/SequenceAligner_TCoffeeDaliShimLibrary_Tests.cs.skeleton`) are added with the data.

F393 (WP102): new class `SequenceAligner_TCoffeeDaliShimLibrarySuccess_Tests` (`Seqeron.Genomics.TCoffee.Tests`, oracle `TestData/Alignment/tcoffee_dali_shim_library_success_oracle.tsv.gz`, 34 KB, +6 tests, no existing lock changed; `ShimOutputs` / `ParseLibraryFile` of `SequenceAligner_TCoffeeDaliShimLibrary_Tests` made `internal` for reuse): the SUCCESS-path library of `./run.sh lib3` (real t_coffee 13.41.0.28bdc39, real DaliLite 3.3 behind the shim; 20 sets = 17 with a `Query` / `Sbjct` block + 3 controls; 124 DaliLite calls per kind of run, 0 failed, 48 with a block, extracts >= 4065 bytes). `DaliPair_ShimmedDaliLite33_LibraryOfTheSuccessPathEqualsThePortLibrary`: `TCoffeeAligner.TCoffeeProgramLibraryEntries` fed with the recorded shim output of every call equals the library text of the full run (`-out_lib`) and of `-lib_only -out_lib`: 38 libraries, 11020 entries, 2 runs without a file (control 5 stops); `..._FinalAlignmentsAndStopsEqualThePort_ControlsEqualTheFullRun`: 19 alignments + 1 stop, the ctl / leak runs equal the full run; `..._LibraryRunsKeepTheAlignmentsOfTheFirstRun`: set, structures, TM-align texts, final alignment and the 48 blocks equal the first-run oracle in all four kinds of run; `..._LibraryRunHealth_EveryCallWorkedWithFullSizeStructures`; `..._TheOnlyNondeterministicSetDiffersInTheCpuFooterOnly` (set 18: `! CPU 160` against `! CPU 0`, the line is t_coffee's CPU time, not content; all other recorded footers are 0); `..._LibraryRunProvenanceIsRecorded`. Package: `merge_deterministic.py` ignores the footer (`lib_norm`), converter mode `--lib-success`, supplement archive `returned/A2-12b-s7-lib3-set18-out.zip`. No port change: the port equals the program in every library and alignment.

F394 (WP103): no new oracle data and no change of a lock of this unit; the algorithm page `docs/algorithms/Alignment/Multiple_Sequence_Alignment.md` was renumbered (every section number unique and in order: the duplicate `4.9a`, `4.13`, `4.16`, `4.17`, the `4.10` inside section 5 and the `7.x` / `7.y` / `7.w` / `7.z` got new numbers, the numbers cited by the MCP pages and tests are kept; section 4.4 is the map) and got the sections for F310 (7.8), F350 - F354 (4.26), F358 / F372 / F376 (4.29), F374 / F377 / F380 (4.30) and F389 - F393 (4.10a). The tests cite sections 1, 2.2, 2.4, 3.3, 4.1, 4.3, 5.2 and 6.1: unchanged.

F395 (WP104): new test classes, no oracle data changed, no existing lock changed. `ContrafoldPredictTests` (10, `Seqeron.Mcp.Alignment.Tests`): the tool `contrafold_predict` equals the recorded output of the real `contrafold predict` (mode mea) and `contrafold predict --posteriors` (mode posteriors) on all 111 probes of `contrafold_probes_oracle.tsv.gz`, the direct `ContrafoldProgram` call on the probes of up to 80 nt, the parsed pairs equal the parsed output file, gamma / cutoff / name pass-through, the sequence filter (`GGGGAAAACCCC-unn`), the refusals (unknown and case-sensitive mode, parameters of the other mode, the program's own refusals). `LastProgramToolTests` (11, `Seqeron.Mcp.Last.Tests`): the tools `lastdb` / `lastal` give the recorded stdout, stderr and exit code of all 827 `lastdb` and 724 `lastal` calls of `last_calls_oracle.tsv.gz`, equal the direct `LastPrograms.Run`, return only the files the program wrote, run `lastdb` then `lastal` (TAB, MAF, stdin query, `-V` / `-h`), pass the refusals (`not ported`, missing `-e`, missing database, gap cost 0, `-T 1`, `-j 0`, blast tab, `-F`), the "funny-lookin DNA" warning, argument validation and cancellation. `MatcherProgramToolTests` (7, `Seqeron.Mcp.EmbossPairwiseAlignment.Tests`): `matcher_program` equals the direct `MatcherProgram` and the scores 55, 38, 21, 16, 13, 11 of the recorded `topn_oracle.tsv` row, defaults and names, the formatted report, the sequence qualifiers, the refusals and the warning of a negative penalty, cancellation. `ReachabilityTests` (7, new project `Seqeron.Mcp.ProgramReachability.Tests`, GPL-3.0-or-later): IL reachability of all 768 tool methods against the 100 public entry points of the program classes (63 reached, 37 by design with a recorded reason, 46 Emboss program names all run by a tool, `MafftDashClient` reached by no tool). The tool tests are listed in the registration contract (`ExpectedToolNames`) and the docs contract of the three servers.

F388 (WP97): new test classes (B10 requests, answers in `docs/Validation/review-2026-09/B09-to-B10-answers.md`), no existing lock changed: `SequenceAligner_NonAsciiFold_WP97_Tests` + `Alignment_NonAsciiFold_WP97_Tests` (`Seqeron.Genomics.Tests`, 59 cases, one per API family / site: U+017F must not upper-case to S / match S, U+212A must not lower-case to k / match K, Latin-1 letters keep their case; refusals pinned where the library rejects non-ASCII by design; the 153 invariant folds of sequence characters in `Seqeron.Genomics.Alignment` and the substitution-matrix lookups are `SequenceCase.ToUpperAscii` / `ToLowerAscii`), `OverlapAlignment_VersusSemiGlobal_WP97_Tests` (+3; suffix/prefix and all-ends-free `OverlapAlignment` against `SequenceAligner` ends-free: score never below, 493 / 4 000 and 70 / 4 000 pairs strictly above, tie rules differ in 52 / 3 507 and 87 / 3 930 pairs: decision not to fold), `EmbossMerger_VersusOverlapAlignment_WP97_Tests` (`Seqeron.Genomics.Emboss.PairwiseAlignment.Tests`, GPL, +5: merger port equals `OverlapAlignment` in 3 000 / 3 000 pairs for 50/5, 10/0.5, 12/4 and differs in 373 (gap open = extend) and 195 (fractional gaps) pairs, always in favour of the exact optimiser), `ConsensusRules_BuildVersusComputeVersusSummaryInfo_WP97_Tests` (+6; `SequenceAligner.BuildConsensus` = the core `ComputeConsensusCore(countGaps, threshold 0)` on columns with a unique maximum, ambiguous vs residue on ties, DNA mode drops N; `SummaryInfo.DumbConsensus` / `GapConsensus` = the core for 12 thresholds x requireMultiple, NaN threshold not rejected by `SummaryInfo`, rejected by the public `ComputeConsensus`), `BowtieDp_VersusSemiGlobalAffine_WP97_Tests` (+2; 1 500 reads: Bowtie 2 end-to-end = `SemiGlobalAlignAffine` Fitting in 1 176, the 324 above are exactly those with a gap in the `--gbar 4` zone; Phred-dependent mismatch -6 / -2 vs one matrix value), `Blosum62_CopiesInventory_WP97_Tests` (+6; ProteinAligner, MafftDashBlosum, MUSCLE, miniprot, MHCflurry, promer BLOSUM45 / 62 against the canonical matrix and the SHA-256 of the former literals), `TCoffeeBlosum62Mt_VersusCanonical_WP97_Tests` (`Seqeron.Genomics.TCoffee.Tests`, GPL, +2: 276 cells and the SHA-256 of the former literal), `ProteinAligner_VersusSequenceAlignerLocal_WP97_Tests` (+2; score equal in 5 500 / 5 500 pairs, coordinates 1 500 / 1 500 and 3 997 / 4 000, counts 3 994 / 4 000: tied optima). 85 tests, none skipped.

## Audit R15-6 (B09 WP105, F396): ClustalW tree commands and input formats

Tests (`Seqeron.Genomics.ClustalW.Tests`, against the installed `clustalw` 2.1; oracle rows `{id, group, mode, args, files, stdout, stderr, rc, out}` loaded by `ClustalWProgramOracle`):
`SequenceAligner_ClustalWTreeCommands_Tests` - `Group_ReproducesTheProgram_ByteForByte` for the nine option groups of `clustalw_tree_oracle.jsonl.gz` (`tree`, `bootstrap`, `outputtree`, `kimura`, `tossgaps`, `pim`, `stats`, `seed`, `bootlabels`; 300 sets each: stdout, stderr, exit status and every written file equal; `-ALIGN -STATS` rows compare the files with the clock masked), the oracle-inventory test (every group has >= 300 rows, the groups exercise the option values), the seed and RNG tests, three UPGMA tests (structure of the rooted tree, the join log, the two-sequence form) and, since B09 WP108c (F406, R15-6a), the program oracle of the UPGMA output: `UpgmaGroup_ReproducesTheO0BuildOfTheProgram_ByteForByte` for the six groups of `clustalw_upgma_tree_oracle.jsonl.gz` (`upgmatree`, `upgmaoutputtree`, `upgmakimura`, `upgmatossgaps`, `upgmapim`, `upgmastats`; 300 sets each = 1 800 rows from the user's run of the unmodified Debian 2.1+lgpl-7 source built at `-O0`, `handoff/A2-14f-clustalw-upgma-tree`: stdout, stderr, exit status and every written file equal, 2 750 files), `UpgmaOracle_ExercisesTheFeatures_ItClaims` and `UpgmaOracle_RowsWithAnExitStatusAbove128_AreRefusalsNotCrashes` (49 rows with status 1, 22 with status 255 and `ERROR: Empty sequences found`, none with a signal status).
`SequenceAligner_ClustalWInputFormats_Tests` - `Reader_ReproducesTheProgram_ByteForByte` for the nine readers of `clustalw_input_formats_oracle.jsonl.gz` (pearson, pir, msf, rsf, embl, clustal, gde, phylip, nexus; 300 files each, read by `-CONVERT`, `-TREE`, `-TREE -QUIET`, `-BOOTSTRAP=3 -SEED=7`), `Oracle_ReadsEveryFormat_AndRefusesTheOthers` (PHYLIP and NEXUS: exit status 255 and "No sequences in file. No alignment!" on all 600), the PIR title test, `ProfileFiles_InTheOtherFormats_ReproduceTheProgram_WithTheirFeatureTablesAndMasks` (320 profile pairs, `clustalw_profile_formats_oracle.jsonl.gz`) and `Align_OfPirPearsonRsfEmblFiles_WritesTheTitlesOfThePirEntries` (128 `-ALIGN` runs).
`ClustalWCommandLine_Tests` - the former refusals of `-TREE` and of PHYLIP input are now asserted as the program's behaviour (`-TREE` tree text, PHYLIP refusal through `ClustalWInputException`). MCP (`Seqeron.Mcp.MultipleAlignment.Tests`, `ClustalWCommandToolTests`): `-TREE -PIM -OUTPUTTREE=NEXUS` files, `-BOOTSTRAP` label, PIR input and the refusal of PHYLIP; `Seqeron.Mcp.ProgramReachability.Tests`: `ClustalWProgram.Execute` registered as an alias of `clustalw_command`.

## Audit R14-10c / R15-7 (B09 WP106, F397 / F398): Bio.AlignIO writers, SeqFeature, Bio.Nexus reader, Stockholm operations

Tests (`Seqeron.Genomics.Tests/Unit/Alignment`, against Biopython 1.88; the rows are the gzipped JSON lines of `TestData/Alignment`, each generator run twice and compared):
`AlignIo_Oracle_Tests` - `AlignIo_Write_EqualsBiopythonAlignIO_OnTheOracleRows` (`alignio_writer_oracle.jsonl.gz`, 4 520 rows `{id, format, alignments, result, count}`; text or exception type + message equal; >= 300 text rows for each of `fasta`, `fasta-2line`, `clustal`, `phylip`, `phylip-sequential`, `phylip-relaxed`, `stockholm`, `nexus`, `maf`, `mauve`, `tab`, `pir`, 6 rows for each refusal kind), `AlignIo_Format_EmptySpecificationIsStr_AndMatchesWrite`.
`SeqFeature_Oracle_Tests` - `SeqFeature_AndSeqRecord_Features_EqualBiopython_OnTheOracleRows` (`seqfeature_oracle.jsonl.gz`, 1 406 rows: `location` 336, `feature` 335, `slice` 354, `add` 381; the exception type and message of the reference are asserted).
`BioNexus_Oracle_Tests` - `BioNexus_EqualsBiopythonNexus_OnTheOracleTexts` (`nexus_reader_oracle.jsonl.gz`, 489 texts: 330 parsed, 159 refused with Biopython's message; every attribute of the object).
`StockholmOperations_Oracle_Tests` - `Stockholm_ReaderAndWriter_EqualBiopython_WithOperations` (`stockholm_operations_oracle.jsonl.gz`, 430 texts: 330 parsed + 100 refused, the writer variants of every parsed row), `Stockholm_Operations_AreMatchDeletionInsertion_PerColumn`.
`LegacyAlignToolsTests` (`Seqeron.Mcp.Alignment.Tests`, 4 new): `MultipleSeqAlignment_Format_EqualsBiopythonAlignIO`, `MultipleSeqAlignment_Features_AreKeptBySlicing_AsBiopython`, `ParseAlignmentText_Stockholm_GivesOperationsAsBiopython`, `ParseAlignmentText_Nexus_ReadsSetsAndTrees_AsBioNexus`; `ToolRegistrationContractTests` lists `parse_alignment_text`. `SequenceAligner_ResourceLimits_Tests` (TCoffee.Tests): the NEXUS huge-`ntax` row asserts `NexusException` "Not enough taxa in matrix." (the former `FormatException` of the data-block reader is replaced by the exact Biopython outcome).

## Audit R15-8 (B09 WP107, F399): minimap2 index file, mapping from an index, `[M::...]` log

Tests (`Seqeron.Genomics.Tests/Unit/Alignment/Minimap2Index_Tests`, against minimap2 2.26-r1175; the rows are `TestData/Alignment/minimap2_index_oracle.jsonl.gz`, every command line was run twice by `scripts/alignment/generate_minimap2_index_oracle.py` and the results compared):
`IndexDump_BytesOfEveryIndexFile_EqualMinimap2` (330 rows `idx_dump`: size + SHA-256 of every `.mmi` written by `-d`, the bytes themselves where small; presets, `-k` / `-w` / `-H`, `--bucket-bits`, `-I` parts, `--idx-no-seq`), `IndexLoad_ReadingAndMapping_EqualMinimap2` (330 rows `idx_load`: the input index is rebuilt by the port and must have the SHA-256 of the program's altered file - truncated, junk appended, two indexes joined - then the standard output, the normalised log, the exit status and the output files are compared; where recorded, the mapping from the index equals the mapping from the FASTA), `LogLines_NormalisedStandardError_EqualMinimap2` (330 rows `log_lines`: the whole `[M::...]` log with `Minimap2Log.Normalize`, the standard output and the exit status).
Pieces of the port: `Oracle_RecordsIndexFilesOfSeveralParts` (more than 20 `-I` rows), `Dump_Header_HasMagicAndFiveWords`, `Dump_BucketBitsAboveTwiceK_AreClamped`, `Dump_TwiceTheSameCommand_GivesTheSameBytes`, `Load_TruncatedIndex_DoesNotThrowAndReportsNoMapping` (9 cut points), `Load_IndexEqualsFasta_SameMapping`, `Load_IndexWithoutSequences_RefusesBaseLevelAlignment`, `Normalize_ReplacesStampsFooterAndEmptyIndexOccurrenceLimit`, `Normalize_KeepsOccurrenceLimitOfIndexWithMinimizers`, `Normalize_NullLog_Throws`, `IdxHash_PutGet_FindsEveryKeyAfterRehashes` (5 000 random keys through the kick-out rehash), `IdxHash_KeysEqualAboveBitZero_ShareASlot`, `IdxHash_EmptyTable_GetsNothing`, `IndexPart_LoadBadMagicOrShortHeader_ReturnsNull`, `IndexPart_DumpThenLoad_RoundTripsBytesTargetsAndNames`, `IndexPart_TrailingJunkAfterPart_IsLeftForTheNextPart`.
MCP (`Seqeron.Mcp.Alignment.Tests`, `Minimap2MapToolTests`, 4 new): `IndexDump_IsReturnedBase64_AndMappingFromItEqualsMappingFromTheFasta`, `IndexWithoutSequences_RefusesBaseLevelAlignment`, `ReferenceIndex_NotBase64_Throws`, `NormalisedLog_HasNoTimes`. The earlier minimap2 test classes (2 700 + 2 100 + 2 401 + the seed / chain / preset oracles) are unchanged and stay green with the log at the default verbosity.

## Audit R14-16b (B09 WP108, F400): exact speed-ups of the ProbCons / T-Coffee pair HMM

`SequenceAligner_ProbaVector_Tests` (3): `ForwardAndBackward_AreBitIdenticalToTheCellByCellRecursion_OnRandomInputs` (220 random emission sets, a verbatim copy of the former recursion as the reference, `endMatch` both ways), `LogAdd_AndPlusEquals_AreBitIdenticalToTheProgramsBranches_OnTheBordersOfLookup` (60 000 values around the four polynomial segments and the threshold 7.5), `EmptySequence_IsRefused`. The 407 command lines of `probcons_oracle` and every other T-Coffee oracle are unchanged and equal (`Seqeron.Genomics.TCoffee.Tests` 976 / 976). `SequenceAligner_Cancellation_Tests.CancelledWhileRunning_TCoffeeProbaPair_StopsPromptly` names `TcPairHmm.Forward` as the polling method (the recursion moved there); its assertion is unchanged.

## Audit R15-7a items 1, 2, 5, 6, 8 (B09 WP108, F401): Bio.Nexus helpers, helper-named commands, code points, non-terminating cases, Stockholm accession

`AlignIo_Extras_Oracle_Tests` (1 test, 4 620 rows of `alignio_extras_oracle.jsonl.gz`: 330 Stockholm alignments with a non-string `accession` annotation - the exact `AttributeError` text of `text.replace` - and, for each of the 12 text formats, at least 330 file texts plus 33 refusals with identifiers, names, descriptions and sequences outside the BMP: file text, count, exception type and message). `NexusHelpers_Oracle_Tests` (12 tests, 4 398 rows of `nexus_helpers_oracle.jsonl.gz`): `Constant` / `CStatus` / `WeightedStepMatrix` / `CropMatrix` / `Bootstrap` (`random.seed(n)`, 330 seeds incl. negative and above 64 bits) / `ExportPhylip` / `ExportFasta` (each 330 texts with deleted taxa, excluded sites, `gapmode`, cropped and empty matrices, unknown taxa, out-of-range sites; result or exception type + message), `StepMatrix` by itself (330), `Combine` (330: the RuntimeError of the renamed dictionary or the combined object with its eight `write_nexus_data` variants), `DictionaryRenamedWhileIterated_EqualsCPython313` (330 key sets), `CommandNamedLikeAnInternalHelper_IsHandledAsBiopythonDoes` (768 texts, 64 command names), `TextsForWhichTheReferenceDoesNotTerminate...` (330 texts, three runs of the reference hit the 0.6 s / 3 GiB limit, the repaired text returns). Biopython 1.88, Python 3.13, each generator run twice and byte-identical.

## Audit R15-7a items 3 and 4 (B09 WP108, F402): Position / Location `fromstring`, `extract`, big-integer positions

`SeqFeatureText_Oracle_Tests` (4 tests, 1 360 rows of `seqfeature_text_oracle.jsonl.gz`, 340 per operation): `PositionFromString_EqualsBiopython` (`Position.fromstring(text, offset)`: repr, str, int; unknown / uncertain / before / after / within / one-of, bad offsets, 4300-digit limit), `LocationFromString_EqualsBiopython` (`Location.fromstring(text, length, circular, stranded)`: repr, str, len, start, end, strand, ref, part count, the BiopythonParserWarnings, `LocationParserError` / `ValueError` / `AssertionError` with message), `LocationOperations_WithBigIntegers_EqualBiopython` (strand / ref_db assignment, `int(start)`, `int(end)`, `_shift`, `_flip`, `in`, `list`; positions up to 10**100), `Extract_EqualsBiopython` (`SimpleLocation` / `CompoundLocation` / `SeqFeature.extract`, parents `str` / `Seq` / `MutableSeq`, references, mixed strands, feature without location). Biopython 1.88, each generator run twice and byte-identical. `SeqFeature_Oracle_Tests` (WP106, 1 280 rows) unchanged and green after `Position` became `BigInteger`.

## Audit R15-7a item 7, part 1 (B09 WP108, F403): SeqIO quality writers (fastq, fastq-sanger, fastq-solexa, fastq-illumina, qual, phd)

`SeqIoQuality_Oracle_Tests` (2 tests, 2 706 rows of `seqio_quality_oracle.jsonl.gz`): `AlignIo_Write_QualityFormats_EqualBiopython` (2 376 `AlignIO.write` calls, at least 330 per format: written text, record count, `BiopythonWarning` list, or exception type and message; scores are integers, floats, big integers, booleans, `None`), `AlignIo_Write_Qual_WithAScoreWiderThanTheLine_DoesNotTerminateInTheReference` (330 `qual` cases whose first score is wider than the 60-column line: Biopython does not terminate, the oracle records the bounded-resource form and the repaired control). `AlignIo_Format_EmptySpecificationIsStr_AndMatchesWrite` locks `fastq` without quality annotation -> `ValueError` and `genbank` -> `NotSupportedException`.

## Audit R15-7a item 7, part 2 (B09 WP108b, F404): INSDC writers (embl, gb, genbank, imgt) and the undefined-length sequence

`SeqIoInsdc_Oracle_Tests` (2 tests, 2 409 rows of `seqio_insdc_oracle.jsonl.gz`): `AlignIo_Write_InsdcFormats_EqualBiopython` (1 584 `AlignIO.write` calls, 330 text rows plus error rows per format: written text, record count, `BiopythonWarning` list, or exception type and message; locations of every kind, qualifiers, references with the Reference / date JSON convention, comments, DBLINK, CONTIG, long locus names), `AlignIo_Write_UndefinedSequence_OtherWriters_EqualBiopython` (825 rows: 15 other formats with an undefined-length sequence -> `UndefinedSequenceError` or the earlier failure Biopython raises first). `LegacyAlignToolsTests`: `multiple_seq_alignment` `format` with an INSDC format returns the text and the warnings; `parse_alignment_text` records feed `multiple_seq_alignment`. `AlignIo_Format_EmptySpecificationIsStr_AndMatchesWrite` locks `genbank` without molecule_type -> `ValueError`.

## Audit R15-8a (B09 WP108b, F405): the debug lines of minimap2 on stderr (`--print-seeds`, `--print-chains`, `--print-aln-seq`, `--print-qname`, `--no-kalloc`, `--cap-kalloc`)

`Minimap2Debug_Tests` (7 tests, `minimap2_debug_oracle.jsonl.gz` 1 980 rows + `minimap2_kalloc_stress_oracle.jsonl.gz` 8 rows): `PrintSeeds_Lines_EqualMinimap2`, `PrintChains_Lines_EqualMinimap2`, `PrintAlnSeq_Lines_EqualMinimap2`, `PrintQname_Lines_EqualMinimap2`, `NoKalloc_Lines_EqualMinimap2`, `CapKalloc_Lines_EqualMinimap2` (330 command lines each, `-t 1`) and `KallocMultiCore_Lines_EqualMinimap2` (8 command lines whose mini-batches need up to five 8 MiB allocator cores, with the `--cap-kalloc` reset). Each row: `Minimap2Program.Run(args, files)` against the installed minimap2 2.26 - stdout, exit status and the whole stderr (`QR`, `RS`, `SD`, `CN`, the `===> q=` blocks, `QM`, the reset warning, `QT`) after `Minimap2Log.Normalize`; every command line was run twice by the generator and the two results were byte-identical. The same oracle found two defects of the port (the `rl:i:` tag after the `--split-prefix` merge; the order of the `-N 0` warning against a later option error), both fixed and locked by these rows.

## Audit R15-6a / R15-8b / R15-7b (B09 WP108c, F406 - F408): the UPGMA tree oracle, the speed of the ksw2 kernels, undefined sequences in `SeqRecord` / `SeqFeature`

`SequenceAligner_ClustalWTreeCommands_Tests` (F406, `clustalw_upgma_tree_oracle.jsonl.gz`, 1 800 rows from the user's `-O0` run, see the Evidence file): `UpgmaGroup_ReproducesTheO0BuildOfTheProgram_ByteForByte` (six groups x 300: stdout, stderr, exit status, 2 750 files), `UpgmaOracle_ExercisesTheFeatures_ItClaims`, `UpgmaOracle_RowsWithAnExitStatusAbove128_AreRefusalsNotCrashes`. `Minimap2Debug_Tests.GapFillStress_Lines_EqualMinimap2` (F407, `minimap2_gapfill_stress_oracle.jsonl.gz`, 2 command lines `-x asm5 -c`: stdout, exit status, normalised stderr; Debug 40 s, they took 10 min before the `Vector128` kernels); the kernels themselves are locked by the existing Minimap2 / Ksw2 oracles (226 tests, `Minimap2|Ksw2` 50 s instead of 4 min 9 s). `SeqRecordUndefined_Oracle_Tests` (F408, `seqrecord_undefined_oracle.jsonl.gz`, 1 366 rows of Biopython 1.88): `Slice_OfDefinedUndefinedAndPartiallyDefinedRecords_EqualsBiopython` (400 ok rows: `record[start:stop:step]` of defined, undefined and partially defined sequences with features, letter annotations and `record[i]` probes), `Add_OfDefinedUndefinedAndPartiallyDefinedRecords_EqualsBiopython` (400 ok rows: record + record, record + str, record + Seq, str + record, Seq + record), `Extract_OfDefinedUndefinedAndPartiallyDefinedParents_EqualsBiopython` (400 ok rows of `SeqFeature.extract`), `Oracle_CoversTheThreeStorageClasses_InSlicesAndSums`. Per row the sequence is compared as `{len, repr, str or UndefinedSequenceError, defined, defined_ranges, storage class, the segment dict in insertion order, reverse_complement}`.


F409 - F415 (WP109): seven new oracle files in `Seqeron.Genomics.Emboss.SequenceFormats.Tests/TestData/Alignment/` (`emboss_prog_{aligncopy,aligncopypair,extractalign,infoalign,cons,consambig,tranalign}_oracle.jsonl.gz`, 300 rows each, run by the existing data-driven `EmbossPrograms_Oracle_Tests`: stdout, stderr, exit status, written files byte for byte; rows with exit status < 0 must be refused with `InvalidOperationException`); `AlignmentProgramToolsTests` in `Seqeron.Mcp.EmbossPairwiseAlignment.Tests` (10), `Seqeron.Mcp.EmbossSequenceFormats.Tests` (2) and `Seqeron.Mcp.EmbossMotifs.Tests` (2); the registration lists of the three `ToolRegistrationContractTests`. `AlignmentConsensusFuzzTests`: the expected length follows the documented dropped-characters behaviour of the EMBOSS reader (as F221); no oracle edited.

## Audit R15-6b / R15-9b (B09 WP110, F416 - F417b): the progress text of the ClustalW alignment commands and EMBOSS `emma`

`SequenceAligner_ClustalWAlignRun_Tests` (F416, `clustalw_align_run_oracle.jsonl.gz`, 2 700 rows = 9 groups x 300: `align`, `newtree`, `usetree`, `quick`, `iteration`, `gaps`, `profile`, `sequences`, `proftype`; one test per group): `ClustalWProgram.Execute` equals the installed `clustalw` 2.1 byte for byte in stdout, stderr, exit status and every written file (progress text, `Alignment Score`, "file created" lines, tree-read errors, profile messages, gap characters of the input, profile files of different type). `ClustalWProgram_MatrixFileNotFound_Tests` (11 cases recorded from the real program: `ERROR: Cannot find matrix file [NAME]` for every command and every matrix option; the strict parser refuses with the same message). `EmbossEmma_Oracle_Tests` (F417, `Seqeron.Genomics.Emboss.ProgressiveAlignment.Tests`, `emboss_prog_emma_oracle.jsonl.gz`, 330 rows: rc 0 / 1 / -11 = 253 / 75 / 2; protein and nucleotide sets, fast pairwise, `-onlydend`, `-dendreuse`, a PATH without `clustalw`, one-sequence sets, unreadable MSF): stdout (the whole `clustalw` transcript), stderr, exit status and every written file byte for byte; rows with exit status < 0 must be refused with `InvalidOperationException`; 330 / 330. `EmbossEmma_Unit_Tests` (8 cases: `ajSysArglistBuildC` splitting, temporary names from the process id, absent `clustalw`, one sequence, `-dendreuse` without `-dendfile`). `EmmaToolTests` (F417b, `Seqeron.Mcp.MultipleAlignment.Tests`, 9 tests generated by `scripts/docs/gen_emboss_wp110_tool_tests.py`: alignment, dendrogram, standard output and messages equal the installed `emma` for the command line of the tool). Shared code: `EmbossSeqoutStream.WriteSet` ends with the flush of `ajSeqoutWriteSet` (the DAS footer is written twice, as the real program does; the 54 sequence-output tests and the `nthseqset`, `tranalign`, `wordfinder`, `infoalign` oracles stay green); `EmbossAcdArgs.FloatClamped` is the single clamp implementation.

## Audit R15-9a / R15-9c and the WP110 leftovers (B09 WP110b, F418 - F424): `-aformat debug`, doc-sync check, matrix-file messages, `Run` stdout, `EMBOSS_CLUSTALW`, UPGMA `-ALIGN` package

`SequenceAligner_EmbossAlignDebug_Tests` (F418, `emboss_aformat_debug_oracle.jsonl.gz`, 240 rows per program, 200 checked): `needle`, `water`, `stretcher`, `matcher`, `supermatcher`, `needleall`, `wordfinder` with `-aformat debug` equal the installed EMBOSS 6.6.0 programs in stdout, stderr, exit status and files (one test per program). `scripts/docs/test_sync_mcp_tool_docs.py` (F419, 7 cases) and `ToolDocsContractTestsBase` (orphan-document check, 12 servers). `SequenceAligner_ClustalWMatrixFiles_Tests` (F420, `clustalw_matrix_files_oracle.jsonl.gz`, 900 rows = `warn` / `error` / `series` x 300): `MatrixFile_ReproducesTheProcess_ByteForByte` (3 cases), `Oracle_HoldsEveryKindOfMessage`, `Run_RefusedMatrixFile_IsAnArgumentError_AndWarningsAreMessages`. `SequenceAligner_ClustalWAlignRun_Tests.Run_ReturnsTheStandardOutputOfTheAlignmentCommands` and `Run_AlignmentCommand_StdoutHasTheProgressText` (F421); `ClustalWCommandToolTests.Align_ReturnsTheStandardOutputOfTheProgram` and `MatrixFiles_WarningsAreMessages_AndErrorsAreToolErrors` (F422). `EmbossEmma_Oracle_Tests.Emma_WithTheVariableEmbossClustalw_EqualsTheInstalledProgram` (F423, `emboss_prog_emma_clustalw_env_oracle.jsonl.gz`, 240 rows). F424: no test (package AWAITING USER; `handoff/A2-14f-clustalw-upgma-tree/selftest.py` is its network-free self-test).

## Audit R15-10 (B09 WP110c, F425 - F429): EMBOSS `palindrome`, `einverted`, `dottup`, `dotpath`, `polydot`

`EmbossPrograms_Oracle_Tests` (data-driven, `Seqeron.Genomics.Emboss.SequenceFormats.Tests`): rows `palindrome` (F425, `emboss_prog_palindrome_oracle.jsonl.gz`, 360 rows: rc 0 / 1 = 279 / 81), `einverted` (F426, 360 rows: rc 0 / 1 / -6 / -8 / -11 = 247 / 88 / 12 / 11 / 2), `dottup` (F427, 340 rows: rc 0 / 1 = 195 / 145), `dotpath` (F428, 340 rows: rc 0 / 1 / -11 = 198 / 122 / 20), `polydot` (F429, 340 rows: rc 0 / 1 = 200 / 140): stdout, stderr, exit status and every written file (reports, the `-graph data` files `dottup1.dat` / `dotpath1.dat` / `polydot1.dat`, the `-dumpfeat` feature files, `-outseq`) byte for byte; rows with exit status < 0 must be refused with `InvalidOperationException`, any other exception is a failure. `GenomicAnalyzer_EmbossPalindrome_AllOptions_Tests` (`Seqeron.Genomics.Emboss.Repeats.Tests`, `palindrome_acgt_oracle.jsonl.gz`, 360 rows): `FindInvertedRepeats_EqualsEmbossPalindrome_AllOptionsOnAcgt` (every stem equal for every combination of `-minpallen -maxpallen -gaplimit -nummismatches` with `-overlap` and ranges), `FindInvertedRepeats_DiffersFromEmbossPalindrome_WithNoOverlapAndWithAmbiguityCodes`, `FindPalindromes_PerCentreLongest_EqualsEmbossPalindrome_*` (parity statement of `GenomicAnalyzer.FindPalindromes`, see B09 F425). `RepeatProgramToolsTests` (`Seqeron.Mcp.EmbossRepeats.Tests`, 14 tests generated by `scripts/docs/gen_emboss_wp110c_tool_tests.py`: the expected text and files of each of the 12 command lines are what the installed program writes) and the registration list of `ToolRegistrationContractTests`. `Seqeron.Mcp.ProgramReachability.Tests` (7): the five programs are reachable from the tools. Shared code locked by the other 108 programs of the same oracle test (499 / 499): positional parameters of `acdArgsParse`, `EmbossSeqall.GetSeqBegin` / `GetSeqEnd`, `EmbossGraphDraw`, `EmbossGraphArgs.OpenDraw`, `EmbossFeatoutArgs.Open`; the word-match minimisation moved to `EmbossWordMatchMin` stays green in `Seqeron.Genomics.Emboss.PairwiseAlignment.Tests` (1 244 / 1 244, the `megamerger` and `diffseq` oracles).

## Audit R15-9d / R15-6c (B09 WP110d, F430 - F434): `-aformat debug` of `wordmatch`, `seqmatchall`, `merger`; the DNA-matrix defect of ClustalW; the `.embossrc` form of `EMBOSS_CLUSTALW`

`EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`): rows `wordmatch` (F430, `emboss_prog_wordmatch_oracle.jsonl.gz`, 460 rows: 277 with `-aformat debug`; rc 0 / 1 / -11 = 430 / 9 / 21), `seqmatchall` (F431, 460 rows, 275 `-aformat debug`), `merger` (F432, 620 rows, 537 `-aformat debug`, 320 with an overlap / unaligned head and tail): stdout, stderr, exit status and every written file, each row run twice by the generator (clock fixed, valgrind on every row; rows with invalid memory access are stored with status -11 and refused by the port with `InvalidOperationException`). `SequenceAligner_ClustalWMatrixFiles_Tests` (`Seqeron.Genomics.ClustalW.Tests`): group `crossed` (F433, 300 rows of `clustalw_matrix_files_oracle.jsonl.gz`: rc 0 / 1 = 267 / 33; 129 with `Delayed`, 57 with a negative `Alignment Score`) and the guard `Crossed_Oracle_HoldsTheDefectOfTheCommandLine` (at least 200 protein runs with a DNA-matrix option and rc 0, at least 30 with `Delayed` and a negative score). `EmbossEmma_Oracle_Tests.Emma_WithTheCommandInTheConfigurationFiles_EqualsTheInstalledProgram` (`Seqeron.Genomics.Emboss.ProgressiveAlignment.Tests`, F434, `emboss_prog_emma_clustalw_rc_oracle.jsonl.gz`, 240 rows: rc 0 / 1 / refused = 123 / 116 / 1; the work directory is masked as `<WORK>`). MCP: `EmbossProgramToolsTests` (`Wordmatch_WithAlignFormatDebug_ReturnsTheTrace`, `SeqMatchAll_WithAlignFormat_ReturnsTheTextOfTheProgram`), `MergerTests.Merger_WithAlignFormat_ReturnsTheTextOfTheProgram`. Not covered (R15-9e, R15-6e): non-FASTA inputs of the `wordmatch` runner, the `merger` `start1 > start2 > 0` case, the typed `multiple_align_clustalw` tool.

## Audit R15-9e / R15-6e / R15-6d (B09 WP110e, F435 - F437): `wordmatch` input formats; the DNA-matrix defect in the typed ClustalW tool; `-ALIGN -CLUSTERING=UPGMA` as a process

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), row `wordmatch.formats` (F435, `emboss_prog_wordmatch.formats_oracle.jsonl.gz`, 420 rows: rc 0 / 1 / -11 = 311 / 70 / 39, 65 input format names, 407 with `-aformat`; the resource name `emboss_prog_<program>[.<set>]_oracle.jsonl.gz`, program = text before the first '.', row threshold 300 for a set): stdout, stderr, status and every written file, each row twice (valgrind, clock fixed). Locks: `-asequence` / `-bsequence` in every input format of `seqret`; the type of `-bsequence` from the set type; the feature file names (`ajStrFmtWord` of the raw name) and the overlay of two feature outputs with one file name; the reader messages of member k > 0 before its search; the run-wide `seqToken`; the Entryname naming of nameless rows in the external alignment (mega, clustal, nexusnon). The older 460 rows still equal.
- `EmbossMerger_WalkStarts_Tests` (`Seqeron.Genomics.Emboss.PairwiseAlignment.Tests`): 6 000 random pairs, `min(StartA, StartB) == 0` and no warning: the `merger` case `start1 > start2 > 0` is unreachable (proof in B09 F435; probe `scripts/alignment/probe_merger_starts.py` with `merger_starts_shim.c`: 31 694 reports of the installed program, 0 cases).
- `SequenceAligner_ClustalWMatrixFiles_Tests` (`typed`, 300 rows) and `ClustalWProteinDnaMatrixTests` (`Seqeron.Mcp.MultipleAlignment.Tests`: 390 compared rows and 58 refusal rows equal through the typed tool `multiple_align_clustalw`; two tests): a protein run with `dnaMatrixFileName` / `pwDnaMatrixFileName` takes the all-zero protein user matrix through the same helpers of `ClustalWCommandLine` as the command line.
- `SequenceAligner_ClustalWAlignRun_Tests.UpgmaAlignmentCommand_ReproducesTheO0BuildOfTheProgram_ByteForByte` (7 groups x 300 rows of `clustalw_upgma_align_oracle.jsonl.gz`, the user's `-O0` run; stdout, stderr, status, files) and `UpgmaAlignOracle_RowsWithAnExitStatusAbove128_AreRefusalsNotCrashes` (53 refusals with status 255, 1 860 with 0).
- Not covered (R15-9f): the shared `ajSeqSetNameMulti` count of readers and alignment writer (no row of the 880 wordmatch rows distinguishes it).

## Audit R15-9f (B09 WP111, F438): the name counts of the readers and of the alignment writers

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), rows `wordmatch.names` (300 rows), `seqmatchall.names` (300), `merger.names` (340), `wordfinder.names` (360): inputs whose headers are cut to `>`, one-sequence files read as `raw::`, a sequence-style `-aformat` (fasta, a2m, msf, clustal, phylip, nexus, mega, selex, treecon ...), valgrind on every row; stdout, stderr, exit status and every written file equal the installed EMBOSS 6.6.0 program. The set formats number nameless rows from the count of the readers (`ajSeqSetNameMulti`), the fasta and a2m formats from their own count (`ajSeqoutSetNameDefaultS`); `wordmatch` reads its stream lazily between the alignments it writes.

## Audit R15-11a (B09 WP111, F439): `prophecy`, `profit`, `prophet`

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), rows `prophecy` (320), `profit` (320), `prophet` (320): stdout, stderr, status and every output file equal to the installed EMBOSS 6.6.0; rows with status -11 (invalid memory access of the original) are refused with `InvalidOperationException`.
- `EmbossProfilePrograms_Tests` (`Seqeron.Genomics.Emboss.PairwiseAlignment.Tests`): six hand-checkable cases (profile of a small alignment, profit score, prophet alignment, refusals).
- `ProfileProgramToolsTests` (`Seqeron.Mcp.EmbossPairwiseAlignment.Tests`): the tools `prophecy`, `profit`, `prophet`; dates masked.
- Not covered: the 157 data-directory files other than `Epprofile` / `ENUC.4.2` as `-datafile` (refused with `NotSupportedException`).

## Audit R15-11b (B09 WP111, F440): `prettyplot`

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), rows `prettyplot` (800): stdout, stderr, status and every `prettyplot<N>.dat` file equal to the installed EMBOSS 6.6.0; rows with status -8 / -11 (the original divides by zero or reads invalid memory) are refused with `InvalidOperationException`.
- `EmbossPrettyplot_Tests` (`Seqeron.Genomics.Emboss.PairwiseAlignment.Tests`): nine hand-checkable cases (data files per page, title and window, consensus colours, consensus row, boxes, null-device fill warning, bad values, refusals).
- `ProfileProgramToolsTests` (`Seqeron.Mcp.EmbossPairwiseAlignment.Tests`): the tool `prettyplot` (3 runs, 2 refusals); dates and `##Subtitle` masked.
- Not covered: the plplot devices (`-graph ps|png|svg|...`, R15-12) and the data-directory files other than `Epprofile` / `ENUC.4.2` as `-matrixfile` (refused with `NotSupportedException`).

## Audit R15-12 (B09 WP112, F441 - F444): `sixpack`, `showseq`, `vectorstrip`, `tfscan`

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), rows `sixpack` (400), `showseq` (420), `vectorstrip` (420), `tfscan` (420): stdout, stderr, status and every written file equal to the installed EMBOSS 6.6.0; rows with status -11 / -25 (invalid memory access, a signal or the file size limit of the original) are refused with `InvalidOperationException`.
- `EmbossSixpack_Tests` (`Seqeron.Genomics.Emboss.OpenReadingFrames.Tests`): seven hand-checkable cases on `ATGAAATAGCCC` (the six frame lines, the ORF counts and sequences, the first / last ORF rules, reverse, refusals).
- `EmbossShowseqVectorstripTfscan_Tests` (`Seqeron.Genomics.Emboss.Motifs.Tests`): ten hand-checkable cases (tfscan sites with accessions by position, mismatch and minimum length, the refused custom file; vectorstrip with both ends, `-allsequences`, no usable vector; showseq frame translation, own-enzyme restriction line, the equivalences and the methylation sites of the installation).
- `DisplayProgramToolsTests` (`Seqeron.Mcp.EmbossOpenReadingFrames.Tests`, `Seqeron.Mcp.EmbossMotifs.Tests`): the tools `sixpack`, `showseq`, `vectorstrip`, `tfscan` against the installed program (dates masked); `ToolRegistrationContractTests` lists the four names; `ReachabilityTests` records the four new `EmbossProgramBase` helpers as plumbing.
- Not covered: the plplot devices (R15-12c), `makenucseq -codonfile` formats, the `-feature` option of four programs, the `seqxref` readers (rows R15-12c ... R15-12f; the 19 readable data-directory files as `showseq -mfile`: done in WP112b).

## Audit R15-11c / R15-12g (B09 WP112b, F445 - F449): the data-directory files as matrices, `showseq -mfile`

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), the ten sets `prettyplot.datafiles`, `plotcon.datafiles`, `cons.datafiles`, `infoalign.datafiles`, `merger.datafiles`, `wordfinder.datafiles`, `prophecy.datafiles`, `profit.datafiles`, `prophet.datafiles`, `showseq.mfile` (320 rows each; 3 200 rows): the nine data-directory files `Ehth.dat`, `Ehth87.dat`, `Esig.euk`, `Esig.pro`, `Matrices.proteinstructure`, `SSSUB`, `tp400_dna`, `tp400_prot`, `tp400_trans` as the matrix of the seven matrix-reading programs and as the (missing) profile of `profit` / `prophet`; the 13 reproducible data-directory files as `-mfile` of `showseq -methylation`; stdout, stderr, status and every written file equal to the installed EMBOSS 6.6.0; rows with status -8 / -11 (`Matrices.proteinstructure` has no row: the lookup of a residue reads past the array; signals of the original) are refused with `InvalidOperationException`.
- `EmbossDataMatrixFiles_Tests` (`Seqeron.Genomics.Emboss.PairwiseAlignment.Tests`): eight hand-checkable cases (SSSUB as integer and real matrix, `Esig.euk` labels `S1as` and row placement, `Ehth` / `Esig` files, the one-column `tp400` files, `Matrices.proteinstructure` and its refused lookup, `prettyplot` refused on it, `cons -datafile SSSUB` against the installed `cons`).
- `EmbossShowseqVectorstripTfscan_Tests` (`Seqeron.Genomics.Emboss.Motifs.Tests`): three further cases (the silent data files equal an empty methylation file, the three illegal-pattern files stop with the warning of their character, the six files that quote lines of the file name the owner decision O-14).
- Not covered: the six `showseq -mfile` files whose warnings quote a line of the file (`Eembl.ior`, `Efeatures.gff2protein`, `Efeatures.refseqp`, `Efreqs.dat`, `Emwfilter.dat`, `Etags.gff3`: O-14), the 77 files that no matrix reader accepts (O-13).

## Audit R15-12d / R15-12e (B09 WP112d, F451 - F453): `makenucseq -codonfile` formats, the `-feature` option of `skipseq`, `maskambignuc`, `maskambigprot`, `splitter`

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), the five sets `makenucseq.codonformats` (480 rows), `skipseq.features` (400), `maskambignuc.features` (360), `maskambigprot.features` (360), `splitter.features` (440) = 2 040 rows: every codon usage format of `ajCodRead` (emboss, cut, gcg, cherry, transterm, cutg, cutgaa, spsum, codehop, staden, numstaden) with damaged files, wrong and missing format names and the data-directory names; the feature output (`-offormat`, `-ofname`, `-ofdirectory`, `-ufo`, features inside the sequence file, set formats, directories as output names, unknown formats) of the four programs on nucleotide and protein entries with features, with `-sbegin1` / `-send1` ranges and `-ufo1` / `-fformat1` / `-fopenfile1` input; stdout, stderr, status and every written file compared, rows with status -11 refused.
- `EmbossCodonUsageFormats_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`, 31): the eleven formats on tables in which only the codon CAG occurs; formats found by trying; the file in another format; format names not in the table; the `gcg::file` directory stop.
- `EmbossSequenceFeatureOutput_Tests` (7): `skipseq -skip 1 -feature` and its feature file; `-offormat embl` names the file `q.embl`; no file without `-feature`; the unknown format `zzz`; `-outseq sub/` (`error:21 'Is a directory'`); `splitter` pieces with unsigned positions; `maskambignuc -osformat embl` keeps the FT lines in the sequence file (the texts are those of the installed programs, the GFF date is masked).
- `EmbossProgramToolsTests` / `EmbossSequenceProgramToolsTests` / `EmbossProgramTools2Tests` (`Seqeron.Mcp.EmbossSequenceFormats.Tests`, 6 new cases): the tools `skipseq`, `splitter`, `maskambignuc`, `maskambigprot` with `feature: true` (feature file in `Files`, `featureFormat` gff2, embl features in the text), `makenucseq` with `codonFormat` (gcg) and the refusal of a file in another format; `ToolDocuments_MatchTheToolMetadataOfTheCode` with the five regenerated tool documents.
- Not covered (rows in the worklist): one feature output for `seqret` / `union` / the programs (R15-12i), the `-feature` option of `nthseqset` and the three unported programs that have it (R15-12j).

## Audit R15-12f / R15-12i (B09 WP112f, F454, F455): `seqxref` on every sequence reader, `seqret` / `union` on the shared sequence output

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), the five sets `seqxref.genbank` (420 rows), `seqxref.embl` (360), `seqxref.swiss` (420), `seqxref.gff` (360), `seqxref.other` (480) = 2 040 rows (with the 300 rows of WP62: 2 340): GenBank / RefSeq / GenPept / DDBJ entries with `/db_xref` in many spellings, EMBL and Swiss-Prot entries (DR, OX, OH, RX, the DE fields EC / Allergen / CD_antigen, `Includes:` / `Contains:`), GFF2 / GFF3 with `Dbxref`, the same entries in every other format, ranges, feature input (`-ufo1`, `-fformat1`, `-fopenfile1`), damaged files, the output names (`-outfile`, `-odirectory`, missing directory, directory); stdout, stderr, status and every written file compared; 47 + 11 + 7 rows with status -11 and 10 rows that do not end in the reference are refused with `InvalidOperationException`.
- `EmbossSeqxrefReaders_Tests` (10): GenBank, EMBL and Swiss-Prot entries with their cross-references (counted with duplicates, written sorted and once), the feature `X /pseudo` with an empty location token that is dropped, GFF and FASTA with none, `-outfile` with `-odirectory sub`, `-outfile stdout -odirectory .` (a file named `stdout`), the three failed opens (missing directory in the name, a directory as name, missing `-odirectory`) with the two messages and the `Died:` line, the refused Swiss case (a sub-name field before any `AltName:`; the installed program segfaults). The texts are those of the installed `seqxref`.
- Existing sets that prove F455 (no new rows): `seqret` (65 formats), `seqout`, `usa`, `seqretsplit`, `seqmerge`, `dbindex`, `drcat`, `EmbossUnionFeature_Oracle_Tests` (1 200 rows), the four `*.features` sets of F452.
- `EmbossProgramTools2Tests` and `ToolDocuments_MatchTheToolMetadataOfTheCode` (`Seqeron.Mcp.EmbossSequenceFormats.Tests`): the tool `seqxref` with the new description and qualifiers text (document regenerated); `Seqeron.Mcp.ProgramReachability.Tests` (7).
- Not covered (rows in the worklist): the `outfile` of the older WP62 programs (R15-12k), the `Unknown qualifier` message of the ports (R15-12l).

## Audit R15-12j / R15-12k (B09 WP112j, F456, F457): `nthseqset -feature`, `seqretsetall`, `sizeseq`, `splitsource`, the output file of the older programs

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), new sets: `nthseqset.features` (359 rows), `seqretsetall` (320), `sizeseq` (320), `splitsource` (520) = 1519 rows (set output without the type check of `ajSeqoutWriteSeq`, the Swiss feature lines of a protein set in embl, `ajStrRemoveGap` with NULs, the first set of a multi-set file, the unsigned positions of `splitsource`); and `wordcount.outfile`, `showorf.outfile`, `prettyseq.outfile`, `listor.outfile`, `yank.outfile`, `seqcount.outfile`, `infoseq.outfile`, `nthseqset.outseq` (320 each), `trimspace.outfile` (347), `nospace.outfile`, `notab.outfile`, `noreturn.outfile` (300 each) = 3 807 rows (`-outfile` / `-outseq` names, `-odirectory` / `-osdirectory`, missing directory (error 2), file in the way (error 20), directory (error 21), `stdout`, `stderr`, `/dev/*`, `yank` append, the input file as the output file, an empty name); stdout, stderr, status and every written file compared; rows with status -11 / -6 / -25 (invalid memory access, signal, no end in the original, the null feature table and the unsigned `splitsource` pieces) are refused with `InvalidOperationException`.
- `EmbossSetOutputPrograms_Tests` (18 cases made from the installed programs: `sizeseq` ascending / descending, `seqretsetall` with the feature file, `nthseqset -feature`, `splitsource` names / features / NUL / the refusals, `wordcount` with the errors 2 / 20 / 21, `-odirectory`, `stderr`, `yank` appending, `nthseqset -osdirectory`).
- `SetOutputProgramToolsTests` and `ToolRegistrationContractTests` / `ToolDocuments_MatchTheToolMetadataOfTheCode` (`Seqeron.Mcp.EmbossSequenceFormats.Tests`, 11 new cases): the tools `seqretsetall`, `sizeseq`, `splitsource` (program-equal cases and the three refusals), the new feature parameters of `nthseqset`, the new descriptions of the twelve programs; `Seqeron.Mcp.ProgramReachability.Tests`.
- Existing sets that prove the shared open of the sequence output file (no new rows): all 99 earlier sets of `EmbossPrograms_Oracle_Tests`, `EmbossSeqret_Oracle_Tests` and the oracle tests of the other `Seqeron.Genomics.Emboss.*` assemblies.
- Not covered (row in the worklist): oracle sets of the names and directories of the other programs that write a sequence output or a report file (R15-12m).

## Audit R15-12l / R15-12m (B09 WP112l, F458, F459): the command-line errors of the ACD library, the output file of 33 more programs

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), new sets: `acdcmd_sequenceformats` (480 rows), `acdcmd_repeats` (252), `acdcmd_orf` (220), `acdcmd_motifs` (240), `acdcmd_pairwise` (240) = 1 432 rows (every ported program of the family >= 3 rows, the set of programs equals `EmbossAnyProgramRunner.ProgramNames(family)`; `Died: Unknown qualifier -x`, ambiguity, `no` prefix, missing value, bad values, `-version`, hidden items, `strtod` `ERANGE`, `-gprompt`); `<program>.outseq` for 21 programs and `<program>.outfile` for 11 programs, 300 rows each (the sets are named in the csproj; the programs are listed in B09.md F459). `Seqeron.Genomics.Emboss.ProgressiveAlignment.Tests`: `Emma_CommandLineErrors_EqualTheInstalledProgram` (`acdcmd_emma`, 240 rows), `Emma_OutseqNames_EqualTheInstalledProgram` (`emma.outseq`, 300 rows). 1672 + 9900 = 11572 rows, rc 0 / 1 / -11 / -6 (refused with `InvalidOperationException`).
- `EmbossProgramCommandLine_Tests` (10 cases made from the installed programs: unknown qualifier, ambiguous abbreviation, `-version`, `-no` prefix, missing value, bad integer / float / boolean / list values, hidden items, status 1 and no file written for a command-line death).
- Changed expectations: `EmbossDrcat_Oracle_Tests.Showdb_UnknownQualifier_EndsLikeTheProgram` (`(1, "Died: Unknown qualifier -name\n")`), `Assert.Throws<ArgumentException>` -> `Assert.Catch<ArgumentException>` for command-line texts in `EmbossSequenceQualifiers_Oracle_Tests`, `EmbossSequenceQualifiers_CommandLine_Tests` (Motifs) and the MCP tests of `EmbossMotifs` / `EmbossPairwiseAlignment` (the library exceptions of the command line are subclasses of `ArgumentException`).
- `Seqeron.Mcp.ProgramReachability.Tests` and the MCP projects of the five servers: unchanged behaviour (`ExitCode != 0` -> `ArgumentException`).
- Not covered (rows in the worklist): `-help`, the prompts, `-squick`, `variable:` errors (R15-12n - R15-12q), a command-line runner for the 29 library-API-only programs (R15-12r), the `-debug` trace (R15-12s, BLOCKED with proof).

## Audit R15-12p / R15-12q (B09 WP112n, F460, F461): `-squick`, the ACD `variable:` references

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), new sets: `acdsquick_sequenceformats` (200 rows), `acdsquick_repeats` (40), `acdsquick_orf` (30), `acdsquick_motifs` (50), `acdsquick_pairwise` (70) and `acdvar_sequenceformats` (200), `acdvar_repeats` (40), `acdvar_orf` (30), `acdvar_motifs` (50), `acdvar_pairwise` (70) = 780 rows (390 per group), and the two `emma` sets of `Seqeron.Genomics.Emboss.ProgressiveAlignment.Tests` (`acdsquick_emma` 30, `acdvar_emma` 30; tests `Emma_MinimalReading_EqualsTheInstalledProgram`, `Emma_VariableReferences_EqualTheInstalledProgram`) = 60 rows: 840 rows, 420 per group over the 73 programs (every program of the family >= 3 rows, the set of programs equals `EmbossAnyProgramRunner.ProgramNames(family)`); `Group_HasAtLeast200Rows` pins >= 200 rows per group. Classes: the flag `-squick` / `-sq` / `-squick1` / `-nosquick` / `-squick=y` on Swiss-Prot, EMBL, GenBank, PIR, FASTA and the other readers (the simple description, the type left open, the feature table type of `polydot`, the MSF `Type:` header); references `$(x)` to unknown / later / own / ambiguous / abbreviated items, in the general qualifiers, in values of every ACD type, several references in a value, text that only looks like a reference.
- `EmbossProgramVariables_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`): the simple description of a Swiss-Prot entry with and without `-squick`, the spellings of the flag, `polydot -squick` feature table of a Swiss-Prot input, the three messages of a failed reference (`Failed to resolve variable`, `not yet defined`, the ambiguity warning with the item list), `$ (x)` as an ordinary value, the refusal of `$(today)` (row R15-12t).
- `Seqeron.Mcp.ProgramReachability.Tests` and the MCP projects of the five servers: unchanged behaviour (`ExitCode != 0` and the refusals -> `ArgumentException`).
- Not covered (rows in the worklist): `-help` (R15-12n, now WP112u) and the prompts (R15-12o, now WP112v; both need the ACD prose: owner decision O-15), the substitution of defined items and the `@(...)` functions (R15-12t, WP112t), the `-debug` trace (R15-12s, BLOCKED with proof), a command-line runner for the 29 library-API-only programs (R15-12r).

## Audit R15-12r / R15-12t (B09 WP112r, F462 - F465): the command-line runner of 13 programs, the ACD substitution of defined items and the `@(...)` functions

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), new sets: `acdcmd_{sequenceformats,featuretools,repeats}` (200 / 150 / 56 rows), `acdsquick_*` (100 / 90 / 28), `acdvar_*` (100 / 90 / 28), `acdfun_*` (110 / 132 / 44) = 1 128 rows over `seqret`, `seqretsplit`, `union`, `descseq`, `entret`, `coderet`, `extractfeat`, `featreport`, `maskfeat`, `showfeat`, `twofeat`, `etandem`, `equicktandem` (>= 5 rows per program and group, every group >= 200 rows: `Wp112rGroup_HasAtLeast200RowsAndFiveOfEveryProgram`).
- `EmbossAcdFunctions_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`): the 17 functions with measured values of the installed program (integer / float patterns, `%f`, `000inf` / `-000nan`, `oneof` with and without spaces, `case`, `cond`, `filename`, `exists`, `value:`), the warning of an invalid expression, the refusal of the integer division by zero, `$(today)` with a fixed clock, the calculated attributes of a sequence item (`$(sequence.begin)` ... with `-sbegin` / `-send`), `$(acdprotein)`.
- `EmbossProgramVariables_Tests`: `Variable_AttributeValueOfTheAcdFile_IsRefused` (row R15-12t2).
- `Seqeron.Mcp.ProgramReachability.Tests` and the MCP projects: unchanged behaviour.
- Not covered (rows in the worklist): `fuzznuc`, `fuzzpro`, `fuzztran` (R15-12r2), `needle`, `needleall`, `water`, `stretcher`, `matcher`, `supermatcher` (R15-12r3), `diffseq`, `distmat`, `dotmatcher`, `est2genome`, `megamerger` (R15-12r4), `preg`, `dreg` (R15-12r5), the attribute values of the ACD files and the unrecorded items (R15-12t2).

## Audit R15-12r2 / R15-12r3 (B09 WP112r2, F466 - F469): the command-line runners of `needle`, `needleall`, `water`, `stretcher`, `matcher`, `supermatcher` and of `fuzznuc`, `fuzzpro`, `fuzztran`

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), new sets `acdcmd_{pairwise,motifs}.r2` (270 + 135 rows), `acdsquick_*.r2` (216 + 108; 15 + 6 refused), `acdvar_*.r2` (216 + 108), `acdfun_*.r2` (240 + 120) and the new group `acdrun_*.r2` (690 + 345 ordinary accepted runs, 2 refused) = 2 448 rows over the nine programs, run against the installed EMBOSS 6.6.0 (status, stdout, stderr and every written file; each row twice, faketime, valgrind). Checked by `Wp112r2Group_HasAtLeast200RowsAndFiveOfEveryProgram` (every group >= 200 rows, >= 5 rows per program) and `Wp112r2OrdinaryRuns_HaveAtLeast100RowsOfEveryProgram` (115 ordinary runs per program).
- `EmbossFuzzCommandLine_Tests` (`Seqeron.Genomics.Emboss.Motifs.Tests`, 10): the DFA search of a range element lists every length of a start (`V(1,3)`), a period in the middle of a pattern is dropped, `embPatCompileII` is fatal for as many mismatches as pattern elements, a refused pattern is a warning and the report is empty, the amino anchor, the complement order, the step back of the pattern-list iterator (refused pattern at the end / at the start / first and third), the stop at the first failing `ajReportWrite` (a report format that does not fit the sequence type).
- `EmbossCommandToolTests` (`Seqeron.Mcp.EmbossPairwiseAlignment.Tests`, 5) and `EmbossPatternCommandToolTests` (`Seqeron.Mcp.EmbossMotifs.Tests`, 4): `emboss_pairwise_command` / `emboss_pattern_command` run the programs through the runners, a failing command line raises `ArgumentException` with the text of the installed program; `ToolRegistrationContractTests` of both servers list the tools (819 tools).
- The older sets (73 + 13 programs, 751 tests of `Seqeron.Genomics.Emboss.SequenceFormats.Tests`) stay equal after the shared fix of the pending-death order (F467), the reading order of `-adirectory` before the format check and the Motifs changes.
- Not covered (rows in the worklist): `diffseq`, `distmat`, `dotmatcher`, `est2genome`, `megamerger` (R15-12r4), `preg`, `dreg` (R15-12r5), the library API of the pattern programs on the engine of the runners (R15-12r2c).

## Audit R15-12r2c / R15-12r4 (B09 WP112r4, F470 - F476): the library search of the pattern programs on the engine of `embpat.c`; the command-line runners of `megamerger`, `diffseq`, `distmat`, `dotmatcher`, `est2genome`

- `PatternHits_EngineRoute_Tests` (`Seqeron.Genomics.Emboss.Motifs.Tests`, 4; F470): one case of each class of difference between the old matcher and the engine (compileII fatal for as many mismatches as pattern elements, IUPAC codes of the sequence read always, the empty hit of an all-optional range, translated hits with mismatches) with values recorded from the installed `fuzznuc` / `fuzztran`; the three library functions call `EmbossPat.SearchAllII`, the second matcher is removed; the earlier oracle sets of the three programs and the 816 rows of WP112r2 stay equal.
- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), new sets `acdcmd_pairwise.r4` (225), `acdsquick_pairwise.r4` (210; 14 refused), `acdvar_pairwise.r4` (210), `acdfun_pairwise.r4` (225; 2 refused), and the group `acdrun_pairwise.r4` (575 ordinary runs; 2 refused) = 1 445 rows over `diffseq`, `distmat`, `dotmatcher`, `est2genome`, `megamerger`, run against the installed EMBOSS 6.6.0 (status, stdout, stderr and every written file; each row twice, faketime, valgrind; a refused row must make the port throw `InvalidOperationException`). `Wp112r4Group_HasAtLeast200RowsAndFiveOfEveryProgram` (every group >= 200 rows, >= 5 per program) and `Wp112r4OrdinaryRuns_HaveAtLeast100RowsOfEveryProgram` (115 ordinary runs per program).
- `EmbossCommandToolTests` (`Seqeron.Mcp.EmbossPairwiseAlignment.Tests`, +9): `megamerger` (report and merged sequence), `diffseq` (excel report, two feature files), `distmat` (Jukes-Cantor matrix, a position outside the menu fails with the fatal of the program, the undefined reading beyond a buffer is refused), `dotmatcher` (the `data` graph file, a plplot device is refused), `est2genome` (exon / span / segments, `-align -width 0` is refused); the expected texts were recorded from the installed programs.
- Old text APIs of the five programs (`EmbossEst2genome_Oracle_Tests`, `DotMatcher` and `EmbossAlignmentStatistics` distance-matrix tests, `Diffseq` / `Megamerger` tests: `Seqeron.Genomics.Emboss.PairwiseAlignment.Tests` 1 268 / 1 268) stay equal over the typed cores; the shared repairs (`EmbossSeqall` range of a single sequence after the read, `EmbossFeatoutArgs` associated qualifiers) leave every older oracle set equal (`Seqeron.Genomics.Emboss.SequenceFormats.Tests` 766 / 766).
- `Seqeron.Mcp.ProgramReachability.Tests` and `ToolRegistrationContractTests`: unchanged (no new tool, 819 tools).
- Not covered (rows in the worklist): `preg`, `dreg` (R15-12r5), the plplot devices of `dotmatcher` (R15-12c), the seqset attributes `begin`, `end`, `name`, `usa`, `weight` (R15-12t2).

## Audit R15-12n / R15-12o / R15-12t2 (B09 WP112u, F477 - F481): the ACD file of the run, `-help`, the prompts, the attribute values (owner decision O-15)

- `EmbossAcdFile_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`, 102; F477): the parser (`acdParse` / `acdProcess`) against the installed files of the 99 programs: items, attributes, associated qualifiers, sections, `variable:` entries, the library's error messages; skipped with the message of O-15 when `/usr/share/EMBOSS/acd` is absent. No ACD text is committed.
- `EmbossPrograms_Oracle_Tests` (same project), new sets, 6 families x 792 rows each, every row run twice and byte-compared by the reference, faketime, valgrind classification: `acdhelp_*` (F478: `-help`, `-help -verbose`, abbreviations, qualifier order), `acdprompt_*` (F479: `-noauto`, `-options`, missing parameter with empty standard input, scenario runs; 2 rows refused as UB), `acdattr_*` (F480: `$(item)`, `$(item.attribute)`, seqset / sequence calculated attributes, `variable:`; 1 row refused), `acdreal_*` (F481: the same program runs with the INSTALLED ACD files; the error stream is stored as SHA-256 / length / lines / class only; 2 rows refused). The first three groups run on a SYNTHETIC ACD directory (own prose, `emboss_acd_synth.py`) stored in the row; `Wp112uGroup_HasAtLeast200RowsAndFiveOfEveryProgram`: >= 200 rows and >= 5 rows of each of the 99 programs per group. 3 168 rows, 0 differences; the negative control (a changed hash) fails the test.
- Without ACD text in the files of the run the runners throw `NotSupportedException` naming O-15.
- Not covered (rows in the worklist): `-help` of expression-valued attributes (R15-12n2), `emma` rows (R15-12n3), the prompt remainder (R15-12o2), the attribute remainder (R15-12t3).

## Audit R15-12n2 (B09 WP112w, F566 - F570): `-help` of expression-valued attributes

- `EmbossPrograms_Oracle_Tests`, sets `acdhelpexpr_*.u` (808 rows, 6 families + `preg` / `dreg`) and `EmbossEmma_Oracle_Tests.Emma_HelpOfExpressions_EqualsTheInstalledProgram` (12 rows): `-help` (and a few prompted runs for the documentation line) of synthetic ACD files whose printed attributes hold `$(...)` / `@(...)`; status, standard output and error stream equal the installed program; runs that never end or die by a signal are refused (`InvalidOperationException`).
- The sets `acdhelp_*`, `acdprompt_*`, `acdattr_*` were generated again without third-party ACD text (F568).
- Sets `<program>.outname` (300 rows each): `getorf`, `nthseqset`, `seqretsetall`, `sizeseq` (F569: the default output file named after the input when `-outseq` is not given); `infoseq`, `seqret` (F570: prompt runs over synthetic ACD files, the files that output items leave, the default in the prompt, ` (optional)`).

## Audit R15-12n3 (B09 WP112x, F571 - F575): the help / prompt / attribute groups of `emma`

- `EmbossEmma_Oracle_Tests` (`Seqeron.Genomics.Emboss.ProgressiveAlignment.Tests`), against the installed EMBOSS 6.6.0 and clustalw 2.1 (status, standard output, error stream, written files):
  `Emma_Help_EqualsTheInstalledProgram` (100 rows), `Emma_Prompts_EqualTheInstalledProgram` (300), `Emma_AttributeValues_EqualTheInstalledProgram` (400), `Emma_WithTheInstalledAcdFile_EqualsTheInstalledProgram` (200, hash and length of the error stream),
  `Emma_DefaultOutputNames_EqualTheInstalledProgram` (400: names of the output files of complete runs, ACD files with other data attributes, prompt runs) and `Emma_HelpOfExpressions_EqualsTheInstalledProgram` (240, 5 refused runs of the reference).
  Generators `scripts/alignment/generate_emboss_prog_wp112x_oracle.py` and `generate_emboss_prog_wp112w_oracle.py emma`. No installed ACD text in the rows (F568).
- `ClustalWProgram_MatrixFileNotFound_Tests.MissingMatrixFile_AfterAnInvalidKTuple_PrintsTheWarningOfTheSequenceTypeOnly` (4 cases recorded from clustalw 2.1; F575).

## Audit R15-112h (B09 WP112h, F450): master merged into MAIN, requests of B10 re-read

- `BowtieDp_IgnoreQuals_VersusSemiGlobalAffine_WP112h_Tests` (`Seqeron.Genomics.Tests`, 2): 1 200 seeded reads with random Phred 2 - 40 and `ReadPlacementOptions.IgnoreQualities`: `SequenceAssembler.AlignRead` equals `SequenceAligner.SemiGlobalAlignAffine(Fitting, 0 / -6 / -5 / -3)` whenever the semi-global optimum has no gap in the `--gbar` zone and is never above it (the reads where it is higher are exactly those with a barrier gap); the quality-aware score is above the ignoring one on reads with low qualities; one hand case (`#` quality: -2 with qualities, -6 with the option = the matrix score). Pins the decision "no quality / barrier variant of `SemiGlobalAlignAffine`" (request item 4) against the new master options; the WP97 pins of items 2, 3, 4 (`OverlapAlignment_VersusSemiGlobal_WP97_Tests`, `EmbossMerger_VersusOverlapAlignment_WP97_Tests`, `ConsensusRules_BuildVersusComputeVersusSummaryInfo_WP97_Tests`, `BowtieDp_VersusSemiGlobalAffine_WP97_Tests`) are re-run unchanged.
- `GlibcRandom_ChromosomeCopy_WP112h_Tests` (10): the one `GlibcRandom` equals the removed copy of `GenomeAssemblyAnalyzer` (kept as list-form transcription) for 1 000 draws at nine seeds, seed 1 = the known C library values. `SequenceAssembler.IdbaStdSort` now delegates to `LibstdcxxSort`; the g++ recording `idba_std_sort_gcc.jsonl` pins it.
- Merge repairs: `AssemblyShowCoordsFuzzTests` (ambiguous `NucmerOptions` / `PromerOptions`), `SequenceAssembler_VelvetReadStarts_Tests` (the `.gz` resource through `TestDataResource`).

## Audit R15-12c (B09 WP112c, F482 - F487): the plplot output devices of the graph programs `tcode`, `plotorf`, `prettyplot`, `dottup`, `dotpath`, `polydot`, `dotmatcher`, `plotcon` (owner decision O-16)

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`), new sets `emboss_prog_<program>.plot_oracle.jsonl.gz` (8 sets x 112 rows = 896 rows: 14 devices x 8 rows; F487): `ps` (`postscript`), `cps` (`colourps`), `hpgl`, `hp7470`, `hp7580`, `meta`, `x11` (`xwindows`), `tek` (`tek4107t`), `tekt` (`tektronics`), `xterm`, `png`, `gif`, `pdf`, `svg` through `-graph`, `-xygraph` and `-plot`, run against the installed EMBOSS 6.6.0 (status, standard output, error stream and every written file, binary files byte for byte; each row run twice, faketime, valgrind; the terminal devices with the standard input of the row, `x11` with and without a virtual X display). 818 rows with status 0, 62 with the messages / aborts of the library (status 1), 8 refused for the locate mode with an empty report line (valgrind: uninitialised stack), 8 refused for the end of the standard input at a page prompt (the reference never returns). Every program has 8 rows of every device (`PlotSets_HaveFiveRowsOfEveryDeviceAndTwoHundredPerFamily`: >= 5 per device, >= 200 per family: repeats 336, orf 224, pairwise 336). The Hershey font files come from `/usr/share/EMBOSS` (`Assert.Ignore` with the O-16 message when the installation is absent).
- `EmbossPlplotDevices_Tests` (same project, 25): the number format of the `pdf` driver (`HPDF_FToA`, 9 values), the pixels of a line and the chunk order of the PNG (IHDR, PLTE, pHYs, IDAT, IEND) and the GIF87a trailer of `GdImage`, the family file and the "Created" line of `png`, `gif`, the uncompressed Haru document, the aliases of `ps` / `cps`, the Tektronix page prompt (`US BEL GS`), `Q`, the locate mode, the refusals (end of input, empty report line), `x11` with and without a display, `plotcon` closing twice, the O-16 message of a run without font files.
- `EmbossPlplotDeviceToolTests` (`Seqeron.Mcp.EmbossRepeats.Tests`, 5): `dottup` `graph: png`, `dotpath` `graph: svg`, `polydot` `graph: tek`, the O-16 message, `x11` without a display. The tool documents of the eight tools whose description or parameters changed are regenerated (`sync_mcp_tool_docs.py --check`).
- Not covered: nothing of R15-12c is open; the Hershey font files are owner decision O-16.

## Audit R15-13 / R15-12r5 / A5-8c3h-db (B09 WP113, F488 - F490): the PCRE DFA matcher, `preg` / `dreg`, the databases of a user configuration file

- `DfaMatcher_EqualsTheLibrary_AllRows` (`EmbossPcre_Oracle_Tests`, `Seqeron.Genomics.Emboss.SequenceFormats.Tests` since WP112z2; F488): `emboss_pcre_dfa_oracle.tsv.gz`, 11 188 rows (2 199 distinct patterns, every compile refusal with message and offset, the DFA match lists of `pcre_dfa_exec` of `libepcre.so.7` with the result vector of AJAX), 0 differences; the 41 670 rows of the backtracking oracle stay equal.
- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`; F489): the sets `emboss_prog_<group>_regexp.r5_oracle.jsonl.gz` (`acdcmd` 220, `acdsquick` 210, `acdvar` 210, `acdfun` 220, `acdrun` 400 rows over `preg` and `dreg`) and `emboss_prog_<group>_regexp.u_oracle.jsonl.gz` (`acdhelp`, `acdprompt`, `acdattr`, `acdreal`, 16 rows each); every row against the installed EMBOSS 6.6.0 (standard output, error stream, status, written files), run twice, faketime, valgrind; 10 `acdsquick` rows refused (invalid read in `ajSeqRead`). Count tests `Wp112r5Group_HasAtLeast200RowsAndFiveOfEveryProgram`, `Wp112r5OrdinaryRuns_HaveAtLeast100RowsOfEveryProgram`, `Wp112r5OrdinaryRuns_UseAtLeast300RegularExpressions`.
- Same test, sets `emboss_prog_dbtell.userdb_oracle.jsonl.gz`, `emboss_prog_showdb.userdb_oracle.jsonl.gz`, `emboss_prog_drfinddata.userdb_oracle.jsonl.gz` (F490; 330 rows each, `.embossrc` files generated by `generate_emboss_prog_wp113db_oracle.py`; 54 `drfinddata` rows refused: output directory that does not exist, NULL dereference in `ajAcdInitPV`).
- `RegexpProgramToolsTests` (`Seqeron.Mcp.EmbossMotifs.Tests`, 4): the MCP tools `preg` and `dreg` return the text of the installed programs; `ToolRegistrationContractTests` lists both (821 tools); `Seqeron.Mcp.ProgramReachability.Tests` 7 / 7.
- Not covered (rows): R15-13b the thread list of repeated atomic / possessive groups; R15-13c `dbtell -server` of a defined server; R15-13d the catalogue queries against a user database of the catalogue's name.

## Audit R15-14 (B09 WP114, F491 - F492): blastp composition-based statistics and sum statistics

- `BlastpSignificance_EveryPair_IsByteEqualToBlastp_ForTheMode(0..3)` (`AlignmentSignificance_Blast_Tests`, `Seqeron.Genomics.Tests`; F491): `blastp_cbs_oracle.tsv.gz` + `blastp_cbs_oracle_pairs.tsv.gz`, NCBI BLAST+ 2.12.0 `blastp -comp_based_stats 0|1|2|3` on 320 generated pairs (7 composition kinds, 11 BLOSUM62 gap-cost pairs) = 1 280 pair-mode cases, 3 976 HSP rows (subject, coordinates, score, bit score and E-value at 6 digits, identities, positives, columns), 0 differences; `OracleCorpus_HasThe320Pairs_And3976HspRows`, `BlastpSignificance_ModeZero_EqualsSpougeSignificance_OfTheReportedScores`, `BlastpSignificance_CompositionBiasedPair_ChangesScore_UnderModesOneToThree`, `BlastpSignificance_RejectsUnknownMode_AndUntabulatedGapCosts`, `StableSort_KeepsTheInputOrderOfEqualElements_AsGlibcQsortDoes`.
- `SumStatistics_OnTheRecordedTblastnHspSets_ReproducesTheLinkedEValues` and the two unit tests of `SumStatistics` (F492): the B10 oracle `tblastn_sumstats_oracle.jsonl` (509 HSPs, 71 linked, 236 strong HSPs equal within the printed digits); the B10 tests `GenomeAssemblyAnalyzer_Protein*` stay green (the engine now has stable sorts, gap costs, the protein-subject window rule).
- `BlastCompositionStatisticsToolsTests` (`Seqeron.Mcp.Alignment.Tests`): the tools `blastp_significance` (four modes of a biased pair against the oracle row) and `tblastn_sum_statistics`; `ToolRegistrationContractTests` lists both (823 tools); `Seqeron.Mcp.ProgramReachability.Tests` 7 / 7.
- Not covered (rows): R15-14a the PRSS of FASTA is DONE in F493 below (there is no EMBOSS `prss`); R15-14b the other matrices of the composition-based engine; R15-14c the `blastp` options the oracle did not vary.

## Audit R15-14b / R15-14c (B09 WP114c, F496 - F498): the eight matrices and the options of `blastp`

- `AlignmentSignificance_BlastpOptions_Tests` (`Seqeron.Genomics.Tests`; F496 / F497): `blastp_matrix_oracle*.tsv.gz` (BLAST+ 2.12.0 `blastp -matrix M`, 7 matrices x 320 cases = 2 240 cases, 7 218 HSP rows, `-comp_based_stats` 0 - 3, the NCBI gap costs of each matrix) and `blastp_options_oracle*.tsv.gz` (17 groups x 320 cases = 5 440 cases, 23 036 HSP rows: `-seg`, `-soft_masking`, `-lcase_masking`, `-word_size` 2 - 7, `-threshold`, `-window_size`, `-dbsize`, `-searchsp`, `-xdrop_ungap` / `-xdrop_gap` / `-xdrop_gap_final`, `-ungapped`, X / B / Z / U / O / J / `*` residues, `-evalue`, `-max_target_seqs`, `-max_hsps`, mixed): `MatrixCorpus_HasTheSevenMatrices_320CasesEach`, `OptionsCorpus_Has17Groups_320CasesEach_AndNoNondeterministicCase`, `Matrix_StridedCases_AreEqualToBlastp` (7), `Options_StridedCases_AreEqualToBlastp` (17: every 8th case of each group and every refused case), `EveryCase_OfBothCorpora_IsEqualToBlastp` (`[Explicit]`, all 7 680 cases), `OptionsThatTheProgramRefuses_AreRefusedByTheEngine_WithTheProgramsRule` (24 sets), `DefaultEvalueFloor_IsPrintedAsZeroBelow1e180`; score, bit score and E-value compared at 6 significant digits, 0 differences.
- `BlastScoringMatrix_Tests` (F496): the eight names and the default, the program's default word threshold and window per matrix, the measured cells of every matrix (A:A, W:W, B:B, Z:Z, X:X, `*`, U, O, J rows), symmetry of the 27 x 27 tables, the NCBI BLOSUM62 B / Z / X rows (they differ from the textbook table), probability tables, `BlastErfC` values of BLAST+ 2.12 and its deviation from the exact erfc. `BlastStatistics_EdnaFull_ExactValues_R2WP6_Tests.SpougeEValue_MatchesBlastSpougeStoE_At1e8Relative` (the exact-erfc transcription of B10, relative 1e-8 since the program's erfc is an approximation).
- `BlastCompositionStatisticsToolsTests` (`Seqeron.Mcp.Alignment.Tests`; F498): the tool `blastp_significance` with `matrix` PAM30 (mode 3), `ungapped`, `searchSpace`, `lcaseMasking` + `softMasking`, and the refusals (unknown matrix, malformed `seg`, gap costs outside the table, word size 9, `-ungapped` with composition statistics); 824 tools.
- Covered by WP114h (row R15-14g, F499 - F504; section below): `-task blastp-short` / `blastp-fast`, `-qcov_hsp_perc`, `-culling_limit`, `-best_hit_*`, `-subject_besthit`, `-use_sw_tback`, `-query_loc`, `-subject` FASTA mode, several queries per run, `-parse_deflines`.

## Audit R15-14g (B09 WP114h, F499 - F504): the remaining options of `blastp`

- `AlignmentSignificance_BlastpMoreOptions_Tests` (`Seqeron.Genomics.Tests`; F499 - F503): `blastp_more_oracle*.tsv.gz` (BLAST+ 2.12.0 `blastp -outfmt 5 -num_threads 1`, `-db` of `makeblastdb` or `-subject` FASTA, 14 groups x 320 cases = 4 480 cases, 27 563 HSP rows, every case run twice and byte-compared, 0 nondeterministic; groups `task_short`, `task_fast`, `qcov_hsp_perc`, `culling_limit`, `best_hit`, `subject_besthit`, `use_sw_tback`, `query_loc`, `subject_fasta`, `multi_query`, `parse_deflines`, `many_subjects`, `combos`, `refusals`): `Corpus_Has14Groups_320CasesEach_AndNoNondeterministicCase`, `Group_StridedCases_AreEqualToBlastp` (14: every 8th case of a group and every refused case; HSP rows and `Iteration_query-ID` / `-def` / `-len` compared), `EveryCase_IsEqualToBlastp` (`[Explicit]`, all 4 480), `RefusedCases_AreRefusedByTheEngine` (219 command lines), `IdentifierTypesTheEngineDoesNotModel_AreDeclinedNotGuessed` (9), `QcovWithSubjectBestHit_WhenTheCoverageFilterEmptiesASubject_IsDeclinedAsUndefinedBehaviour` (42 cases in all), `Arguments_*` (task presets, refusals, `-comp_based_stats` first-digit rule), `QueryLoc_*` (format, clamping, the multi-query drop / empty-iteration / no-query rules), `SubjectMode_And_DatabaseMode_UseTheProgramsIdentifiers`, `ParseDeflines_ReadsTheSequenceIdentifiers`, `SameIdentifierAmongQueriesAndSubjects_IsDeclined`, `UseSwTback_WithUngapped_IsDeclinedWithTheProgramsCrash`, `Culling_*`, `BestHit_*`, `SubjectBestHit_*`, `SmithWaterman_*`; score, bit score and E-value at 6 significant digits, 0 differences.
- `BlastCompositionStatisticsToolsTests` (`Seqeron.Mcp.Alignment.Tests`; F504): the tool `blastp_significance` with `task` blastp-short, `qcovHspPerc`, `cullingLimit`, `bestHitScoreEdge`, `useSwTback`, `queryLoc`, `subjectMode` + `fastaSubjects`, `parseDeflines` + `fastaQueries`, and the refusals of the new options; rows taken from the corpus; 824 tools.
- Not covered in WP114h and covered by WP114i (section below): the identifier types bbs / bbm / gim / gibbsq / nat / pat / pgp / tpg / tpe / tpd and the bare accessions of the NCBI accession table under `-parse_deflines` (they were declined; the 9 declined corpus cases are matched since WP114i, `CorpusDeclinedIdentifier = 0`), and `-comp_based_stats <n>u` (unified p-values; row R15-14h).

## Audit R15-14h + WP114h L1 (B09 WP114i, F505 - F512): unified p-values, the identifier types and the accession table of `-parse_deflines`

- `AlignmentSignificance_BlastpUnifiedPValues_Tests` (`Seqeron.Genomics.Tests`; F505 / F506): `blastp_unified_oracle*.tsv.gz` (BLAST+ 2.12.0 `blastp -comp_based_stats <n>u`, 8 groups x 320 cases = 2 560 cases, 80 778 HSP rows, 2 - 5 queries per case, every case run twice and byte-compared; groups `unified_1u`, `unified_2u`, `unified_3u`, `unified_options`, `unified_filters`, `unified_sw`, `unified_subject`, `unified_refusals`): `Corpus_Has8Groups_320CasesEach_AndNoCaseWhereTheDefinedQueriesDiffer`, `Group_StridedCases_AreEqualToBlastp` (8: every 8th case and every refused case; the queries before the last compared at the printed precision, the last query of a run is `Undefined`), `EveryCase_IsEqualToBlastp` (`[Explicit]`, all 2 560), `RefusedCases_AreRefusedByTheEngine` (48 command lines, 14 of them the `-use_sw_tback -ungapped` crash), `CompositionPValue_FollowsTheMeasuredTable`, `OverallPValue_IsTheProductTimesOneMinusItsLogarithm`, `CompBasedStatsText_IsReadByItsFirstTwoCharacters` (15 spellings: `1u 1U 2u Du du Tu 3U 2 1x 0u Fu 4u u "2 u" 3uX`), `Arguments_UnifiedPValues_NeedCompositionStatistics`, `LastQueryOfARun_IsUndefined_AndTheOthersAreAnswered`, `SingleQueryRun_WithoutAnyRedoneSubject_IsDefined`.
- `AlignmentSignificance_BlastpIdentifiers_Tests` (`Seqeron.Genomics.Tests`; F507 - F510): `blastp_identifier_oracle*.tsv.gz` (20 groups x 320 cases = 6 400 cases, 55 521 HSP rows, 4 825 `-subject` runs and 1 575 `makeblastdb` database runs, every case run twice and byte-compared, 0 nondeterministic, 897 command lines refused by the program; groups `identifier_bbs`, `_bbm`, `_gim`, `_gibbsq`, `_nat`, `_pat`, `_pgp`, `_tpg`, `_tpe`, `_tpd`, `_classic`, `_chains`, `_titles`, `_ranges`, `_refusals`, `_acc_protein`, `_acc_nucleotide`, `_acc_refseq`, `_acc_special`, `_acc_forms`): `Corpus_Has20Groups_320CasesEach_NoCaseIsNondeterministic`, `Group_StridedCases_AreEqualToBlastp` (20), `EveryCase_IsEqualToBlastp` (`[Explicit]`, all 6 400), `RefusedCases_AreRefusedByTheEngine`, and unit tests of the rules measured from the program: `NumericIdentifiers_AreNormalised` (bbs / bbm / gibbsq / gi), `PatentIdentifiers_PrintCountryNumberAndSequence`, `ThirdPartyIdentifiers_GetTheTpaMarkerInTheTitle`, `GimIdentifier_IsNoSequenceTheProgramCanResolve` (first query refused, later query answered without hits, subject refused), `SameIdentifierTwiceInOneQueryDefline_DropsThatQuery`, `BareAccessions_AreReadWithTheMeasuredTable`, `GpipeIdentifier_TakesTheMoleculeFlagOfAnAccessionWithoutTypeOfItsOwn`, `Titles_AreDecodedAndCleaned` (7), `EntityAtTheEndOfTheTitle_IsNotDecoded_...`, `EntitiesOfMoreThanLatin1_AreRefusedWhenTheProgramWritesThem`, `TitleEndingWithNulEntity_IsCutThere`, `Ranges_MakeAGeneratedLocalIdentifier`, `LimitsOfTheProgram_AreRefused`, `LocalIdentifierStartingWithAnIllegalCharacter_IsRefused` (4), `OnlyTheFirstCharacterOfALocalIdentifierIsChecked` (3), `RefseqChromosomeMrnaAndNcrnaWithoutDescription_HaveNoDefinitionLine` (3), `HtmlEntities_DecodeTheLatin1NamesAndMarkTheRest`, `AccessionGuide_IdentifiesTheMeasuredFormats`, `NucleotideIdentifier_DropsTheLettersThatAreNoNucleotideCode`; score, bit score and E-value at 6 significant digits, `Iteration_query-ID` / `-def` / `-len`, `Hit_id` / `Hit_def` / `Hit_accession`, 0 differences.
- `AlignmentSignificance_BlastpMoreOptions_Tests` (F512): the 51 declined cases of WP114h re-examined: `CorpusDeclinedIdentifier = 0` (the 9 identifier cases are matched), `CorpusDeclinedUndefined = 42` (valgrind-proven), the 25 `-use_sw_tback -ungapped` crashes refused; `IdentifierTypesOfWp114h_AreMatchedSinceWp114i` replaces the old declined-by-design test; `SameIdentifierAmongQueriesAndSubjects_IsDeclined` was removed by WP114j (row R15-14i is done).
- `BlastCompositionStatisticsToolsTests` (`Seqeron.Mcp.Alignment.Tests`; F511): the tool `blastp_significance` with `compBasedStatsText` `2u` (the last query `undefined`, `unifiedPValues` true; the E-value 1.5211e-06 against 2.6644e-06 without `u`), typed identifiers (`pat|`, `tpg|`, `bbs|`) with the TPA title prefix and the nucleotide letter drop, and the refusals (`bbs|-5`, a first `gim|` query, an empty `compBasedStatsText`); 824 tools.
- Valgrind classification: `docs/Validation/review-2026-09/WP114i-valgrind/blastp_unified_oracle.tsv` (74 cases: 24 `ub-last-context`, 2 `clean`, 14 `crash`, 34 `refusal-clean`) and `blastp_identifier_oracle.tsv` (955 cases: 58 `clean`, 897 `refusal-clean`).
- Covered by WP114j (section below): an identifier shared by two sequences of one run (row R15-14i); the special accession ranges known to the sources, the WGS prefix ranges and the EMBL third-party flag runs (row R15-14j). Not covered (WP114i Leftovers, unchanged): the 42 + 25 cases of WP114h and the last query of a unified run are BLOCKED with valgrind proof.

## Audit R15-14i + R15-14j (B09 WP114j, F513 - F519): an identifier shared by two sequences of one run; the special ranges of the accession table

- `AlignmentSignificance_BlastpDuplicates_Tests` (`Seqeron.Genomics.Tests`; F513 - F516): `blastp_duplicate_oracle*.tsv.gz` (BLAST+ 2.12.0 `blastp -parse_deflines -outfmt 5 -num_threads 1`, `-subject` FASTA (2 608 cases) or `makeblastdb` database (1 232 cases), 12 groups x 320 cases = 3 840 cases, 21 616 HSP rows (398 of them run past the end of the sequence the report shows), every case run twice and byte-compared, 0 nondeterministic, 5 refused; 452 candidate cases dropped because the program's answer depends on the heap; groups `dup_qs`, `dup_ss`, `dup_qq_subject`, `dup_qq_db`, `dup_db_ordid`, `dup_text_forms`, `dup_other_forms`, `dup_chains`, `dup_lengths`, `dup_options`, `dup_near`, `dup_errors`): `Corpus_Has12Groups_320CasesEach_NoCaseIsNondeterministic`, `Group_StridedCases_AreEqualToBlastp` (12: every 5th case and every refused case), `EveryCase_IsEqualToBlastp` (`[Explicit]`, all 3 840), `RefusedCases_AreRefusedByTheEngine`, and the piece tests `SameIdentifier_*` (11: the type fixed by the first registrant, the equals rule, the holder chain, the patent title, the error iteration message, `-query_loc`, the lower-case mask of the own letters, the alignment behind the shown sequence).
- `AlignmentSignificance_BlastpIdentifiers_Tests` (F517): the corpus regenerated with the special ranges of the table (20 groups x 320 = 6 400 cases, 56 905 HSP rows, 859 refused), `BareAccessions_PrefixRangesOfTheTable_AreTypedByTheRange` (5 words), `ThirdPartyEmblAccession_TakesItsMoleculeFlagFromTheNumberRunsOfTheTable` (7 words), `TwoPdbIdentifiers_TheTitleTakesTheLastChainThatIsSet` (4 cases).
- Valgrind classification: `docs/Validation/review-2026-09/WP114j-valgrind/blastp_duplicate_oracle.tsv` (43 cases: 38 `clean`, 5 `refusal-clean`) and `blastp_identifier_oracle.tsv` (916 cases: 57 `clean`, 859 `refusal-clean`). Proof of the heap dependence: `scripts/alignment/prove_blastp_heap_dependence.py`.
- Not covered (WP114j Leftovers): the exhaustive scan of the pairs of groups B - E of the accession table (row R15-14k, Docker package `handoff/R15-14j-accession-scans`, DOABLE-AWAITING-USER); the heap-dependent classes of F515 (BLOCKED with proof).

## Audit R15-14a (B09 WP114b, F493): PRSS shuffle statistics of the FASTA package

- `FastaShuffleStatistics_Oracle_Tests` (`Seqeron.Genomics.Tests`): `Corpus_HasAtLeast200Rows_EveryRowRunTwice` (420 rows, 372 of the maximum-likelihood branch, all 16 built-in matrices, 10 shuffle counts), `EveryMleRow_ReproducesTheStatisticsLine_AndTheScoreLine` (372 of 372 rows, both printed lines compared as strings: `Statistics: (shuffled [k]) MLE statistics: Lambda= ..;  K=..` and ` s-w opt: ..  Z-score: ..  bits: .. E(1): ..`), `RowsOfAnotherBranch_AreRefused_NotApproximated` (48 rows of `proc_hist_n` / `proc_hist_a`), `Seed_IsTheMicrosecondsModulo65535_MadeOdd`, `FrozenClockAtAWholeSecond_GivesTheMeasuredLine`, `BuiltInMatrices_Bl50AndBl62_EqualTheRepositoryMatrices_Others_AreSymmetricOver23Symbols`, `CFormatG_FollowsPrintf`, `Run_RefusesWhatItDoesNotPort`. Truth: `ssearch36 36.3.8i -T 1 -q` under `LD_PRELOAD=libfaketime.so.1` with a frozen clock WITH a fractional second (`scripts/alignment/generate_prss_oracle.py`; every row run twice and byte-equal after masking `Scan time` / `Display time`; valgrind on 17 rows, clean; the microsecond is the one a `gettimeofday` probe returns under the same `FAKETIME`, because libfaketime reads the fraction in floating point).
- `FastaShuffleSignificanceToolTests` (`Seqeron.Mcp.Alignment.Tests`): the tool `fasta_shuffle_significance` against the frozen-whole-second measurement, reproducibility, refusals; `ToolRegistrationContractTests` lists it (824 tools).
- Not covered (rows): R15-14d the other statistics branches (`proc_hist_n`, `proc_hist_a`), `-k` outside 10 - 1000, `-z`, `-w`, DNA; R15-14e libraries of several sequences (`fit_llen`); R15-14f the printed report.

## Audit R15-14d (B09 WP114e, F494 - F495): PRSS other statistics branches and options for protein

- `FastaShuffleStatistics_Options_Oracle_Tests` (`Seqeron.Genomics.Tests`, oracle `fasta_prss_options_oracle.jsonl.gz`, 1 280 rows of `ssearch36 -T 1`, each run twice): `Corpus_HasAtLeast300RowsPerSet_AndEveryBranch`, `UnscaledNormalStatistics_ReproduceTheProgram` (set n), `AltschulGishParameters_ReproduceTheProgram` (set a), `ShuffleCountsBelow10AndAbove1000_ReproduceTheProgram` (set k, `-k` up to 60 000), `LocalShuffleWindow_AndStatisticsFlags_ReproduceTheProgram` (set z), `RowsWithUndefinedParameters_AreRefused_WithValgrindProof` (13 rows), `EveryRow_WasRunTwice_AndEveryDifferingOrFailingRowHasAValgrindClassification`, `UngappedKarlin_EqualsTheLineOfTheProgram_ForAll16Matrices`, `AltschulGishTable_HasTheMeasuredCells_AndRefusesTheUndefinedOnes`, `BufferOrder_IsAPermutation_AndKeepsTheFirstBatchesInOrder`, `Run_RefusesWhatItDoesNotPort`, `SingleShortLibrary_AndFewShuffles_NowGiveTheProgramsStatistics`.
- `FastaShuffleStatistics_Oracle_Tests`: `RowsOfTheOtherBranches_AreReproducedSince_WP114e_NotRefused` (the 48 rows F493 refused).
- `FastaShuffleSignificanceToolTests`: the options `zStatistics` / `shuffleWindow`, the three branches, refusals.
- Not covered (rows): R15-14d2 DNA; R15-14d3 `-z 6` and `-z 11 .. 26`; R15-14e libraries of several sequences; R15-14f the printed report.

## Audit R15-14d2 + R15-14d3 (B09 WP114e2, F520 - F525): PRSS for nucleotides, `-z 6`, `-z 10 .. 26`

- `FastaShuffleStatistics_Dna_Oracle_Tests` (`Seqeron.Genomics.Tests`, oracle `fasta_prss_dna_oracle.jsonl.gz`, 4 480 rows of `ssearch36 -T 1 -q [-n]`, each run twice, valgrind on a sample and on every failing / undefined row; 11 groups with >= 320 measured rows each: m, s, n, a, k, z, x, p6, p1, p2, p3): `Corpus_HasAtLeast320MeasuredRowsPerGroup_AndEveryBranchAndOption`, one test per group (every 6th measured row and every refused row; statistics line with extra lines, parameters line, score line of every strand, bits / E of the hit list), `EveryRefusedRow_HasAProof_AndEveryRefusedMeasuredRowHasAValgrindProof`, `EveryMeasuredRow_WasRunTwiceByTheGenerator_AndTheValgrindSampleIsClean`, `SeedOfEveryRow_IsTheMeasuredMicrosecondReading`, `[Explicit] EveryRow_IsEqualToSsearch36` (all rows).
- `FastaShuffleStatistics_Dna_Tests` (12 tests): worked examples measured from the program (both strands, `-3`, `-i`, `-U`, `-r`, `-k 5`, `-z 0 / 6 / 13 / 24 / -1 / 31`, the 16 protein matrices read as nucleotide matrices, the protein `(h:l)` of the NCBI table, the reader, the complement of X, the default table, refusals, the second flag, the empty library).
- `FastaShuffleSignificanceToolTests`: the nucleotide options of the tool (strands, `-r`, matrix, `-z 6`, no statistics, E2), argument errors.
- Not covered (rows): R15-14e libraries of several sequences (DONE in WP114f); R15-14f the printed report (PARTLY DONE in WP114g, below).

## Audit R15-14e (B09 WP114f, F526 - F531): PRSS / `ssearch36` statistics of a library of several sequences

- `FastaShuffleStatistics_Library_Oracle_Tests` (`Seqeron.Genomics.Tests`, oracle `fasta_prss_library_a .. l.jsonl.gz`, 5 264 rows of `ssearch36 -T 1 -q [-n]` with a library of several sequences, each run twice, valgrind on every ~100th row and on every refused row; 12 sets with >= 320 measured rows each): per set `Corpus_HasAtLeast320MeasuredRows_AndEveryRefusedRowHasAProof`, `Library_EqualsSsearch36_OnEveryEighthMeasuredRow_AndEveryRefusedRow` (the block between `Library:` and `Algorithm:`, the parameters line, every line of the list of best scores with E2, the `s-w opt` line of every alignment), the `[Explicit]` `Library_EqualsSsearch36_OnEveryRow` (all 5 153 measured rows), `ParseRange_ReadsTheOptionAsTheProgramDoes`. Sets: a `-z 1 / 4 / 5` regression, b `-z 0 .. 5` censored fit, c / d library sizes against `-k`, e `-z 20 .. 26` second estimate and `-E`, f `-z 10 .. 20`, g `-z 6` composition, h nucleotide libraries, i options `-M` `-Z` `-E` `-v`, short / empty / duplicate sequences, j libraries of 1 900 .. 90 000 sequences (sample, buffer ring, pruning), k sequences cut into overlapping pieces, l `-z 4`.
- The older protein and nucleotide oracle tests (single library sequence, 6 167 rows) run through the same engine unchanged.
- `FastaShuffleSignificanceToolTests` (11): FASTA library against the program (`-H`), `-M` / `-Z` / `-E` / `-z 21`, nucleotide library with both strands, library options need a FASTA library.
- Not covered (rows): R15-14f the printed report; R15-14l `-N`, `-S`, other library formats.

## Audit R15-14f / R15-14l (B09 WP114g, F532 - F538): the printed report of `ssearch36`

- `Ssearch36_Report_Oracle_Tests` (`Seqeron.Genomics.Tests`, oracle `ssearch36_report_p1 / p2 / p3 / n1 / n2 / m1 / l1 / l2.jsonl.gz`, 3 200 rows of `ssearch36 -T 1 [options] query library` under a frozen clock with a fractional second, each run twice, valgrind on every ~100th row and on every refused row; 8 sets with >= 320 measured rows each; stdout and stderr compared byte for byte, CPU-time numbers masked): per set `Corpus_HasAtLeast320MeasuredRows_AndEveryRefusedRowHasAProof` and `Report_EqualsSsearch36_OnEveryEighthMeasuredRow_AndEveryRefusedRow`, the `[Explicit]` `Report_EqualsSsearch36_OnEveryRow` for all 3 171 measured rows. Sets: p1 protein alignment formats (`-m 0 .. 5, 7, A, 10`) with the display options; p2 tabular / summary formats (`-m 8 .. 9I`); p3 scoring and statistics options; n1 / n2 nucleotide formats, strands, `-r`, matrix files; m1 libraries of 15 - 60 sequences with repeats and `gi|` / `sp|` titles; l1 / l2 (R15-14l) `-N n`, `@C:n`, lower-case residues, `-S` on upper case.
- `Ssearch36_Report_Tests` (unit, 8 tests): the tabular line and the code column measured from the program, the `@C:` offset of the first piece, `-w 8` / `-m 6` / `-m 11` / `-m BB` refused, `-b =4` beyond the list refused in the tabular formats only, `-S` with lower case refused (not ported), `-N 160` with a sequence that needs a continuation refused, the `#argv` line.
- `FastaShuffleSignificanceToolTests` (+ 2): the tool returns the printed report; the options are split like a command line.
- Not covered (rows, DOABLE, WP114n): `-m 6`, `-m 11`, `-m B`, `-m BB`, `-m F` / `-O`; `-z 6` reports; `-S` with lower case; library formats other than FASTA; protein `-s FILE`.

## Audit R15-14f / R15-14l (B09 WP114n, F539 - F544): HTML / lav / BLAST formats, output files, `-z 6`, library formats and subsets, protein matrix files and names

- `Ssearch36_Report_Oracle_Tests` (oracle `ssearch36_report_o1 / o2 / z6 / f1 / x1.jsonl.gz`, 1 800 rows of `ssearch36 -T 1 [options] query library`, same recipe as WP114g; 5 sets with >= 320 measured rows each: 358 / 359 / 350 / 358 / 360): the rows may name their files (`q_arg` / `l_arg`: type suffix and `file:start-stop`), carry the files the program wrote (`out_files`: compared in full) and an exit status 1 (`validate_params`); per set `Corpus_HasAtLeast320MeasuredRows_AndEveryRefusedRowHasAProof` and `Report_EqualsSsearch36_OnEveryEighthMeasuredRow_AndEveryRefusedRow`, the `[Explicit]` `Report_EqualsSsearch36_OnEveryRow`. Sets: o1 `-m 6` / `11` / `B` / `BB` with the display options; o2 `-O` and `-m F<format> file`, several outputs, `-m F` without a name; z6 `-z 6` reports and their warnings (10 runs that never end are refused); f1 GenBank / EMBL / PIR / GCG / NBRF / FASTA with the type suffix and subsets of query and library; x1 generated matrix files, matrix names with offsets and `-MS`, missing matrix files, `-r` on protein, `-S` on upper case.
- `Ssearch36_Report_Tests` (unit): lav header, HTML markers, the BLAST blocks and the `Lambda K H` lines, the file of `-m F9c out.txt` and the `-m F` warning, the `-z 6` warning count, `BL50+2` (Karlin message, E-value) and a missing matrix file (two warnings), the exit status 1 of a hyphen in a protein query, a library subset; `-w 8` stays refused (`-S` with lower case is modelled since WP114o).
- `FastaShuffleSignificanceToolTests`: `libraryType`, `librarySubset`, `querySubset`, `reportFiles`.
- Not covered in WP114n (DONE in WP114o, see below): `-S` with lower-case residues; two outputs that name one file; a library subset that starts behind the end of a sequence.

## Audit R15-14f / R15-14l (B09 WP114o, F545 - F550): `-S` with lower-case residues, two outputs naming one file, a library subset behind the end of a sequence

- `Ssearch36_Report_Oracle_Tests` (oracle `ssearch36_report_s1 / s2 / w1 / b1.jsonl.gz`, 1 485 rows of `ssearch36 -T 1 [options] query library` from the installed 36.3.8i, the CPU-time shim `scripts/alignment/times_zero.c` makes the printed times 0.000; each row run twice, valgrind on every ~100th row of s1 / s2 / w1 and on EVERY row of b1): s1 `-S` protein 380 rows (373 measured, 7 refused: `-S -z 6` never ends), s2 `-S` nucleotide 380 (377 + 3 refused: `-U -r` aborts with `double free`), w1 two outputs naming one file 345 measured rows (every row has files; compared byte for byte including the NUL holes), b1 `file:start-stop` behind the end of a sequence 380 (364 measured + 16 refused with valgrind `Invalid write` or no end). Per set the usual `Corpus_HasAtLeast320MeasuredRows_AndEveryRefusedRowHasAProof`, `Report_EqualsSsearch36_OnEveryEighthMeasuredRow_AndEveryRefusedRow` and the `[Explicit]` `Report_EqualsSsearch36_OnEveryRow` (run on all 17 sets: 17 / 17 passed, 6 485 rows equal or refused as the program fails).
- `Ssearch36_Report_Tests` (unit, known answers measured from the program): `ExtendedAlphabet_S_LowerCaseLibraryResidues_ScoreAsTheUnknownResidue` (6.4e-11 / 43.0), `ExtendedAlphabet_S_LowerCaseQueryResidues_LowerTheScore_WhileWithoutSTheyAreUpperCase` (7.2e-08 / 32.8 with `-S`, 5.6e-11 / 43.2 without), `OutputFiles_TwoOutputsNamingOneFile_AreModelledAsTwoBufferedStreams` (the first line of the first stream, three NUL bytes behind it, 404 bytes), `LibrarySubset_BehindTheEndOfASequence_CountsTheNegativeLength` (`36 residues in 3 sequences`, the statistics sampled from 2 (2)), `LibrarySubset_WhoseFirstRecordsStartBeforeTheBuffer_IsRefused...` (valgrind: invalid write).
- `FastaShuffleSignificanceToolTests.FastaShuffleSignificance_ReportOptions_ExtendedAlphabetSameFileAndSubsetBehindTheEnd`: `-S`, two outputs of one file, `librarySubset` behind the end and the refusal of the write before the buffer.
- Not covered (refused, with the program's failure or the undefined behaviour as proof): `-S -z 6` (never ends), `-S -U -r` (`double free`), the first record of a chain with a start before the buffer (invalid write), header text inside a scored string (uninitialised table reads), a copied library line of more than `2 * maxc` characters (heap overrun) or the numbered display of one that spilled over the symbols (index outside the table of symbols).


## Audit R15-112h2 (B09 WP112h2, F551 - F554): master merged into MAIN a second time, requests of B10 / B11 / B02 re-collected

- `ChromosomeAnalyzer_NonAsciiFold_WP112h2_Tests` (`Seqeron.Genomics.Tests`): the eight folding entry points of `ChromosomeAnalyzer` (`AnalyzeTelomeres`, `AnalyzeCentromere`, `DetectAlphaSatellite`, `FindCenpBBoxes`, `DetectHigherOrderRepeat`, `AssignSuprachromosomalFamily`, `PredictGBands`, `FindHeterochromatinRegions`): lower-case input equals upper-case input; the non-ASCII letters U+017F, U+0131, U+212A and a Cyrillic letter are exactly as inert as `X`; a telomere repeat with a non-ASCII letter is refused as not ACGT. The old culture-sensitive fold was not observable at these sites; the tests pin the contract (B10-to-B09 item 8).
- `OligoThermodynamicsToolsRequireNotEmptyGuardTests` (`Seqeron.Mcp.OligoThermodynamics.Tests`): the 11 `RequireNotEmpty` guards of the primer / probe tools moved out of `MolToolsTools` (same messages and parameter names, empty and null).
- Changed, assertions untouched: `BowtieDp_VersusSemiGlobalAffine_WP97_Tests` and `BowtieDp_IgnoreQuals_VersusSemiGlobalAffine_WP112h_Tests` select `ReadPlacementOptions.ExhaustiveSearch = true` (B10 R21b made the Bowtie 2 heuristic the default of `AlignRead`; these tests compare the exhaustive DP with `SemiGlobalAlignAffine`); `GenomeAssemblyAnalyzer_PromerAlign_Tests` names `Assembly.promer_oracle.jsonl` (two embedded corpora have the file name `promer_oracle.jsonl`); `MotifFinder_EBlosum62Dedup_Tests` moved to `Seqeron.Genomics.Emboss.SequenceFormats.Tests` (the EMBOSS consensus lives in the GPL assembly).
- Also changed, assertions untouched: `AlignmentSignificance_Blast_Tests` opens `tblastn_sumstats_oracle.jsonl` through `TestDataResource.OpenEndingWith` (the corpus is stored gzip-compressed now); the shared `ToolDocsContractTestsBase` splits the Input Schema table rows at unescaped `|` only (the type cell `array<integer> \| null` of the new `estimate_spades_*` documents).

## Audit R15-15 (B09 WP115, F555 - F560): the parasail remainder (functions by name, traceback, matrices, `parasail_aligner`)

- `ParasailLibrary_Oracle_Tests` (`Seqeron.Genomics.Tests`): every recorded call equal in score, end coordinates, `saturated`, statistics, tables, last row / column, CIGAR with begin coordinates, traceback rows and `parasail_traceback_generic` text. Data: `parasail_library_oracle.jsonl.gz` (parasail 1.3.4: 2 141 calls over scalar / scan / striped / diag / blocked / banded, 8 - 64 bits and `_sat`, 128 and 256 bits; 130 matrices and matrix files), `parasail_cross_oracle.jsonl.gz` (1 092 NEON / AltiVec calls under qemu), `parasail_aligner_oracle.jsonl.gz` (635 command lines of `parasail_aligner` 2.6.2: stdout, stderr, exit status, files). Generators: `scripts/alignment/generate_parasail_library_oracle.py`, `generate_parasail_cross_oracle.py`.
- Unit tests in the same class: gzip input equals plain input; function-name grammar (accepted / refused names); argument refusals (`sg_flags` without end gaps, empty sequence, negative penalty, `nw_banded` without a band).
- `ParasailAlignToolTests` (`Seqeron.Mcp.Alignment.Tests`, 3): CIGAR and rows of a local and a global trace, saturation and `_sat`, `nw_banded`, `sg_flags` against the named variant, matrix file text, the SAMH line of the program.
- Not covered (values parasail does not define, F560): cells never written by saturated runs (the port gives 0), the uninitialised alias table of `-A`, out-of-bounds reads of the program (refused).

## B09 WP115b (F561 - F565): parasail SSW emulation, `parasail_stats`, the gzip reader; test run settings

- `ParasailLibrary_Oracle_Tests` (`Seqeron.Genomics.Tests`): `SswEmulation_EqualsParasailSsw` (1 300 recorded `parasail_ssw` / `parasail_ssw_init` + `parasail_ssw_profile` calls on AVX2, SSE4.1, SSE2, NEON and AltiVec; NULL results and the calls without a defined value included), `SswEmulation_CigarText_AndRefusals`, `StatsProgram_EqualsParasailStats` (1 050 command lines of `parasail_stats` 2.6.2, plain, gzip and damaged gzip), `SequenceStatistics_AreParasailsWelfordValues`, `Program_NulInsideSequence_ReadsZerosBehindIt`. Data: `parasail_ssw_oracle.jsonl.gz`, `parasail_stats_oracle.jsonl.gz`. Generators: `scripts/alignment/generate_parasail_ssw_oracle.py` (driver `parasail_driver.c`), `generate_parasail_stats_oracle.py`.
- `ParasailAlignToolTests` (`Seqeron.Mcp.Alignment.Tests`, +2): `parasail_ssw` values and NULL result, refusals; `parasail_stats_command` statistics and the message for a missing file.
- `TestRunSettingsTests` (`Seqeron.Genomics.Tests`, Architecture, 3): both run-settings files keep `AssemblySelectLimit` at its maximum and `Directory.Build.props` makes `Tests.runsettings` the default.
- Not covered (values parasail does not define): `parasail_ssw` calls with a position-specific matrix that read outside the query or the traceback table (the port refuses them; the oracle records them as `undefined`); bytes behind a NUL inside a sequence (the port reads zeros).

## Audit R15-12o2 (B09 WP112y, F577 - F579): the prompts of the EMBOSS programs, remainder

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`): the sets `emboss_prog_acdprompt_<family>.y` (807 rows) and `emboss_prog_acdreal_<family>.y` (605 rows) of the seven families, all equal in status, standard output, error stream and written files: replies on the standard input and the retry loop, bad command-line values in the order of the items (with and without `-auto`), range and expression warnings, `-sask`, output names, `-stdout`, `-odirectory`, reply defaults, `patmatmotifs` with PROSITE data, `newseq` without a name, items of the types no installed file of these programs declares, reordered ACD files (`acdInFileSave`). `Wp112yGroup_HasAtLeast200RowsAndFiveOfEveryProgram` holds the size of each group. Rows of `acdreal` need the installed EMBOSS and ignore themselves without it. Generator: `scripts/alignment/generate_emboss_prog_wp112y_oracle.py`.
- The reading of the data of types no ported program declares is covered by WP112y2 (below).

## WP112y2 (F580 - F583): data inputs and attributes of edited ACD files, one file named twice

- `EmbossPrograms_Oracle_Tests` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`): the sets `emboss_prog_acddata_<family>.y2`, `acdquery_<family>.y2`, `acdquals_<family>.y2` (families `sequenceformats`, `pairwise`, `motifs`) and `acdfiles_all.y2`; `Wp112y2Group_HasAtLeast200Rows` holds the size of each group. A row whose reference run dies by a fault must be refused. Generator: `scripts/alignment/generate_emboss_prog_wp112y2_oracle.py`.
- `EmbossEmma_Unit_Tests.OneNameForAlignmentAndDendrogram_TheDendrogramIsWrittenOverTheAlignment` (`Seqeron.Genomics.Emboss.ProgressiveAlignment.Tests`).
- The cancellation tests of the alignment assemblies use `AlignmentCancellation.OnPollSite` (F580).
- Not covered: a program that reads back its own report or text output (B09.md WP112y2 Leftover L1).

## WP112z (F591 - F598): values of ACD references, a directory as a data input, a program that reads its own output

- `EmbossPrograms_Oracle_Tests.Program_EqualsTheInstalledProgram_AllRows`: sets `acdvalues_all.z` (520), `acddir_all.z` (312), `acdback_all.z` (495); equal status, standard output, error stream and written files; a row on which the reference dies by a fault is refused.
- `EmbossPrograms_Oracle_Tests.Wp112zGroup_HasAtLeast200Rows` (`acdvalues`, `acddir`, `acdback`).
- Not covered (B09.md WP112z Leftovers): `regexp` items outside the pattern programs (R15-12t4), sequence inputs named by a wildcard (R15-12u), an edited ACD file without an item the program reads and a graph output named like the input (R15-12v).

## WP112z2 (F599 - F609): inputs as they are written, stopped runs, ACD files the library refuses or cannot satisfy

- `EmbossPrograms_Oracle_Tests.Program_EqualsTheInstalledProgram_AllRows`: sets `wildin_all.z2` (900), `datain_all.z2` (800), `outfail_all.z2` (711), `acdregexp_all.z2` (415), `acdmissing_all.z2` (510), `graphin_all.z2` (225, needs the installed font files), `acdparse_all.z2` (320); equal status, standard output, error stream and written files; a row on which the reference dies by a fault is refused.
- `EmbossPrograms_Oracle_Tests.Wp112z2Group_HasAtLeast200Rows` (`wildin`, `datain`, `outfail`, `acdregexp`, `acdmissing`, `acdparse`, `graphin`).
- `EmbossEmma_Oracle_Tests` (`Seqeron.Genomics.Emboss.ProgressiveAlignment.Tests`): `Emma_InputsAsTheyAreWritten_EqualTheInstalledProgram` (`emma.z2`, 260), `Emma_AcdFilesWithoutAnItem_EqualTheInstalledProgram` (`emma.z2acd`, 230), `Emma_RegexpItemOfAnAcdFile_EqualsTheInstalledProgram` (`emma.z2regexp`, 5: the share of `emma` of the regexp runs).
- `EmbossPcre_Oracle_Tests` moved to `Seqeron.Genomics.Emboss.SequenceFormats.Tests` with its two oracle sets (the port moved there).
- Not covered (B09.md WP112z2 Leftovers): a wildcard that matches more than one file (the order is that of the file system).

## WP113b (F610 - F614): the thread list of the PCRE DFA matcher, the backtracking matcher, `@name` of `showalign`

- `DfaMatcher_EqualsTheLibrary_AllRows` (`EmbossPcre_Oracle_Tests`, `Seqeron.Genomics.Emboss.SequenceFormats.Tests`; F610, F612): `emboss_pcre_dfa_oracle.tsv.gz`, 17 696 rows of `libepcre.so.7` (3 678 distinct patterns): verdict of the compiler (message and offset) and return value and result vector of `pcre_dfa_exec`, with repeated atomic / possessive groups (matches given twice), continuation bytes, look-behind with options, -16 / -17 / -19.
- `Engine_EqualsTheLibrary_AllRows` (same class; F611, F612): `emboss_pcre_oracle.tsv.gz`, 48 841 rows of `pcre_exec` with the 30-integer vector of AJAX.
- `Program_EqualsTheInstalledProgram_AllRows("preg.r13b" / "dreg.r13b")` (F610): 360 runs each of the installed programs with repeated atomic / possessive groups (`scripts/alignment/generate_emboss_prog_wp113b_oracle.py`); runs that die by a signal or never end must be refused.
- `EmbossProgramToolsTests.ShowAlign_RangeFiles_AreFilesOfTheCall` (`Seqeron.Mcp.EmbossPairwiseAlignment.Tests`; F613): `uppercase` / `highlight` as `@name` of `files`; a name that is not there is refused and no file of the machine is read.

## Audit R15-13c (B09 WP113c, F615 - F621): `dbtell -server` of a defined server

- `EmbossPrograms_Oracle_Tests.Program_EqualsTheInstalledProgram_AllRows("dbtell.server" / "dbtell.config" / "showdb.config")` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`; F615 - F618): 600 + 420 + 320 rows of the installed EMBOSS 6.6.0 with own `SERVER` blocks, site files, cache files of the user and of the installation's place, aliases, includes and damaged lines (`scripts/alignment/generate_emboss_prog_wp113c_oracle.py`); standard output, error stream, status and written files; runs that die by a signal or never end must be refused.
- `EmbossDbtellServer_Tests` (11; F615, F617, F619, F621): the installation files the caller supplies (and the refusal without them), the site file `emboss.default`, an installation without cache files, the output of a configuration or input command the caller supplies (and the refusal without it), the type `<null>` of a database without type.
- `EmbossDataProgramToolsTests.Dbtell_ReadsTheCacheFileOfAServer`, `DataTools_ReadTheConfigurationFileOfTheUser` (`Seqeron.Mcp.EmbossSequenceFormats.Tests`; F620): the parameters `server`, `files`, `installationFiles` of the MCP tools.


## Audit R15-13d (B09 WP113d, F622 - F627): catalogue queries against a user database of the catalogue's name

- `EmbossPrograms_Oracle_Tests.Program_EqualsTheInstalledProgram_AllRows("drfinddata.catalogue" / "dbtell.catalogue" / "seqret.catalogue")` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`; F622 - F625): 340 + 340 + 460 rows of the installed EMBOSS 6.6.0 with own ontology, catalogue, taxonomy and sequence data and their indexes, user definitions of `edam`, `edam_data`, `edam_format`, `drcat`, `taxon` (`scripts/alignment/generate_emboss_prog_wp113d_oracle.py`); standard output, error stream, status and written files; runs that die by a signal or never end must be refused.
- `EmbossCatalogueDatabase_Tests` (13; F623, F626): the files of the installation the caller supplies (a file and a wildcard), the refusal of a file that is not given, of the database methods whose entries a server holds and of an OBDA index.
- `scripts/docs/test_sync_mcp_tool_docs.py`, class `ServerOfTheFolder` (4; F627): a wrong or missing server name in a tool document is reported and rewritten.

## Audit R15-13g (B09 WP113f, F638 - F651): local, SQL and remote access methods, feature databases, address inputs

- `EmbossPrograms_Oracle_Tests.Program_EqualsTheInstalledProgram_AllRows("seqret.gcg" / "seqret.dbxgcg" / "seqret.blast" / "seqret.uri" / "seqret.sql" / "seqret.das" / "seqret.mart" / "seqret.ensembl" / "featreport.featdb" / "featcopy.featdb")` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`; F638 - F651): 3 933 rows of the installed EMBOSS 6.6.0 with own data, indexes built by `dbigcg` / `dbxgcg` / `dbiblast`, own MySQL, PostgreSQL, HTTP and FTP servers in private namespaces (`scripts/alignment/generate_emboss_prog_wp113f_oracle.py`). Standard output, error stream, status, written files and the requests (the replies are given to the port); a run that dies by a signal or never ends must be refused.
- `EmbossDbIndex_Oracle_Tests.MethodEmblcd_EqualsSeqretAndEntret_AllRows` (F651): 12 rows with index files cut inside their records appended to the 1 200 of `dbindex_emblcd` (`generate_dbindex_oracle.py`, METHOD `emblcdcut`).
- `EmbossProgramToolsTests.FeatureDatabases_AreReadThroughTheDefinitions_AsThePrograms` (`Seqeron.Mcp.EmbossFeatureTools.Tests`; F644): `featcopy`, `feattext`, `featmerge` with a DAS database and a `direct` database; a missing reply is named.

## Audit R15-13f (B09 WP113e, F629 - F637): databases whose entries a server or an OBDA index holds

- `EmbossPrograms_Oracle_Tests.Program_EqualsTheInstalledProgram_AllRows("seqret.servers" / "seqret.dataservers" / "seqret.obda" / "seqret.lists" / "seqret.svr")` (`Seqeron.Genomics.Emboss.SequenceFormats.Tests`; F629 - F637): 5 x 600 rows of the installed EMBOSS 6.6.0 against a local server in a private network namespace with own data (`scripts/alignment/generate_emboss_prog_wp113e_oracle.py`): the server methods and the sequences, the data inputs, OBDA indexes, the lists of files of an indexed database with files missing, `server:database` addresses. Standard output, error stream, status, written files and the set of addresses asked for (the replies are given to the port); a run that dies by a signal or never ends must be refused.
- `EmbossCatalogueDatabase_Tests` (F629): a request without a reply is refused with the address it asks for.
- MCP tool tests (8; F629, F636): the parameters `serverReplies` / `unknownHosts` of the five command tools and of `drfinddata`, a `server:database` address of the typed `seqret`; the expected texts are those of the installed programs.

## B09 WP116 (R15-16, F656 - F662): accuracy against a reference alignment

- `MsaAccuracy_Tests` (`Seqeron.Genomics.Tests`; F656): hand-counted counts and every measure (SP, modeler, SPFN, SPFP, both column scores, compression), pairing by name, gap characters and case, lower case as unaligned, NaN for empty denominators, invalid input; Q and TC of `muscle -qscore` on the 600 rows of `msa_qscore_oracle.tsv`.
- `BaliScore_Tests` (`Seqeron.Genomics.Tests`; F657): hand-counted SP / TC with an MSF reference and with XML core blocks, the `-v` listing, the column score of a core block, the reliable form with a SEQERR sequence, refusals. The comparison with the programs is pending (hand-off `R15-16-msa-scorers`).
- `AlignmentAccuracyPrograms_Oracle_Tests` (`Seqeron.Genomics.TCoffee.Tests`; F658 - F661): `aln_compare` 903 rows and `pc-*` 500 rows byte for byte (stdout, files, exit status); the refusals for behaviour without a defined value (digit / `?` in a form that must be reconciled, `>` inside a sequence line, a residue beyond the table of `-compare_mode column`, a library residue number beyond the length or negative).
- `AlignmentAccuracyToolTests` in `Seqeron.Mcp.Alignment.Tests` and `Seqeron.Mcp.MultipleAlignment.Tests` (F662): the seven tools with hand-counted results.

## B09 WP117 (F663 - F668): the refusals of the MAFFT port

- `SequenceAligner_MafftScriptPorts_Tests`: one case per group of `mafft_wp117_oracle.jsonl.gz` (6 258 runs of the installed `mafft` 7.505-1: standard output, standard error, exit status, files), plus the missing-program messages and the library call of `--blastpair`. A run that the port refuses for heap content passes only if the recorded program was killed.
- Updated expectations (the port now does what the program does): `SequenceAligner_MafftCompactTree` / `HybridPair` / `Merge` / `PartTree` / `Program` / `Rna` / `Seed` / `SingleSequence` / `Sp` / `Text` tests and `MafftCommandTests` (MCP).
- Open: see `docs/Validation/review-2026-09/B09.md`, "Leftovers (WP117)".
