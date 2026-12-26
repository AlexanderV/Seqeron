# Test Specification: ALIGN-STATS-001

**Test Unit ID:** ALIGN-STATS-001
**Area:** Alignment
**Algorithm:** Pairwise Alignment Statistics (Identity / Similarity / Gaps) and Alignment Formatting
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-18 (B09 re-validation)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Rice, Longden & Bleasby (2000), EMBOSS | 1 | https://doi.org/10.1016/S0168-9525(00)02024-2 | 2026-06-13 |
| 2 | EMBOSS needle docs (rel 6.6) | 3 | https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/needle.html | 2026-06-13 |
| 3 | EMBOSS Alignment Formats (markup legend) | 3 | https://emboss.sourceforge.net/docs/themes/AlignFormats.html | 2026-06-13 |
| 4 | NCBI BLAST QuickStart | 3 | https://www.ncbi.nlm.nih.gov/books/NBK1734/ | 2026-06-13 |
| 5 | pseqsid reference implementation | 3 | https://github.com/amaurypm/pseqsid | 2026-06-13 |
| 6 | EMBOSS 6.6 source `ajax/core/ajalign.c` (`alignConsStats`, `alignSim`) | 1 (reference implementation source) | https://raw.githubusercontent.com/kimrutherford/EMBOSS/master/ajax/core/ajalign.c | 2026-11-18 |
| 7 | EMBOSS `needle` / `water` 6.6.0 binaries + `EBLOSUM62` / `EPAM250` / `EDNAFULL` data files (Debian `emboss`) | 1 | run locally | 2026-11-18 |
| 8 | Biopython 1.88 `Bio.Align.Alignment.counts`, `substitution_matrices` | 1 | PyPI `biopython==1.88` | 2026-11-18 |

### 1.2 Key Evidence Points

1. Identity = identical columns / alignment Length × 100; Length **includes gap columns**. — EMBOSS needle docs (source 2).
2. Similarity = (identical + similar) columns / Length × 100; a non-identical column is "similar" iff its substitution score is **positive**. — EMBOSS needle (source 2), BLAST "positives" (source 4), pseqsid (source 5).
3. Gaps = gap columns / Length × 100; a gap column is one where either aligned character is `-`. — EMBOSS needle (source 2), BLAST gap definition (source 4).
4. Published worked example (HBA vs HBB, EBLOSUM62): Length 149, Identity 65/149 = 43.6%, Similarity 90/149 = 60.4%, Gaps 9/149 = 6.0%. — EMBOSS needle (source 2).
5. srspair markup (needle/water 6.6.0 binary + `alignSim`, sources 6-7): `|` identity, `:` similar (positive score), `.` aligned but not similar, space gap column. The AlignFormats page (source 3) differs (`:` > 1.0, `.` small positive, space mismatch); binary and source win.
6. Column similarity per `alignConsStats` (source 6): `M(x,y) > 0` and a positive self score of x or y; an identical pair with a non-positive own score (X/X in BLOSUM62, N/N in EDNAFULL) is an identity, not similar, markup space. First-row ambiguity residues give the markup quirk (R/A `.`, A/R `:`; X/P space, P/X `.`).
7. Gap openings = maximal `-` runs per row (BLAST tabular `gapopen`; Biopython `open_gaps`) — source 8.

### 1.3 Documented Corner Cases

- Gap columns are counted in the percentage denominator (Length). — source 2.
- Similarity% ≥ Identity% always (similar set ⊇ identical set). — sources 2, 5.
- DNA simple match/mismatch model (Mismatch < 0): no non-identical column is similar ⇒ Similarity equals Identity. — sources 2, 4 + model definition.

### 1.4 Known Failure Modes / Pitfalls

1. Using `(matches + mismatches)/Length` as Similarity is incorrect — that is the non-gap fraction, not the EMBOSS/BLAST similarity (which requires a positive substitution score). — sources 2, 4.
2. Excluding gap columns from the denominator inflates all percentages. — source 2.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CalculateStatistics(AlignmentResult, ScoringMatrix?)` | SequenceAligner | Canonical | scalar model; Identity/Similarity/Gaps/Positives/GapOpens per EMBOSS needle |
| `CalculateStatistics(AlignmentResult, SubstitutionMatrix)` | SequenceAligner | Canonical | residue-pair model (BLOSUM62/PAM250/EDNAFULL) |
| `FormatAlignment(AlignmentResult, int, ScoringMatrix?)` | SequenceAligner | Canonical | needle/water three-line markup, scalar model |
| `FormatAlignment(AlignmentResult, int, SubstitutionMatrix)` | SequenceAligner | Canonical | markup per EMBOSS alignConsStats |
| `SubstitutionMatrix.Blosum62/Pam250/EdnaFull` | AlignmentTypes | Data | cell-for-cell vs EMBOSS data files + Biopython |
| MCP `alignment_statistics`, `format_alignment` | AlignmentTools | Wrapper | delegate; `matrix`/`match`/`mismatch` parameters |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Matches + Mismatches + Gaps = AlignmentLength | Yes | Column classification partitions the alignment (sources 2, 4) |
| INV-2 | Identity% ≤ Similarity% ≤ 100% | Yes | Similar set ⊇ identical set (sources 2, 5) |
| INV-3 | Identity% + (Similarity−Identity)% + (mismatch-only)% + Gap% = 100% | Yes | Length-denominator partition (source 2) |
| INV-4 | Markup line length per block = sequence block length; chars ∈ {`|`,`:`,`.`,space} | Yes | srspair (sources 6-7) |
| INV-5 | GapOpens ≤ Gaps; = 0 iff Gaps = 0 | Yes | run definition |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | EMBOSS formula/denominator | Counts 65 id, 9 gaps over Length 149 (similar=90) reproduced as percentages | Identity 43.6%, Similarity 60.4%, Gap 6.0% (Within 1e-3) | EMBOSS needle worked example (source 2) |
| M2 | DNA SimpleDna similarity = identity | Aligned DNA, default SimpleDna scoring | Similarity == Identity; similar count == match count | sources 2,4 + Mismatch<0 |
| M3 | Positive-scoring mismatch ⇒ similar | Mismatch=+1 scoring, one non-identical column | Identity 75%, Similarity 100% | EMBOSS/BLAST/pseqsid similarity rule |
| M4 | Gap counting | Column with `-` counts as gap, not identity/mismatch | Gaps counted, excluded from matches/mismatches | source 2,4 |
| M5 | Exact counts hand alignment | 9-col DNA alignment (6 id,1 mm,2 gap) | Matches 6, Mismatches 1, Gaps 2, Length 9, Id 66.6̅%, Sim 66.6̅%, Gap 22.2̅% | Direct EMBOSS-formula derivation |
| M6 | FormatAlignment legend (identity/gap/mismatch) | SimpleDna DNA alignment with mismatch and gap | markup `|` for id, `.` for mismatch, space for gap (`ACG-T`/`ACATT` → `||. |`) | needle 6.6.0 (sources 6-7) |
| M7 | FormatAlignment similarity mark | Mismatch=+1 scoring, similar column | markup `:` at similar column | EMBOSS AlignFormats (source 3) |

| M8 | Published EMBOSS example, real BLOSUM62 | HBA/HBB needle rows | Length 149, Matches 65, Positives 90, Gaps 9, GapOpens 4; markup lines of blocks 1-3 equal needle's | EMBOSS needle docs + binary (sources 2, 7) |
| M9 | 301-alignment oracle | needle/water 6.6.0 header + markup, Biopython 1.88 counts, DNA / IUPAC DNA (EDNAFULL) / protein (BLOSUM62, PAM250 incl. B/Z/X) | Length, Identity, Similarity, Gaps, mismatches, GapOpens and markup line of every alignment equal | sources 6-8 (`TestData/Alignment/needle_water_stats.tsv`) |
| M10 | Identical pair with non-positive score | `AXK`/`AXR` BLOSUM62; Match=0 scalar | Positives 2 (X/X not similar); markup `\| :`; scalar Positives 0 | source 6 |
| M11 | First-row ambiguity quirk | EDNAFULL R/A, A/R, Y/C, C/Y, R/C, N/A, A/N; BLOSUM62 X/P, P/X, X/X | markup `.` `:` `.` `:` space space `.`; space `.` space | needle 6.6.0 binary |
| M12 | Case-insensitive; unequal rows | `acgt` = `ACGT`; rows of unequal length | same stats; `ArgumentException` | EMBOSS; contract |
| M13 | GapOpens | `AC--GT`/`AGTTGT` = 1; two-row runs; affine alignment with one long gap = 1 | counts of maximal runs | Biopython `open_gaps`, BLAST gapopen |
| M14 | Matrix tables | spot values + symmetry + alphabets; scalar presets (`BlastDna` 2/−3/−5/−2 = blastn defaults, `HighIdentityDna` match/mismatch = EDNAFULL ACGT) | published values | EMBOSS data files, Biopython, BLAST+ manual |
| M15 | MCP binding | `alignment_statistics(..., "blosum62")` = published example; scalar `mismatch = 1`; unknown matrix rejected; `format_alignment` with matrix `::.: |` | as listed | tool contract |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Empty alignment stats | AlignmentResult.Empty | AlignmentStatistics.Empty (all 0) | documented empty handling |
| S2 | Empty alignment format | AlignmentResult.Empty | "" | documented empty handling |
| S3 | Null alignment | CalculateStatistics/FormatAlignment(null) | ArgumentNullException | input validation |
| S4 | Non-positive lineWidth | FormatAlignment(.., 0) and (.., -1) | ArgumentOutOfRangeException | input validation |
| S5 | Perfect identity | identical aligned sequences | Identity 100%, Similarity 100%, Gap 0% | trivial boundary |
| S6 | All gaps | every column has a `-` | Gaps == Length, Identity 0% | gap boundary |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Line wrapping | lineWidth smaller than alignment ⇒ multiple blocks | block count = ceil(Length/lineWidth); each markup line correct length | INV-4 |
| C2 | Invariant property | Random-but-deterministic alignment columns | INV-1, INV-2, INV-3 hold | property-based |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- Searched `tests/Seqeron/Seqeron.Genomics.Tests/` for `SequenceAligner*`: existing files cover GlobalAlign, LocalAlign, SemiGlobalAlign, MultipleAlign and a legacy `SequenceAlignerTests.cs`. No dedicated test file for `CalculateStatistics` / `FormatAlignment`.
- `grep` for `CalculateStatistics`/`FormatAlignment` in test tree: only incidental usage in the legacy file (no exact evidence-based assertions on Similarity semantics).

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
| S1 | ❌ Missing | new |
| S2 | ❌ Missing | new |
| S3 | ❌ Missing | new |
| S4 | ❌ Missing | new |
| S5 | ❌ Missing | new |
| S6 | ❌ Missing | new |
| C1 | ❌ Missing | new |
| C2 | ❌ Missing | new |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/SequenceAligner_CalculateStatistics_Tests.cs` — all ALIGN-STATS-001 cases (both methods, one canonical file per unit).
- **Remove:** nothing; legacy `SequenceAlignerTests.cs` is out of scope for this unit and untouched.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `Unit/Alignment/SequenceAligner_CalculateStatistics_Tests.cs` | Canonical (ALIGN-STATS-001) | 69 (incl. TestCase rows) |
| `Seqeron.Mcp.Alignment.Tests/AlignmentStatisticsTests.cs`, `FormatAlignmentTests.cs` | MCP binding | see file |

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
| 13 | S6 | ❌ Missing | Implemented | ✅ Done |
| 14 | C1 | ❌ Missing | Implemented | ✅ Done |
| 15 | C2 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 15
**✅ Done:** 15 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | CalculateStatistics_EmbossExample_MatchesPublishedPercentages |
| M2 | ✅ Covered | CalculateStatistics_SimpleDna_SimilarityEqualsIdentity |
| M3 | ✅ Covered | CalculateStatistics_PositiveScoringMismatch_SimilarityExceedsIdentity |
| M4 | ✅ Covered | CalculateStatistics_GapColumns_CountedAsGaps |
| M5 | ✅ Covered | CalculateStatistics_HandAlignment_ExactCountsAndPercentages |
| M6 | ✅ Covered | FormatAlignment_SimpleDna_UsesIdentityAndGapLegend |
| M7 | ✅ Covered | FormatAlignment_PositiveScoringMismatch_UsesSimilarityMark |
| S1 | ✅ Covered | CalculateStatistics_EmptyAlignment_ReturnsEmpty |
| S2 | ✅ Covered | FormatAlignment_EmptyAlignment_ReturnsEmptyString |
| S3 | ✅ Covered | CalculateStatistics_Null_Throws / FormatAlignment_Null_Throws |
| S4 | ✅ Covered | FormatAlignment_NonPositiveLineWidth_Throws |
| S5 | ✅ Covered | CalculateStatistics_PerfectIdentity_HundredPercent |
| S6 | ✅ Covered | CalculateStatistics_AllGaps_GapsEqualLength |
| C1 | ✅ Covered | FormatAlignment_NarrowLineWidth_WrapsIntoBlocks |
| C2 | ✅ Covered | CalculateStatistics_Invariants_Hold |
| M8 | ✅ Covered | CalculateStatistics_EmbossHbaHbb_Blosum62_ReproducesPublishedExample / FormatAlignment_EmbossHbaHbb_Blosum62_MatchesNeedleMarkupLine |
| M9 | ✅ Covered | CalculateStatistics_And_FormatAlignment_MatchEmbossAndBiopython_OnOracleTable |
| M10 | ✅ Covered | CalculateStatistics_IdenticalPairWithNonPositiveScore_IsNotSimilar / FormatAlignment_IdenticalPairWithNonPositiveScore_IsBlank |
| M11 | ✅ Covered | FormatAlignment_EdnaFull_FirstRowAmbiguityCode_FollowsEmbossQuirk / FormatAlignment_Blosum62_FirstRowX_FollowsEmbossQuirk |
| M12 | ✅ Covered | CalculateStatistics_LowerCaseRows_AreCaseInsensitive / CalculateStatistics_And_FormatAlignment_UnequalRows_Throw |
| M13 | ✅ Covered | gap-open tests incl. CalculateStatistics_OnAffineGlobalAlignment_SingleLongGap_OneOpening |
| M14 | ✅ Covered | Blosum62/Pam250/EdnaFull_PublishedValues, SubstitutionMatrix_Tables_AreSymmetric_AndRejectUnknownSymbols, ScalarPresets_MatchPublishedMatchMismatch |
| M15 | ✅ Covered | AlignmentStatisticsTests (Blosum62 example, scalar, case/unknown matrix), FormatAlignmentTests (matrix marks) |

---

## 6. Assumption Register

**Total assumptions:** 0 (the former assumption "srspair `.` tier unreachable / collapses to `:`" was wrong: needle 6.6.0 writes `.` for every aligned non-similar column and the identity/similar marks depend on self scores; implemented per `alignConsStats`).

---

## 7. Open Questions / Decisions

1. The pre-existing implementation computed Similarity as `(matches+mismatches)/Length` (corrected 2026-06 to the positive-score rule).
2. B09 re-validation (2026-11-18): oracle-confirmed defects fixed — case-sensitive comparison (F11), unequal rows accepted (F12), no gap-opening / positives output (F13), no residue-pair similarity and a markup that differed from needle (F14). Decision: markup follows the needle 6.6.0 binary/source rather than the AlignFormats web page where they differ; the first-row-ambiguity quirk is reproduced (documented, tested) because the unit's contract is EMBOSS parity.

## 2026-11 audit round 1 addition (A1-9, B09 F42/F43): BLAST integer percentages and multiple-alignment statistics

- `SequenceAligner_BlastStatistics_Tests` (BLAST+ 2.12.0 blastn/blastp, `TestData/Alignment/blast_stats_oracle.tsv`, 320 best HSPs: counts, `BlastPositives`, integer percentages, `pident` text, report line; `GetPercentMatch` table incl. the 99-not-100 cap).
- `MultipleAlignmentStatistics_Tests` (`TestData/Alignment/msa_stats_oracle.tsv`: EMBOSS infoalign 6.6.0 3 268 per-row records with explicit/consensus reference, distmat 6.6.0 600 matrices (uncorrected and Jukes-Cantor, gap weights 0 / 0.5), ClustalW 2.1 conservation lines (151 DNA/protein MSAs), Biopython `DistanceCalculator('identity')` 77 matrices) and `Seqeron.Mcp.Analysis.Tests.MultipleAlignmentStatisticsToolTests`; generator `scripts/alignment/generate_msa_stats_oracle.py`.
- `MultipleAlignmentStatistics_Distmat_Tests` (`TestData/Alignment/distmat_oracle.tsv`: EMBOSS distmat 6.6.0, 1 100 random alignments, `-nucmethod` 0-5 / `-protmethod` 0-2, `-gapweight`, `-ambiguous`, `-position` 123/12/1/2/3, `-calculatea`, `-parametera`; printed strings equal, nan/inf as printed, the program's rejections = `ArgumentException`, its non-termination = `NotSupportedException`; generator `scripts/alignment/generate_distmat_oracle.py`), `SubstitutionMatrix_Registry_Tests` (`TestData/Alignment/emboss_matrices_oracle.tsv`: the 70 matrices of the EMBOSS 6.6.0 data directory cell for cell + NCBI aliases vs Biopython 1.88; `scripts/alignment/generate_emboss_matrices.py`) and the MCP `alignment_distance_matrix` tests (audit A2-15, F90).

## Audit A3-13c (B09 F148): showalign

| ID | Test | Oracle / what | Verdict |
|---|---|---|---|
| A3-13c | `ShowAlign_EqualsShowalign_AllCases`, `WorkedValues_RunOnTheBinary`, `Validation` | 600 showalign 6.6.0 texts (`showalign_oracle.jsonl`): every `-show` / `-order` / `-refseq` / `-bottom` / `-similarcase` / width / margin / uppercase / matrix / consensus option, nucleotide and protein, lower case, gaps, ragged rows | as specified |

## Audit A4-3 (B09 F153): EMBOSS reader - gap characters and other non-letters

`EmbossGapCharacters_Oracle_Tests` (`emboss_gap_oracle.tsv`, `generate_emboss_gap_oracle.py`): showalign (240 alignments) - the installed EMBOSS 6.6.0 `showalign` on inputs that contain `- . ~ ? # + _`, digits, blanks, punctuation, `*` and non-ASCII letters equal `MultipleAlignmentDisplay.ShowAlign` (alignment reader: `. ~ -` gaps, `? # +` unknown residue, other non-letters dropped) on every row, and the result of the cleaned input equals the result of the input. The reader rule (one shared `EmbossSequenceReader.Clean` / `CleanGapped`, Infrastructure): only `A-Z a-z *` survive in a plain sequence (`ajseqread.c seqAppend` + `ajseqtype.c ajSeqTypeCheckIn` + `ajstr.c ajStrRemoveGap`); coordinates and lengths count the cleaned sequence. Also `Clean_KeepsLettersAndStar_AndDropsEveryOtherCharacter` (all 256 code points) and `IsNucleotide_IsTheAjSeqIsNucRule_OfEveryPort`.

## Audit A4-1 (B09 F157): cancellation

`SequenceAligner_Cancellation_Tests` (`PreCancelled_A4_1_...`, one `CancelledWhileRunning_...` test per class) and the MCP `CancellationTokenTests` / `EmbossProgramToolsTests`: `MultipleAlignmentDisplay.ShowAlign` poll the ambient token (a mid-run cancel stops with `OperationCanceledException` inside the named poll) and the MCP tool takes the request token.

## Audit A4-9 (B09 F164): showalign -sbegin / -send

| ID | Test | Locks |
|---|---|---|
| A4-9 | `MultipleAlignmentDisplay_ShowAlign_Tests.ShowAlign_EqualsShowalign_WithSbeginAndSend`, `ShowAlign_SequenceRange_WorkedValues` | 400 rows (`showalign_range_oracle.jsonl`): positive, negative, beyond-the-alignment and reversed ranges; the worked values of the 18-column example |

## WP42 additions (A5-7)
- distmat with the sequence qualifiers (180 rows): the range is ignored, `-sreverse` reverse-complements every row of a nucleotide set, `-sprotein` does not reach the set.

## Audit A3-13c2 (B09 F191): showalign -html / -highlight

| ID | Tests | Locks |
|---|---|---|
| A3-13c2 | `MultipleAlignmentDisplay_ShowAlign_Tests.ShowAlign_Html_EqualsShowalign_AllCases`, `EmbossRangeSpec_WorkedValues`; MCP `ShowAlign_Html_WrapsAndColoursAsShowalign` | 300 showalign 6.6.0 HTML texts (`showalign_html_oracle.jsonl`): `<pre>` wrapper, `<font color=...>` ranges (empty colour = red, nested tags of overlapping ranges, ranges beyond the alignment), the program's range syntax (`a-b`, `a:b`, `a..b`, `a+n`, the `3-5,7-9` text quirk, `@file`), the refused values (`0-9`, `9-3`, odd count) |

## Audit R14-7 (B09 F300): significance statistics

`AlignmentSignificance_Tests`: the bit score and the E-value of 2 283 BLAST+ 2.12.0 HSPs (protein: Spouge finite-size E-value; blastn: length-adjusted Karlin-Altschul) equal; the ungapped lambda / K / H of BLOSUM45 / 50 / 62 / 90 and PAM30 / 70 / 250 equal the first NCBI table row; blastn ungapped values; the NCBI worked example (-2 / 0 / 3: 0.330, 0.154) and the +-1 walk (ln 3, 1/3); tabulated BLOSUM62 11/1 = (0.267, 0.041, 0.14, 1.9, -30), blastn 2/-3 5/2, the gcd scaling; length adjustment 13 for 430 x 880; P-value without cancellation; `ForMatrix` refuses the EMBOSS BLOSUM80; the shuffle Z-score is reproducible and large for a shared 40-mer. MCP `LocalAlignSignificanceTests` / `LocalAlignZScoreTests`: significance of `local_align_affine` (BLOSUM62 11/1: bit score 103.219, E 1.24008e-33; blastn 2/-3 5/2: 132.031, 1.21e-34), dbLength scaling, linear row, water integer gap costs, refusals.

## Audit R14-13 (B09 F308): per-column conservation, SummaryInfo / PSSM, plotcon

`ConservationScores_Tests` (Shannon / JSD / property / relative entropy of seven columns against an independent implementation of the formulas of Capra and Singh (2007), the gap penalty, hand-derived BLOSUM62 sums of pairs, `WindowScore`, `SequenceWeights` of Henikoff and Henikoff, `ConservationProfile`, the extended members of `MsaColumnStatistics`); `AlignInfo_Tests` (`SummaryInfo` / `Pssm` of Biopython 1.79: the nucleotide, protein and pseudo-count cases of `Tests/test_AlignInfo.py` - 7.32029999423075, 133.061475107, 7.546, the printed PSSMs and the ic vector - the weighted replacement dictionary of the docstring derived column by column, hand-derived information content, the Biopython errors and their messages, the in-place `chars_to_ignore`); `EmbossPrograms_Oracle_Tests` rows of `plotcon` (400 runs of the installed program: every input format of seqset, ranges, EBLOSUM / EPAM / EDNA matrices, window sizes including 0 and negative, the graph devices that write text, the messages); MCP `PlotconToolTests`, `AlignInfoToolsTests`. **User-run oracle (6 199 calls):** `AlignInfo_Returned_Oracle_Tests` runs every call of the returned run of the real `Bio.Align.AlignInfo.SummaryInfo` of Biopython 1.79 (Python 3.9.25; 64 alignments: the three alignments of Biopython's own tests, one with sequence weights, 60 random nucleotide / protein alignments with gaps and weights; per alignment about 100 calls: `dumb_consensus` / `gap_consensus` with 5 thresholds x 2 ambiguity letters and `require_multiple`, `replacement_dictionary` with 5 letter sets and `skip_chars`, `pos_specific_score_matrix` with 6 `chars_to_ignore` values and axis sequences, `information_content` with complete / extended / reduced / empty expected-frequency tables, 3 log bases, 3 pseudo counts, ranges and bad arguments, `ic_vector`, `print_info_content`, `get_column`) on the port and requires every value (floats to the bit) and every exception (kind and message) to equal: 6 199 / 6 199 (128 calls with `chars_to_ignore` as a string: Python's `isinstance` check, not expressible with the typed API, the recorded `TypeError` asserted).


## B09 WP-M1 (F652, F653, F655): one blastp engine

| ID | Tests | Locks |
|---|---|---|
| WP-M1 | `BlastProteinSearch_UnificationRecords_Tests` | the points the two former blastp ports disagreed on, with BLAST+ 2.12.0 values: the preliminary cut-off at small E-values (a weak HSP, `-comp_based_stats` 0 and 2), the strict `-evalue` on the compressed lookup (word sizes 5 and 6), E-values of `blastp` and `tblastn` to 12 digits (ASN.1) |
| WP-M1 | `BlastProteinSearch_Tests`, `MetagenomicsAnalyzer_AmrFinder_Tests.BlastSearches_RejectInvalidSettings` | `-window_size -1` invalid, `2` accepted without hits; `-word_size 8` invalid (`NotSupportedException`), 4 accepted |
| WP-M1 | `SequenceAssembler_CutadaptOptionsReal_R27b_Tests` | a gzip test resource named with `.gz` is decompressed by `TestDataResource.OpenEndingWith` |
