# Test Specification: GENOMIC-MOTIFS-001

**Test Unit ID:** GENOMIC-MOTIFS-001
**Area:** Analysis
**Algorithm:** Known Motif Search (multi-pattern exact substring matching)
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-11-18 (B09 review: F18-F20)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Gusfield (1997) exact-matching definition via Tufts COMP 150GEN | 1 | https://www.cs.tufts.edu/comp/150GEN/classpages/exact.html | 2026-06-13 |
| 2 | Biopython `Bio.Seq` (`search`, `count_overlap`) reference impl | 3 | https://raw.githubusercontent.com/biopython/biopython/master/Bio/Seq.py | 2026-06-13 |
| 3 | Wikipedia "Restriction site" (EcoRI = GAATTC) | 4 | https://en.wikipedia.org/wiki/Restriction_site | 2026-06-13 |
| 4 | EMBOSS 6.6.0 `fuzznuc` (Debian `emboss`, run locally: `-pmismatch 0..3 -complement Y`); Python `re` lookahead / Hamming scan | 3 | `scripts/analysis/generate_known_motif_oracle.py` | 2026-11-18 |

### 1.2 Key Evidence Points

1. Exact matching = "find all occurrences of a pattern string P ... in a text string T"; the answer is the set of all start positions. — Source 1.
2. Occurrences include overlaps: P=aaa, T=aaaaa → 3 occurrences (positions 0,1,2). — Source 1.
3. Multi-motif search: Biopython `Seq.search` accepts a set of motifs and yields per-motif `(index, substring)` hits. — Source 2.
4. Overlapping count is correct: `Seq("AAAA").count_overlap("AA")` → 3 (vs non-overlap 2). — Source 2.
5. DNA is processed upper-cased. — Source 2.
6. EcoRI motif is `GAATTC` (length 6), a real biological motif. — Source 3.

### 1.3 Documented Corner Cases

- Overlapping occurrences must all be reported (Source 1).
- Absent pattern → empty occurrence set (Source 1).
- Multiple query motifs each map to their own position set (Source 2).
- Case normalization to uppercase (Source 2).

### 1.4 Known Failure Modes / Pitfalls

1. Non-overlapping (greedy skip-ahead) search under-reports occurrences of self-overlapping motifs — defect vs Source 1.
2. Returning positions in nondeterministic (DFS) order from the suffix tree breaks a stable public contract — positions must be sorted ascending.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `FindKnownMotifs(DnaSequence, IEnumerable<string>)` | GenomicAnalyzer | Canonical | Multi-motif exact search; returns dict motif → sorted 0-based positions (KMP scans below 128 queries, suffix tree from 128) |
| `FindKnownMotifHits(DnaSequence, IEnumerable<string>, bothStrands, allowIupac, maxMismatches)` | GenomicAnalyzer | Canonical (strand / IUPAC / Hamming budget) | `KnownMotifHit(Position, IsReverseStrand, Mismatches)`; fuzznuc-equivalent (`-pmismatch k`, A1-20) |
| `FindMotif(DnaSequence, string)` | GenomicAnalyzer | Wrapper | Delegates to `MotifFinder.FindExactMotif` (ascending) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every reported position p for motif m satisfies `T[p..p+|m|-1] == m` (0-based) | Yes | Source 1 (exact-matching definition) |
| INV-2 | All occurrences are reported, including overlapping ones | Yes | Source 1 (P=aaa/T=aaaaa→3); Source 2 (count_overlap) |
| INV-3 | Positions for each motif are sorted strictly ascending and distinct | Yes | Source 1 (set of positions) + stable-contract requirement |
| INV-4 | A motif with zero occurrences is absent from the result dictionary | Yes | Source 1 (empty set); Source 2 (per-motif hits only when found) |
| INV-5 | Result keys are upper-cased motif strings | Yes | Source 2 (uppercase processing) |
| INV-6 | `FindMotif` = `MotifFinder.FindExactMotif` = `str.find` scan, ascending (Rosalind SUBS `ATAT`/`GATATATGCATATACTT` → 1,3,9; the tree enumerates 1,9,3) | Yes | Source 1 + B05/B06 requests |
| INV-7 | Reverse hit at p ⇔ `T[p..p+n-1]` = (IUPAC) reverse complement of the motif, forward-strand coordinate; palindromes hit on both strands | Yes | Source 4 (2448-pair oracle) |
| INV-8 | IUPAC mode: window matches iff each base ∈ base set of the code; exact mode: IUPAC symbols literal (no hit) | Yes | Source 4 |
| INV-10 | `maxMismatches` = k: a window is a hit iff its Hamming distance (IUPAC mode: to the nearest concrete expansion; literal mode: every non-equal symbol) is ≤ k; `Mismatches` = that distance; raising k only adds hits; k = 0 = the exact search with `Mismatches` 0; a sequence shorter than the motif has no hit | Yes | Source 4 (6576-row mismatch oracle), A1-20 |
| INV-9 | KMP-scan route (< 128 queries) and suffix-tree route (≥ 128) return identical positions | Yes | `str.IndexOf` oracle |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Overlapping homopolymer | T=`AAAAA`, motifs={`AAA`} | `{ "AAA": [0,1,2] }` | Source 1 worked example (3 overlapping occurrences) |
| M2 | EcoRI biological motif | T=`GAATTCAAAGAATTC`, motifs={`GAATTC`} | `{ "GAATTC": [0,9] }` | Source 3 (EcoRI=GAATTC) + Source 1 (positions) |
| M3 | Multi-motif set, some absent | T=`ACGTACGTAA`, motifs={`ACGT`,`AA`,`TTT`} | `{ "ACGT":[0,4], "AA":[8] }` (TTT omitted) | Source 2 (per-motif hits, absent omitted) |
| M4 | Positions sorted ascending | T=`ACGTACGTAA`, motif `ACGT` | list is `[0,4]` strictly ascending | Source 1 (set) + INV-3 |
| M5 | Absent motif omitted | T=`ACGT`, motifs={`TTTT`} | empty dictionary | Source 1 (empty set); INV-4 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Empty motif set | motifs={} | empty dictionary | degenerate input |
| S2 | Lower/mixed-case motif normalized | T=`GAATTC`, motifs={`gaattc`} | `{ "GAATTC": [0] }` | Source 2 uppercase; key upper-cased (INV-5) |
| S3 | Empty/whitespace motif skipped | motifs={`""`} | empty dictionary | ASSUMPTION: empty-motif policy (Evidence Assumptions §1) |
| S4 | Single-char motif counts all positions | T=`AAAAA`, motifs={`A`} | `{ "A":[0,1,2,3,4] }` | overlap rule boundary (Source 1) |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Duplicate motif in input | motifs={`AA`,`aa`} normalize to same key | one `AA` entry, positions correct | dedup via dict key |
| O1 | fuzznuc oracle, both strands + IUPAC | 2448 (sequence, pattern) pairs | `FindKnownMotifHits` = fuzznuc = Python `re` (816 forward / 776 reverse non-empty) | Source 4 (INV-7, INV-8) |
| O2 | Exact mode on the oracle rows | same rows | `FindMotif`, `FindKnownMotifs`, exact hits = oracle; IUPAC patterns literal → empty | INV-6, INV-8 |
| O3 | Worked fuzznuc example | `GAATTCAAAGAATTCTTTATATAAAGTTCAAGAAC`: GAATTC both strands @0,9; TATAWAW fwd 17 / rev 16 | exact | Source 4 |
| O4 | Ascending + Rosalind SUBS | `ATAT` in `GATATATGCATATACTT` | `[1,3,9]` (tree order 1,9,3) | INV-6 |
| O5 | Null contract | null sequence → `ArgumentNullException`; invalid IUPAC symbol in IUPAC mode → `ArgumentException` | | |
| O8 | fuzznuc mismatch oracle (A1-20) | 6576 (sequence, pattern, k) rows, k = 1..3, 20 patterns, both strands | `FindKnownMotifHits(maxMismatches)` = fuzznuc positions + `*mismatch n` counts = Python Hamming scan | INV-10 |
| O9 | fuzznuc worked examples | GAATTC k=1, RAATTC k=2 (IUPAC), AACCGT k=1 (reverse hit with own count) | exact positions / distances per strand | INV-10 |
| O10 | `ApproximateMatcher.FindWithMismatches(iupacPattern: true)` | IUPAC pattern distance, sequence N always a mismatch, invalid code → `ArgumentException`, flag false / ACGT pattern = literal overloads (100 random cases) | | INV-10 |
| O6 | Engine routes | 6 motifs (scan) vs 206 motifs (tree) vs 70 motifs × 2 strands | identical to `str.IndexOf` | INV-9 |
| O7 | Large input | 3 Mbp, single motif | `str.IndexOf`-equal, < 20 s (no suffix-tree build) | complexity |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- Searched `tests/Seqeron/Seqeron.Genomics.Tests/` for `FindKnownMotifs`. No existing test file/cases for this method. Canonical file `GenomicAnalyzer_FindKnownMotifs_Tests.cs` will be created.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new unit |
| M2 | ❌ Missing | new unit |
| M3 | ❌ Missing | new unit |
| M4 | ❌ Missing | new unit |
| M5 | ❌ Missing | new unit |
| S1 | ❌ Missing | new unit |
| S2 | ❌ Missing | new unit |
| S3 | ❌ Missing | new unit |
| S4 | ❌ Missing | new unit |
| C1 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/GenomicAnalyzer_FindKnownMotifs_Tests.cs` — all cases above.
- **Remove:** none (no prior tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| GenomicAnalyzer_FindKnownMotifs_Tests.cs | Canonical | 10 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented overlapping homopolymer test | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented EcoRI test | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented multi-motif set test | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented sorted-ascending test | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented absent-motif test | ✅ Done |
| 6 | S1 | ❌ Missing | Implemented empty-set test | ✅ Done |
| 7 | S2 | ❌ Missing | Implemented case-normalization test | ✅ Done |
| 8 | S3 | ❌ Missing | Implemented empty-motif-skipped test | ✅ Done |
| 9 | S4 | ❌ Missing | Implemented single-char overlap test | ✅ Done |
| 10 | C1 | ❌ Missing | Implemented duplicate-motif dedup test | ✅ Done |

**Total items:** 10 (+ O1-O7 added in the B09 review, all ✅ in `GenomicAnalyzer_KnownMotifs_Oracle_Tests.cs`)
**✅ Done:** 10 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ Covered | FindKnownMotifs_OverlappingMotif_ReportsAllStarts |
| M2 | ✅ Covered | FindKnownMotifs_EcoRIMotif_FindsAllSites |
| M3 | ✅ Covered | FindKnownMotifs_MotifSet_ReturnsPerMotifPositions |
| M4 | ✅ Covered | FindKnownMotifs_Positions_AreSortedAscending |
| M5 | ✅ Covered | FindKnownMotifs_AbsentMotif_OmittedFromResult |
| S1 | ✅ Covered | FindKnownMotifs_EmptyMotifSet_ReturnsEmpty |
| S2 | ✅ Covered | FindKnownMotifs_LowercaseMotif_NormalizedAndMatched |
| S3 | ✅ Covered | FindKnownMotifs_EmptyMotif_Skipped |
| S4 | ✅ Covered | FindKnownMotifs_SingleCharMotif_ReportsEveryPosition |
| C1 | ✅ Covered | FindKnownMotifs_DuplicateMotifKeys_Deduplicated |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Empty/whitespace motif contributes no result entry (repository policy, mirrors `FindMotif`) | S3 |
| 2 | Result key is the upper-cased motif (Biopython case handling) | S2, C1, INV-5 |

---

## 7. Open Questions / Decisions

1. Existing `FindKnownMotifs` returned suffix-tree DFS-order (unsorted) positions and did not skip empty motifs — corrected to sorted ascending + empty-motif skip to satisfy INV-3 and the empty-motif policy. Decision recorded in algorithm doc §5.2.
2. (B09 review 2026-11-18) The unit has no built-in motif catalogue (TATA box, Kozak, … live in `MotifFinder.FindRegulatoryElements`, MOTIF-REGULATORY-001); the motif set is caller-supplied. `GenomicAnalyzer.FindMotif` duplicated `MotifFinder.FindExactMotif` and returned suffix-tree (DFS) order — now delegates (ascending). Degenerate (IUPAC) motifs and reverse-strand search, previously "not implemented", are provided by `FindKnownMotifHits` (fuzznuc-equivalent); mismatch-tolerant search was added by A1-20 (`maxMismatches`, canonical `ApproximateMatcher`).

---

## 2026-11 audit round 2 (A2-40, B09 F86): cancellation

`FindKnownMotifHits(..., maxMismatches, CancellationToken)` polls before every (motif, strand) search and inside the Hamming scan; same tests as GENOMIC-COMMON-001.

## Round 2 additions (audit A2-32 / A2-35, F96 / F99)

| Id | Test | Requirement |
|----|------|-------------|
| M-A2-32a | `FindPatternHits_BothStrands_MatchesFuzznuc_AllRows`, `FindPatternHits_ForwardOnly_AndDnaSequenceOverload` | 3300 fuzznuc rows (classes, exclusions, repeats, ranges, anchors, mismatches, both strands) |
| M-A2-32b | `Range_ReportsEveryMatchingWindow`, `RangeWithMismatches_ExtraRepeatsMustMatchExactly`, `Anchors_FollowTheStrand`, `StartAnchoredExactRange_ReturnsOnlyTheLongestMatchAtTheAnchor`, `ClassesExclusionsAndRepeats` | values run on the binary by hand |
| S-A2-32 | `Parse_AcceptsTheDocumentedLanguage`, `Parse_RejectsWhatTheLanguageDoesNotDefine`, `Parse_NormalisesAndExpands`, `ReverseComplement_ReversesElementsComplementsSetsAndSwapsAnchors`, `ParsePatternFile_PlainAndFasta`, `NamedPatterns_AndValidation` | grammar, expansion, strands, pattern files |
| M-A2-35 | `FindKnownMotifHits_String_MatchesBruteForce_OnNSequences`, `FindMotifAndKnownMotifs_String_AreTheDnaSequenceResults_OnAcgt_AndSkipNWindows`, `StringSequences_WithN_NeverMatchNonAcgt` | string overloads: N never matches, costs a mismatch |

| A3-12a | `FindProteinPatternHits_EqualsFuzzpro_AllRows` | 900 fuzzpro 6.6.0 rows (`fuzzpro_oracle.tsv`): letters, x, B / Z / J, classes, exclusions, repeats, ranges, anchors, lower case, X / B / Z / U / J / O / * in the sequence, 57 rejected patterns | hits equal as lists; rejected patterns throw `ArgumentException` | A3-12 |
| A3-12b | `FindTranslatedPatternHits_EqualsFuzztran_AllRows`, `ReverseFrameHit_LocatesTheCodonsOnTheForwardStrand` | 760 fuzztran 6.6.0 rows (`fuzztran_oracle.tsv`): frames 1 2 3 F -1 -2 -3 R 6, tables 0-11 | frame / protein coordinates / translation equal; forward-frame printed coordinates equal | A3-12 |
| A3-12c | `ProteinPattern_Parser_Letters_Anchors_AndErrors` | the grammar, B / Z / J, trailing `*`, anchors with ranges, 17 invalid spellings | as specified | A3-12 |
| A3-12a-seq | `FindPatternHits_SequenceAmbiguity_MatchesFuzznuc_AllRows`, `WorkedValues_RunOnTheBinary`, `Default_KeepsTheLiteralContract_AmbiguityMatchesNothing`, `NamedPatterns_AndParsedPattern_TakeTheOption`, `ExpandPaths_KeepTheKindOfEachElement` | 1 350 fuzznuc 6.6.0 rows with IUPAC letters, U, X in the sequence (`fuzznuc_iupac_sequence_oracle.tsv`): letters match symbols whose base set lies within theirs, N everything, classes plain bases, exclusions everything not listed, reverse strand = IUPAC reverse complement | as specified | A3-12a |

## Audit A4-3 (B09 F153): EMBOSS reader - gap characters and other non-letters

`EmbossGapCharacters_Oracle_Tests` (`emboss_gap_oracle.tsv`, `generate_emboss_gap_oracle.py`): fuzznuc (240), fuzzpro (240) and fuzztran (240; hit coordinates and the sequence length of the GFF header count the cleaned sequence) - the installed EMBOSS 6.6.0 `fuzznuc, fuzzpro, fuzztran` on inputs that contain `- . ~ ? # + _`, digits, blanks, punctuation, `*` and non-ASCII letters equal `FindPatternHits` (string overloads), `FindProteinPatternHits`, `FindTranslatedPatternHits` on every row, and the result of the cleaned input equals the result of the input. The reader rule (one shared `EmbossSequenceReader.Clean` / `CleanGapped`, Infrastructure): only `A-Z a-z *` survive in a plain sequence (`ajseqread.c seqAppend` + `ajseqtype.c ajSeqTypeCheckIn` + `ajstr.c ajStrRemoveGap`); coordinates and lengths count the cleaned sequence. Also `Clean_KeepsLettersAndStar_AndDropsEveryOtherCharacter` (all 256 code points) and `IsNucleotide_IsTheAjSeqIsNucRule_OfEveryPort`.

## Audit A4-1 (B09 F157): cancellation

`SequenceAligner_Cancellation_Tests` (`PreCancelled_A4_1_...`, one `CancelledWhileRunning_...` test per class) and the MCP `CancellationTokenTests` / `EmbossProgramToolsTests`: `FindTranslatedPatternHits`, `FindProteinPatternHits` poll the ambient token (a mid-run cancel stops with `OperationCanceledException` inside the named poll) and the MCP tool takes the request token.

## WP42 additions (A5-7 / A5-8)
- `EmbossSequenceQualifiers_Oracle_Tests` (16 programs x 180 qualifier rows, parser / reader unit tests) and `EmbossReport_Oracle_Tests` (5 programs x gff / excel x 120 runs); `EmbossSeqOptsProducer` is the shared evaluator of the qualifier rows.

## WP43 additions (A6-2 / A6-4 / A6-10)
- `fuzznuc` / `fuzzpro` / `fuzztran`: the qualifier TEXT resolves like the ACD library (`EmbossAcdCommandLine_Oracle_Tests`, `EmbossSequenceQualifiersText_Oracle_Tests`: 130 + 40 rows each; `fuzznuc -sbegin1 5`, `-se` ambiguous); `EmbossNullContract_Tests.Fuzztran_HitWithoutEmbossCoordinates_...`, `ReportWriter_RefusesAnUndefinedFormat_...`; the report mode of the MCP tools runs the search once (`EmbossReportSingleSearchTests`). The `-rformat gff` / `excel` rows (`EmbossReport_Oracle_Tests`, 120 runs per format) are WP42 (A5-8).

## WP51 additions (A5-8c3b / A5-8c3c: F216 - F220)
- `EmbossFuzznucRangeMismatch_Oracle_Tests.AllOptionalRangePatterns_ListTheEmptyHits_EqualsTheProgram` (`fuzznuc_optional_oracle.jsonl.gz`: 200 fuzznuc + 100 fuzzpro + 100 fuzztran whole excel reports with every element an optional range; `-pmismatch` 0 - 2, anchors, both strands).
- `EmbossDiffseq_Oracle_Tests.Diffseq_SequenceQualifiers_EqualTheProgram_AllRows` (`diffseq_qualifiers_oracle.jsonl.gz`: 260 runs with `-sbegin` / `-send` / `-sreverse` / `-slower` / `-supper` / `-snucleotide` / `-sprotein` of both inputs, 12 report formats, `-rusashow`) and `Diffseq_FeatureTableInputs_EqualTheProgram_AllRows` (`diffseq_features_oracle.jsonl.gz`: 420 runs on GenBank / EMBL entries with features: complement / join / order locations, qualifiers, `-sformat1`, ranges and reversal of the feature table); MCP `EmbossProgramToolsTests.Diffseq_SequenceQualifiers_AsTheProgram` / `Diffseq_GenbankAndEmblFeatures_AsTheProgram`.
- `Diffseq_FeatureTableInputs_EqualTheProgram_AllRows` is a `TestCase` over two oracles: `diffseq_features_oracle.jsonl.gz` and `diffseq_special_tags_oracle.jsonl.gz` (450 runs whose features carry qualifiers with a special validator: anticodon, bio_material, citation, codon, collection_date, compare, cons_splice, inference, lat_lon, mobile_element, ncRNA_class, PCR_primers, replace, rpt_unit*, transl_except, translation ...; bad values are notes, correctable ones corrected).
- `Diffseq_FeatureOutputFormats_EqualTheProgram_AllRows` (`diffseq_featout_oracle.jsonl.gz`: 500 runs with `-offormat4` / `-offormat5` of every output feature format, the `format::file` form, `-ofopenfile`, nucleotide and protein pairs; the report and every file written byte for byte); MCP `EmbossProgramToolsTests.Diffseq_FeatureOutputFormats_AsTheProgram`.


## Audit R14-3 (B09 F290): no suffix-tree build for one query

`GenomicAnalyzer_FindMotifIndex_Tests`: `FindMotif` / `MotifFinder.FindExactMotif` equal a brute-force scan (ascending, overlapping, case-insensitive; empty / longer / IUPAC-literal motifs) with and without a built tree; one query does not build the tree (`HasSuffixTree` stays false) and allocates < 30 MB on 1 Mbp (the tree: about 170 MB per Mbp); `ReleaseSuffixTree` frees a built tree and the next read rebuilds it.

R14-18 (F360, WP78): `ApproximateMatcher_PackedHamming_Tests` (the bit-parallel scan equals the character loop on 4 100 random cases; boundary lengths; cancellation).

## Audit R14-18b (B09 WP108, F400): IUPAC 0-mismatch scan on the packed engine, one motif validation

`ApproximateMatcher_PackedHamming_Tests` (4 new): `FindExactPositions_EqualsTheCharacterLoop_ForEveryPatternLength_AndAlphabet` (3 000 random cases, IUPAC `m > 16`, literal `m > 32`, non-ACGT text), `FindExactPositions_ValidatesTheIupacPattern_AndHandlesEmptyInput`, `FindExactPositions_ObservesCancellation_InEveryRoute`, `GenomicAnalyzer_IupacExactHits_EqualTheCharacterLoop_BothStrands` (300 cases). The `fuzznuc` oracle (`Seqeron.Genomics.Emboss.Motifs.Tests`, 87), `GenomicAnalyzer_KnownMotifs_Oracle_Tests` and the `MotifFinder` tests stay green without change of an expected value.
