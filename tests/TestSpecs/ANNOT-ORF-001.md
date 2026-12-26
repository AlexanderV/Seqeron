# Test Specification: ANNOT-ORF-001

**Test Unit ID:** ANNOT-ORF-001
**Area:** Annotation
**Algorithm:** ORF Detection
**Status:** Complete
**Last Updated:** 2026-12-03

---

## Scope

### Canonical Methods (Deep Testing)
| Method | Class | Priority |
|--------|-------|----------|
| `FindOrfs(dna, minLen, bothStrands, requireStart)` | GenomeAnnotator | Canonical |
| `FindLongestOrfsPerFrame(dna, bothStrands)` | GenomeAnnotator | Per-frame variant |
| `FindOrfs(dna, minLen, bothStrands, requireStart, GeneticCode?, startCodons)` | GenomeAnnotator | Canonical (public overload, B11 F61: any NCBI table, table-own or custom start set) |
| `FindLongestOrfsPerFrame(dna, bothStrands, GeneticCode?, startCodons)` | GenomeAnnotator | Per-frame variant (public overload, B11 F61) |

### Alternate/Wrapper Methods (Smoke Testing Only)
| Method | Class | Priority |
|--------|-------|----------|
| `FindOpenReadingFrames(seq, minLen)` | GenomicAnalyzer | Alternate (smoke) |
| `FindOrfs(dna, geneticCode, minLen, bothStrands)` | Translator | Wrapper (smoke) |
| `FindOrfs(sequence, OrfFindMode.TranslationStopToStop, ...)` | Translator (`Seqeron.Genomics.Emboss.OpenReadingFrames`, GPL) | EMBOSS getorf `-find 0` port; the oracle of the MIT scan behind `requireStart=false` (covered by `Translator_GetOrfModes_Tests`) |
| `OrfScanner.FindRegions(strand, geneticCode, isStart, nestedStarts, includeOpenEnded)` | OrfScanner (`Seqeron.Genomics.Core`, MIT) | Shared single-pass scan behind both modes of `GenomeAnnotator.FindOrfs`; start-to-stop = `nestedStarts: true` with the start set (getorf `-find 1`; the former `Translator.FindStartToStopOrfs` of B11 F41 was replaced by it in the B10 merge, WP97 F388) |

> **Delegation (B11 F41, 2026-12).** `GenomeAnnotator.FindOrfs` no longer has its own ORF scanner. It maps the records of the
> MIT scanner `OrfScanner.FindRegions` (Core; the getorf port itself is the GPL `Translator` of `Seqeron.Genomics.Emboss.OpenReadingFrames`, which an MIT
> assembly must not reference; its results are the oracle of the scan, `Translator_GetOrfModes_Tests`) (half-open forward coordinates, reverse strand `L - end`,
> protein with terminating `*`, order strand/frame/start): stop-to-stop = every sense codon a possible region start, the region still open at the strand end reported
> (`includeOpenEnded`, minimum 1 residue), start-to-stop = the ATG/GTG/TTG start set with nested in-frame starts, terminated ORFs only.
> The overload `FindOrfs(..., int translationTable)` (Prodigal tables, B11 F55) keeps table 11 as its default behaviour; since B11 F61 the public overloads `FindOrfs(..., GeneticCode?, startCodons)` / `FindLongestOrfsPerFrame(..., GeneticCode?, startCodons)` take any NCBI `GeneticCode` (its stops, translation and own initiation codons, or an explicit `startCodons` set); `null` keeps the standard code with the ATG/GTG/TTG set.

---

## Evidence Sources

| Source | Type | Key Information |
|--------|------|-----------------|
| Wikipedia (Open reading frame) | Encyclopedia | Definition, six-frame translation, start/stop codons |
| Rosalind ORF Problem | Educational | Problem definition, sample dataset with expected outputs |
| NCBI ORF Finder | Tool Reference | Parameters (minLength, genetic code, start codon options) |
| Deonier et al. (2005) | Textbook | MinLength 150 codons typical |
| Claverie (1997) | Paper | MinLength 100 codons typical |

---

## Test Requirements

### Must Tests (Evidence-Based)

| ID | Test Case | Evidence | Expected Result |
|----|-----------|----------|-----------------|
| M01 | Simple ORF (ATG...TAA) | Wikipedia, Rosalind | ORF detected with correct start/end |
| M02 | Empty sequence | Standard edge case | Return empty collection |
| M03 | No start codon (requireStart=true) | Algorithm definition | Return empty |
| M04 | No stop codon | Algorithm definition | Return empty (or truncated per impl) |
| M05 | Alternative start codons (GTG, TTG) | Wikipedia, NCBI | ORFs detected with GTG/TTG starts |
| M06 | Minimum length filtering | NCBI, Claverie | ORFs below minLength excluded |
| M07 | Six-frame search | Wikipedia, Rosalind | ORFs found in all 6 frames |
| M08 | Reverse complement strand | Rosalind | ORFs on reverse strand detected |
| M09 | Frame 1, 2, 3 distinction | Wikipedia | Each frame reported separately |
| M10 | Multiple ORFs in sequence | General | All qualifying ORFs returned |
| M11 | Overlapping ORFs (same frame) | General | Both ORFs reported |
| M12 | Rosalind sample dataset | Rosalind | All 4 expected proteins found |
| M13 | ORF invariant: starts with start codon | Algorithm invariant | All returned ORFs start with ATG/GTG/TTG |
| M14 | ORF invariant: ends with stop codon | Algorithm invariant | All returned ORFs end with TAA/TAG/TGA |
| M15 | ORF invariant: length divisible by 3 | Algorithm invariant | All ORF DNA lengths % 3 == 0 |
| M16 | FindLongestOrfsPerFrame: returns all 6 keys | Per-frame requirement | Keys 1,2,3,-1,-2,-3 present |
| M17 | FindLongestOrfsPerFrame: correct longest | Per-frame requirement | Returns longest ORF per frame |

### Should Tests (Important Coverage)

| ID | Test Case | Rationale | Expected Result |
|----|-----------|-----------|-----------------|
| S01 | Lowercase input handling | Usability | Case-insensitive detection |
| S02 | Mixed case input | Usability | Correctly parsed |
| S03 | Very long sequence (10kb+) | Performance | Completes in reasonable time |
| S04 | Sequence with N characters | Real data | Graceful handling |
| S05 | Nested ORFs (inner start within outer) | Algorithm behavior | Both reported if qualifying |

### Could Tests (Nice to Have)

| ID | Test Case | Rationale |
|----|-----------|-----------|
| C01 | Performance benchmark | Baseline recording |
| C02 | Alternative genetic codes | Bacterial code 11 — **done (B11 R4-1)**: `GenomeAnnotator_ORF_GeneticCode_Tests` (tables 1/4/11, table-own starts, custom start set, Rosalind sample ATG-only, MCP `translationTable` / `startCodons`) |

### Contract Tests added by B11 F41 (delegation)

| ID | Test Case | Evidence | Expected Result |
|----|-----------|----------|-----------------|
| M20 | Non-IUPAC character (`-`) in either mode, forward-only or both strands | `Translator` reads IUPAC nucleotides only | `ArgumentException` (4 cases) |
| M21 | RNA input (`U` read as `T`), both modes | Canonical engine normalisation | Result equals the DNA result (non-empty) |
| M22 | `OrfScanner.FindRegions` start-to-stop (the Emboss getorf port `Translator` as oracle): defaults / nested starts / custom start set / ambiguous start codon | getorf `-find 1` | Defaults == `-find 1`; nested starts `MMK`/`MK`; custom set honoured; ambiguous start throws |

---

## Audit of Existing Tests

### GenomeAnnotator_ORF_Tests.cs (Canonical — All Tests)
| Test | Spec ID | Status |
|------|---------|--------|
| FindOrfs_SimpleAtgTaaOrf_DetectsOrf | M01 | ✅ Strong |
| FindOrfs_EmptySequence_ReturnsEmpty | M02 | ✅ Strong |
| FindOrfs_NoStartCodon_RequireStart_ReturnsEmpty | M03 | ✅ Strong |
| FindOrfs_NoStopCodon_RequireStart_ReturnsEmpty | M04 | ✅ Strong |
| FindOrfs_AlternativeStartCodons_Detected (GTG, TTG) | M05 | ✅ Strong |
| FindOrfs_BelowMinLength_Excluded | M06 | ✅ Strong |
| FindOrfs_ExactlyMinLength_Included | M06b | ✅ Strong |
| FindOrfs_SixFrameSearch_FindsOrfsInMultipleFrames | M07 | ✅ Strong (single-sequence, exact frame assertions) |
| FindOrfs_ReverseStrand_FindsOrfs | M08 | ✅ Strong (exact count, protein) |
| FindOrfs_ForwardOnly_DoesNotSearchReverse | M08b | ✅ Strong |
| FindOrfs_FrameNumber_CorrectlyAssigned (0→1, 1→2, 2→3) | M09 | ✅ Strong (TestCase, exact frame + start) |
| FindOrfs_MultipleOrfs_AllReturned | M10 | ✅ Strong (exact count=2, positions) |
| FindOrfs_NestedOrfs_BothReportedIfQualifying | M11/S05 | ✅ Strong (exact count=2, positions, shared stop) |
| FindOrfs_RosalindDataset_FindsExpectedProteins | M12 | ✅ Strong |
| FindOrfs_Invariant_StartsWithStartCodon | M13 | ✅ Strong |
| FindOrfs_Invariant_EndsWithStopCodon | M14 | ✅ Strong |
| FindOrfs_Invariant_LengthDivisibleBy3 | M15 | ✅ Strong |
| FindLongestOrfsPerFrame_BothStrands_Returns6Keys | M16 | ✅ Strong |
| FindLongestOrfsPerFrame_ForwardOnly_Returns3Keys | M16b | ✅ Strong |
| FindLongestOrfsPerFrame_ReturnsLongestPerFrame | M17 | ✅ Strong |
| FindOrfs_LowercaseInput_HandledCorrectly | S01 | ✅ Strong (compared with uppercase) |
| FindOrfs_MixedCaseInput_HandledCorrectly | S02 | ✅ Strong (exact protein MKK) |
| FindOrfs_AllStopCodons_Recognized (TAA, TAG, TGA) | M14+ | ✅ Strong (supplements M14) |
| FindOrfs_VeryLongSequence_CompletesCorrectly | S03 | ✅ Strong (10kb+ sequence, exact ORF size) |
| FindOrfs_NInStartCodon_NotRecognizedAsStart | S04a | ✅ Strong |
| FindOrfs_NInStopCodon_NotRecognizedAsStop | S04b | ✅ Strong (exact count=1) |
| FindOrfs_NInCodingRegion_OrfContinues | S04c | ✅ Strong (exact count=1) |
| FindOrfs_VeryShortSequence_ReturnsEmpty | Edge | ✅ Strong |
| FindOrfs_OnlyStartCodon_ReturnsEmpty | Edge | ✅ Strong |
| FindOrfs_NullSequence_ReturnsEmpty | Edge | ✅ Strong |
| FindOrfs_AlternativeStartCodon_TranslatedAsInitiatorMethionine (GTG, TTG, gtg) | M05b | ✅ Strong (exact "MKKK*"; EMBOSS getorf -methionine, Biopython cds=True) |
| FindOrfs_RosalindDataset_ExactSixFrameSetMatchesBiopythonReference | M12b | ✅ Strong (exact 7-ORF set with coordinates, Biopython reference) |
| FindOrfs_NoStartRequired_ReportsLeadingAndTrailingStopToStopRegions | M18 | ✅ Strong (EMBOSS getorf -find 0) |
| FindOrfs_NoStartRequired_OneRegionPerStopDelimitedSegment | M19 | ✅ Strong (EMBOSS getorf -find 0; no duplicate sub-ORFs) |

### TranslatorTests.cs (Wrapper — 3 Smoke Tests)
| Test | Status |
|------|--------|
| FindOrfs_RespectMinLength_FindsSmallOrfs | ✅ Smoke (delegation) |
| FindOrfs_ForwardOnly_DoesNotSearchReverseStrand | ✅ Smoke (parameter forwarding) |
| FindOrfs_NullDna_ThrowsException | ✅ Smoke (error handling) |

### GenomicAnalyzerTests.cs (Alternate — 3 Smoke Tests)
| Test | Status |
|------|--------|
| FindOpenReadingFrames_SimpleOrf_FindsIt | ✅ Smoke |
| FindOpenReadingFrames_MultipleFrames_FindsAll | ✅ Smoke |
| FindOpenReadingFrames_NoOrf_ReturnsEmpty | ✅ Smoke |

---

## Consolidation Plan

### Completed ✅
- **Canonical Test File:** `GenomeAnnotator_ORF_Tests.cs` — 47 cases (30 `[Test]` + 17 `[TestCase]`), all with strong exact assertions
- **Genetic-code / start-codon tests (B11 R4-1, F61):** `GenomeAnnotator_ORF_GeneticCode_Tests.cs` — 9 tests (M27-M32: tables 1/4/11, table-own starts, custom start set, stop-to-stop and reverse strand under table 4, `FindLongestOrfsPerFrame`, Rosalind sample ATG-only, errors); plus the MCP `find_orfs` / `longest_orfs_per_frame` tests
- **Wrapper Smoke Tests:** TranslatorTests.cs trimmed to 3 smoke tests (removed 4 duplicates)
- **Alternate Smoke Tests:** GenomicAnalyzerTests.cs — 3 smoke tests kept as-is
- **Old tests:** ORF tests removed from GenomeAnnotatorTests.cs (consolidated into canonical file)
- **Typo fixed:** `FinitsOrfs` → `FindsOrfs`
- **All weak assertions strengthened:** `GreaterThan(0)` / `GreaterThanOrEqualTo` replaced with exact values
- **Missing test implemented:** S03 (10kb+ sequence)

---

## Deviations and Assumptions

No unsourced deviations. Documented intended behaviour changes of B11 F41: (1) any non-IUPAC character now always raises
`ArgumentException` (before: only when the bad codon reached translation / reverse complement, otherwise silently no ORF);
(2) RNA `U` is read as `T` (before: `AUG` was not a start). Oracle: 66,000 random cases vs an independent getorf/Biopython
reference, 0 mismatches (see `docs/Evidence/ANNOT-ORF-001-Evidence.md`).

| Item | Status | Evidence |
|------|--------|----------|
| N character handling | Resolved (F41) | IUPAC ambiguity codes (N, R, Y ...) are accepted: a codon containing one never matches a start or stop codon (NCBI C++ Toolkit `orf.cpp`; getorf translates it as X), so ORFs run through it. Tests S04a-c lock this. Characters outside IUPAC (`-`, `*`, digits, space, `X`) are an `ArgumentException` (M20), not "graceful" no-ORF. Old and new engines were byte-identical on 10,247 IUPAC-ambiguous cases. |
| Initiator translation | Resolved (2026-09) | Start-to-stop ORFs render the initiating codon as M (EMBOSS getorf `-methionine` default Y; Biopython `translate(cds=True)`). GTG/TTG ORFs previously began with V/L. |
| requireStartCodon = false | Resolved (2026-09) | Stop-to-stop regions per EMBOSS getorf `-find 0` (linear): leading and trailing segments reported, one region per segment, zero-sense-codon segments skipped. |
| Stop recognition / translation | Resolved (2026-09, F41 2026-12) | Uses canonical `GeneticCode.Standard.IsStopCodon` and `Translator.Translate` through the shared `OrfScanner.FindRegions` (Core) and `Translator.Translate`; local stop table and private ORF engine removed. Start set ATG/GTG/TTG = Prodigal `is_start()` for table 11. |
| ORF without stop codon | Resolved | Rosalind, NCBI ORF Finder, orfipy: standard ORF detection requires a stop codon. Our implementation returns empty when no stop codon is found (with `requireStartCodon=true`). |

### Contract Tests added by B11 R4-1 (genetic code / start-codon options)

| ID | Test Case | Evidence | Expected Result |
|----|-----------|----------|-----------------|
| M27 | `FindOrfs(..., geneticCode: null)` == default overload; Rosalind sample with `["ATG"]` | Rosalind ORF | 4 distinct proteins; 7 ORFs with ATG/GTG/TTG |
| M28 | Table 4, `ATGTGAAAATAA` | Biopython `translate(table=4, cds=True)` = `MWK` | `MWK*` (table 1: `M*`) |
| M29 | Code given -> table's own starts: CTG (table 1), ATT (table 11) | Biopython start sets | ORF `MK*`; GTG not a table-1 start; no code: ATG/GTG/TTG |
| M30 | `startCodons` override (`ATG`, `gtg`, `GUG`); invalid codon | `GenomeAnnotator.FindOrfs` (`OrfScanner.FindRegions`) | ORF set changes; `ArgumentException` |
| M31 | Stop-to-stop under table 4; reverse strand under table 4; `FindLongestOrfsPerFrame` with code/starts | getorf `-find 0` | code stops honoured; coordinates mapped |
| M32 | MCP `translationTable` / `startCodons`; unknown table 99 | tool contract | pass-through; `ArgumentException` |
