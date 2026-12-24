# Test Specification: PROTMOTIF-PROSITE-001

**Test Unit ID:** PROTMOTIF-PROSITE-001
**Area:** ProteinMotif
**Algorithm:** PROSITE Pattern Matching
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | PROSITE User Manual (PA line spec) | 2 | https://prosite.expasy.org/prosuser.html | 2026-02-12 |
| 2 | ScanProsite Documentation | 2 | https://prosite.expasy.org/scanprosite/scanprosite_doc.html | 2026-02-12 |
| 3 | Hulo et al. (2007) | 1 | https://doi.org/10.1093/nar/gkm977 | 2026-02-12 |
| 4 | De Castro et al. (2006) | 1 | https://doi.org/10.1093/nar/gkl124 | 2026-02-12 |
| 5 | PROSITE PS00001 entry | 2 | https://prosite.expasy.org/PS00001 | 2026-02-12 |
| 6 | PROSITE PS00028 entry | 2 | https://prosite.expasy.org/PS00028 | 2026-02-12 |
| 7 | ScanProsite P02787 vs PS00001 | 2 | ScanProsite JSON output | 2026-02-12 |

### 1.2 Key Evidence Points

1. PROSITE pattern syntax defines 10 elements: letters, x, [ABC], {ABC}, -, (n), (n,m), <, >, period — PROSITE User Manual §IV.E
2. Range (n,m) only valid with x, fixed (n) valid with any element — ScanProsite docs
3. Human Transferrin (P02787) has 2 N-glycosylation sites per ScanProsite — ScanProsite output
4. PS00028 zinc finger uses both variable ranges x(2,4) and x(3,5) — PROSITE PS00028

### 1.3 Documented Corner Cases

1. Empty pattern → empty output
2. Trailing period in data file patterns → should be stripped
3. `[G>]` C-terminus inside brackets (PS00267, PS00539) → converts to `(?:G|$)` alternation

### 1.4 Known Failure Modes / Pitfalls

1. Confusing PROSITE repetition with regex quantifiers — PROSITE `A(3)` → regex `A{3}`, not `A(3)`
2. Incorrect exclusion handling — `{P}` must become `[^P]` not `{P}` in regex

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `ConvertPrositeToRegex(prositePattern)` | ProteinMotifFinder | **Canonical** | Converts PROSITE notation to regex |
| `FindMotifByProsite(sequence, pattern, name)` | ProteinMotifFinder | **Canonical** | End-to-end PROSITE matching |
| `ReadPrositeEntries(reader)` | ProteinMotifFinder | **Canonical** | Entries of a `prosite.dat` text |
| `SelectPrositePatterns(entries, options)` | ProteinMotifFinder | **Canonical** | Entry selection (`-s`, `-p`) |
| `FindPrositeEntryMatches(sequence, entries, options)` | ProteinMotifFinder | **Canonical** | Scan against the entries (`ps_scan -r -d`) |
| `PrositeProfile.Parse(matrix)` | PrositeProfile | **Canonical** | Generalized profile from its `MA` lines |
| `FindMatches(sequence, options)`, `FindBestMatch(...)` | PrositeProfile | **Canonical** | Profile alignment (`pfscan`) |
| `LoadPrositeProfiles(...)`, `FindPrositeProfileMatches(...)` | ProteinMotifFinder | **Canonical** | Scan against the profile entries (`ps_scan -m -d`) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | ConvertPrositeToRegex("") == "" | Yes | Edge case |
| INV-2 | ConvertPrositeToRegex always produces valid .NET regex | Yes | Implementation requirement |
| INV-3 | FindMotifByProsite("", any) yields no matches | Yes | Edge case |
| INV-4 | FindMotifByProsite(any, "") yields no matches | Yes | Edge case |
| INV-5 | FindMotifByProsite is case-insensitive | Yes | Implementation spec |
| INV-6 | Match positions are 0-based inclusive [Start, End] | Yes | Implementation convention |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | ConvertProsite_SimpleLiteral | Convert `R-G-D` (PS00016) | `RGD` | PROSITE PS00016 |
| M2 | ConvertProsite_AnyAminoAcid | Convert `A-x-G` | `A.G` | PROSITE User Manual |
| M3 | ConvertProsite_ExactRepeat | Convert `x(3)-A` | `.{3}A` | PROSITE User Manual |
| M4 | ConvertProsite_RangeRepeat | Convert `A-x(2,4)-G` | `A.{2,4}G` | PROSITE User Manual |
| M5 | ConvertProsite_CharacterClass | Convert `[ST]-x-[RK]` (PS00005) | `[ST].[RK]` | PROSITE PS00005 |
| M6 | ConvertProsite_ExclusionClass | Convert `N-{P}-[ST]-{P}` (PS00001) | `N[^P][ST][^P]` | PROSITE PS00001 |
| M7 | ConvertProsite_NTerminus | Convert `<M-x-K` | `^M.K` | PROSITE User Manual |
| M8 | ConvertProsite_CTerminus | Convert `A-x-G>` | `A.G$` | PROSITE User Manual |
| M9 | ConvertProsite_ElementRepeat | Convert `[RK](2)-x-[ST]` (PS00004) | `[RK]{2}.[ST]` | PROSITE PS00004 |
| M10 | ConvertProsite_ComplexPS00028 | Convert full zinc finger pattern | `C.{2,4}C.{3}[LIVMFYWC].{8}H.{3,5}H` | PROSITE PS00028 |
| M11 | ConvertProsite_ComplexPS00008 | Convert N-myristoylation | `G[^EDRKHPFYW].{2}[STAGCN][^P]` | PROSITE PS00008 |
| M12 | ConvertProsite_ComplexPS00018 | Convert EF-hand pattern | Full expected regex | PROSITE PS00018 |
| M13 | ConvertProsite_EmptyInput | Convert empty string | Empty string | Edge case |
| M14 | ConvertProsite_TrailingPeriod | Convert `R-G-D.` | `RGD` | PROSITE User Manual |
| M14b | ConvertProsite_PeriodTerminates | Convert `R-G-D.A-B-C` | `RGD` | PROSITE User Manual |
| M15 | FindProsite_NGlycoMatch | Match PS00001 on `AANASAAANGTAAA` | 2 matches at positions 2 and 8 | Manual derivation from PS00001 |
| M16 | FindProsite_RGDMatch | Match `R-G-D` on `AAARGDAAA` | 1 match at position 3 | PS00016 |
| M17 | FindProsite_NoMatch | Match PS00001 on `AANPSAAA` | 0 matches | P at pos 3 violates {P} |
| M18 | FindProsite_EmptySequence | Match any pattern on empty | 0 matches | Edge case |
| M19 | FindProsite_EmptyPattern | Match empty pattern on any | 0 matches | Edge case |
| M20 | FindProsite_CaseInsensitive | Match PS00016 uppercase=lowercase | Same results | INV-5 |
| M21 | FindProsite_MultipleMatches | Match PS00005 on multi-site sequence | Multiple exact positions | PS00005 |
| M22 | ConvertProsite_CTermBrackets_PS00267 | Convert `F-[IVFY]-G-[LM]-M-[G>].` | `F[IVFY]G[LM]M(?:G\|$)` | PROSITE User Manual §IV.E, PS00267 |
| M22b | ConvertProsite_CTermBrackets_PS00539 | Convert `F-[GSTV]-P-R-L-[G>].` | `F[GSTV]PRL(?:G\|$)` | PROSITE User Manual §IV.E, PS00539 |
| M23 | FindProsite_CTermBrackets_MatchG | Match PS00267 with G at final pos | Match FVGLMG | PS00267 |
| M23b | FindProsite_CTermBrackets_MatchEnd | Match PS00267 at C-terminus | Match FVGLM | PS00267 (> branch) |
| M23c | FindProsite_CTermBrackets_NoMidMatch | PS00267 mid-sequence without G | 0 matches | PS00267 (rejects mid-seq) |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | FindProsite_RealProtein | Human Transferrin vs PS00001 | 2 matches | ScanProsite verified |
| S2 | FindProsite_NTerminalAnchor | `<M-x-K` matches only at start | Match at 0 only | PROSITE User Manual |
| S3 | FindProsite_CTerminalAnchor | `A-x-G>` matches only at end | Match at end only | PROSITE User Manual |
| S4 | FindProsite_MatchedSequence | Verify matched sequence string | Exact subsequence | Implementation contract |
| S5 | ConvertProsite_AminoAcidRepeat | Convert `L-x(6)-L` (PS00029) | `L.{6}L` (partial) | PS00029 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | FindProsite_ZincFingerComplex | Match PS00028 on synthetic | Match at expected position | Complex pattern |

### 4.4 ps_scan reference-semantics tests (2026-09 review)

Reference: ps_scan.pl `prositeToRegexp` + `scanPattern` (user-pattern mode `prositeToRegexp($pa,0,1)`, `scanPattern($re, uc $seq, 0, 0)`), from raw.githubusercontent.com/ebi-pf-team/interproscan/master/core/jms-implementation/support-mini-x86-32/bin/prosite/ps_scan.pl; ps_scan README (B/Z/X treatment).

| ID | Test | Expected (ps_scan) |
|----|------|--------------------|
| P1 | `ConvertPrositeToRegex_KleeneStar_TranslatedAsPsScan` | `<{C}*>` → `^[^C]*$`; `A-x*-C` → `A.*C` |
| P2 | `FindMotifByProsite_KleeneStar_MatchesPsScan` | `<{C}*>` on MKVLAAG → 1-7; MCKV → none; `A-x*-C` on AKKCAC → 1-6 only |
| P3 | `ConvertPrositeToRegex_UppercaseXAndClassWithX_AreWildcards` | `N-X-[ST]` → `N.[ST]`; `[xA]-G` → `.G` |
| P4 | `ConvertPrositeToRegex_AmbiguityMode_ReproducesPsScanBZExpansion` | `[NB][^P][ST][^P]`, `[NDB].[QEZ]`, `[^NDB]G`, `[DEBZ]{2}` |
| P5 | `FindMotifByProsite_SequenceAmbiguityCodes_MatchPsScan` | PS00001/BGTA → 1-4; `[DE](2)`/BZEQ → 1-2, 2-3; `B-x-Z`/NKEDGQ → 1-3, 4-6; `{B}-G`/DGNG → none |
| P6 | `FindMotifByProsite_SequenceX_OnlyMatchedByWildcardOrExclusion` | PS00001/NXTA → 1-4; XATA → none |
| P7 | `FindMotifByProsite_AmbiguityAlternatives_DoNotChangeScore` | Score/EValue equal to plain-regex scan |
| P8 | `ConvertPrositeToRegex_MalformedSyntax_Throws` | `?`, `+`, `(3)-A`, `A-(3)`, `x(2)(3)`, unterminated/empty brackets, bad ranges → FormatException |

### 4.5 Scan against a PROSITE data file (2026-12 review)

Reference: `ps_scan.pl` 1.91 run as a program on `TestData/Prosite/prosite_excerpt.dat` (four PROSITE 2026_04 entries with
attribution and four synthetic ones); oracle `tools/review/oracles/B14/prosite_database_ps_scan_oracle.py`.

| ID | Test | Expected |
|----|------|----------|
| D1 | `ReadPrositeEntries_Excerpt_ReturnsEntriesInFileOrder` | all fields of the 8 entries; header block skipped; multi-line `DE` / `PA` joined |
| D2 | `ReadPrositeEntries_WindowsLineEndings_GiveTheSameEntries`, `_NoEntries_ReturnsNothing`, `_OtherEntryType_IsKeptButNotScanned` | as named |
| D3 | `ReadPrositeEntries_Malformed_Throws` (7 cases) | `FormatException`: truncated, no `AC` / `ID` / `PA` / `MA`, no entry type |
| D4 | `FindPrositeEntryMatches_EqualsPsScan` (12 option sets × 7 sequences) | hit list of `ps_scan.pl` in its order |
| D5 | `FindPrositeEntryMatches_Hit_CarriesEntryIdentityAndPatternStatistics` | name = ID, pattern = accession, score and E-value of the pattern |
| D6 | `FindPrositeEntryMatches_UnknownAccession_ThrowsAtCallTime`, `_ProfileAccession_Throws` | `ArgumentException` (ps_scan stops with an error) |
| D7 | `FindPrositeEntryMatches_NoSequence_ReturnsNothing`, `_MalformedPattern_NamesTheEntry` | empty; `FormatException` with the accession |
| D8 | `SelectPrositePatterns_LeavesOutProfilesAndFlaggedEntries` | 7 patterns; 4 with `-s` |
| D9 | `ReadPrositeEntries_ProfileLines_AreKept` | `MA` and `PP` lines without line codes |

### 4.6 Generalized profiles (2026-12 review)

References, run as programs: `pfscan` 2.3 (pftools 3.2.12) and `ps_scan.pl` 1.91; oracles
`tools/review/oracles/B14/prosite_profile_pfscan_oracle.py` and `prosite_profile_ps_scan_oracle.py`. Data in `TestData/Prosite/`:
the two example profiles of the freely copyable syntax document, and 17 synthetic profiles with 61 sequences written by
`prosite_profile_test_data.py`. No PROSITE profile is stored.

| ID | Test | Expected |
|----|------|----------|
| G1 | `FindMatches_EqualsPfscan` (4 option sets × 2 profile sets) | matches of `pfscan`: raw and normalized score, level, sequence and profile positions, alignment |
| G2 | `FindBestMatch_EqualsPfscanA` | best alignment of every pair for which `pfscan -a` gives one (1038) |
| G3 | `FindBestMatch_PromoterLinker_ScoresAsTabulated` (15–21 bp) | linker scores 1, 6, 14, 6, 1, 1, 1 of Section 4.1 of the syntax document |
| G4 | `FindBestMatch_SeveralNormalizations_PriorityDecides`, `FindMatches_ScoreAtCutOff_FollowsSinglePrecisionOfPfscan`, `_MissingLevel_UsesTheNearest`, `_RawCutOff_ReplacesTheLevel` | cut-off and normalization rules of `pfscan` |
| G5 | `FindMatches_NoSequence_ReturnsNothing`, `FindBestMatch_NoPossibleAlignment_IsNull`, `FindMatches_MatchWithoutProtectedResidue_Terminates`, `FindMatches_CircularProfile_JoinsTandemRepeats` | as named |
| G9 | `FindMatches_RandomProfiles_EqualPfsearch` (63 chosen random linear and circular profiles) | raw score, positions and alignment of every match of `pfsearch` (`prosite_profile_pfsearch_random_oracle.py`) |
| G10 | `ReadPrositeProfile_SingleEntry_ReadsProfileAndRejectsOthers` | one `.prf` entry; `FormatException` for none, two, a `PATTERN` entry or no `MA` line |
| G6 | `Parse_SyntaxExamples_ReadsHeader`, `Parse_Malformed_Throws`, `Parse_Null_Throws`, `Parse_AdjacentInsertBlocks_ImplyDefaultMatchPosition` | fields of the document; `FormatException` naming the fault |
| G7 | `FindPrositeProfileMatches_EqualsPsScan` (levels 0 / −1, with and without `--nopp`) | hits, levels and level tags of `ps_scan.pl` |
| G8 | `FindPrositeProfileMatches_FromEntries_AppliesSelection`, `LoadPrositeProfiles_MalformedProfile_NamesTheEntry` | selection by accession and skip flag; the accession in the message |

---

### ps_scan options -b, -a, -f and FTREP (`ProteinMotifFinder_PrositeOptions_Tests`, `ScanPrositeDatabaseTests`)

| ID | Test | Expected (ps_scan) |
|----|------|--------------------|
| O1 | 10 profile option sets (`-l`, `--nopp`, `-a`, `-f`, `-p`, FTREP, PP order) on synthetic data | ps_scan.pl 1.93 hits, levels, tags, scores |
| O2 | `-b` with `-l`, `-s` on synthetic patterns and mini-profiles | ps_scan.pl 1.93 hits and `(0)`/`(-1)` tags, same order |
| O3 | Untagged hits (no `-b`, no mini-profile, `SKIP-FLAG`) | `LevelTag` null |
| O4 | `-f` group (both directions, transitive), unknown accession, evaluator without profiles, FTREP without maximal score | group / exceptions |

## 5. Audit of Existing Tests

### 5.1 Coverage Classification

| Area / Test Case ID | Status | Canonical Test Method |
|---------------------|--------|----------------------|
| M1: Simple literal | ✅ Covered | `ConvertPrositeToRegex_SimpleLiteralRGD_ProducesExactRegex` |
| M2: Any amino acid | ✅ Covered | `ConvertPrositeToRegex_AnyAminoAcid_ProducesDot` |
| M3: Exact repeat x(n) | ✅ Covered | `ConvertPrositeToRegex_ExactRepeatXN_ProducesQuantifier` |
| M4: Range repeat x(n,m) | ✅ Covered | `ConvertPrositeToRegex_RangeRepeatXNM_ProducesRangeQuantifier` |
| M5: Character class | ✅ Covered | `ConvertPrositeToRegex_CharacterClass_PreservesSquareBrackets` |
| M6: Exclusion class (full PS00001) | ✅ Covered | `ConvertPrositeToRegex_ExclusionClass_ProducesNegatedCharClass` |
| M7: N-terminus | ✅ Covered | `ConvertPrositeToRegex_NTerminusAnchor_ProducesCaret` |
| M8: C-terminus | ✅ Covered | `ConvertPrositeToRegex_CTerminusAnchor_ProducesDollar` |
| M9: Element repetition A(n) | ✅ Covered | `ConvertPrositeToRegex_ElementRepetition_ProducesQuantifier` |
| M10: Complex PS00028 | ✅ Covered | `ConvertPrositeToRegex_ComplexZincFinger_ProducesFullRegex` |
| M11: Complex PS00008 | ✅ Covered | `ConvertPrositeToRegex_ComplexMyristoylation_ProducesFullRegex` |
| M12: Complex PS00018 | ✅ Covered | `ConvertPrositeToRegex_ComplexEFHand_ProducesFullRegex` |
| M13: Empty input | ✅ Covered | `ConvertPrositeToRegex_EmptyString_ReturnsEmpty`, `ConvertPrositeToRegex_Null_ReturnsEmpty` |
| M14: Trailing period | ✅ Covered | `ConvertPrositeToRegex_TrailingPeriod_IsIgnored` |
| M14b: Period terminates parsing | ✅ Covered | `ConvertPrositeToRegex_PeriodTerminatesPattern` |
| M15: N-glyco match positions | ✅ Covered | `FindMotifByProsite_NGlycosylation_MatchesAtCorrectPositions` |
| M16: RGD match position | ✅ Covered | `FindMotifByProsite_RGDPattern_MatchesAtExactPosition` |
| M17: No match | ✅ Covered | `FindMotifByProsite_ExclusionBlocks_ReturnsNoMatches` |
| M18: Empty sequence | ✅ Covered | `FindMotifByProsite_EmptySequence_ReturnsNoMatches` |
| M19: Empty pattern | ✅ Covered | `FindMotifByProsite_EmptyPattern_ReturnsNoMatches` |
| M20: Case insensitivity | ✅ Covered | `FindMotifByProsite_CaseInsensitive_ProducesSameResults` |
| M21: Multiple matches | ✅ Covered | `FindMotifByProsite_MultipleMatches_FindsAllPositions` |
| M22: `[G>]` conversion PS00267 | ✅ Covered | `ConvertPrositeToRegex_PS00267_CTermInsideBrackets_ConvertsCorrectly` |
| M22b: `[G>]` conversion PS00539 | ✅ Covered | `ConvertPrositeToRegex_PS00539_CTermInsideBrackets_ConvertsCorrectly` |
| M23: `[G>]` match with G | ✅ Covered | `FindMotifByProsite_Tachykinin_MatchesWithG` |
| M23b: `[G>]` match at C-terminus | ✅ Covered | `FindMotifByProsite_Tachykinin_MatchesAtCTerminus` |
| M23c: `[G>]` no mid-seq match | ✅ Covered | `FindMotifByProsite_Tachykinin_NoMatchInMiddleWithoutG` |
| S1: Real protein | ✅ Covered | `FindMotifByProsite_HumanTransferrin_FindsExactlyTwoNGlycoSites` |
| S2: N-terminal anchor | ✅ Covered | `FindMotifByProsite_NTerminalAnchor_OnlyMatchesAtStart` |
| S3: C-terminal anchor | ✅ Covered | `FindMotifByProsite_CTerminalAnchor_OnlyMatchesAtEnd` |
| S4: Matched sequence | ✅ Covered | `FindMotifByProsite_MatchedSequence_IsExactSubstring` |
| S5: Leucine zipper partial | ✅ Covered | `ConvertPrositeToRegex_LeucineZipperLongRepeat_ProducesCorrectRegex` |
| C1: Zinc finger complex | ✅ Covered | `FindMotifByProsite_ZincFingerC2H2_MatchesSyntheticDomain` |
| Bonus: Match properties | ✅ Covered | `FindMotifByProsite_MatchProperties_AllFieldsPopulated` |

**Missing:** 0 &emsp; **Weak:** 0 &emsp; **Duplicate:** 0

The former `*`-rejection tests were replaced by P1/P2 (ps_scan supports `*`); `?`/`+` rejection is kept in P8.

### 5.2 Canonical Test File

| File | Role | Test Count |
|------|------|------------|
| `ProteinMotifFinder_PrositePattern_Tests.cs` | Canonical PROSITE tests | 35 |
| `ProteinMotifFinder_PrositeDatabase_Tests.cs` | PROSITE data file (§4.5) | 104 |
| `ProteinMotifFinder_PrositeProfile_Tests.cs` | Generalized profiles (§4.6) | 73 |

---

## 6. Assumption Register

**Total assumptions:** 0

None. All PROSITE syntax elements are fully implemented per the PROSITE User Manual §IV.E,
including `[G>]` C-terminus inside brackets (PS00267, PS00539).

All patterns, match positions, and expected values verified against official external sources:
- 10 PROSITE entries (PS00001, PS00004, PS00005, PS00008, PS00016, PS00018, PS00028, PS00029, PS00267, PS00539)
- UniProt P02787 sequence (698 aa) verified against UniProt flat file
- Glycosylation at ASN-432 and ASN-630 (1-based) confirmed by UniProt annotations and ScanProsite output

---

## 7. Open Questions / Decisions

None. All evidence points resolved.
