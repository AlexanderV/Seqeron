# PARSE-BED-001: BED File Parsing — Test Specification

**Test Unit ID:** PARSE-BED-001  
**Created:** 2026-02-05  
**Algorithm Group:** FileIO  
**Canonical Class:** BedParser

---

## 1. Scope

### 1.1 Canonical Methods (Deep Testing)
| Method | Type | Test Depth |
|--------|------|------------|
| `Parse(content, format)` | Canonical | Full |
| `ParseFile(filePath, format)` | File I/O | Full |
| `FilterByChrom(records, chrom)` | Filter | Full |
| `FilterByRegion(records, chrom, start, end)` | Filter | Full |
| `MergeOverlapping(records)` | Interval Op | Full |
| `Intersect(recordsA, recordsB)` | Interval Op | Full |

### 1.2 Supporting Methods (Standard Testing)
| Method | Type | Test Depth |
|--------|------|------------|
| `FilterByStrand(records, strand)` | Filter | Standard |
| `FilterByLength(records, min, max)` | Filter | Standard |
| `FilterByScore(records, min, max)` | Filter | Standard |
| `Subtract(recordsA, recordsB)` | Interval Op | Standard |
| `ExpandIntervals(records, upstream, downstream)` | Transform | Standard |
| `ExpandBlocks(record)` | BED12 | Standard |
| `GetIntrons(record)` | BED12 | Standard |
| `GetTotalBlockLength(record)` | BED12 | Standard |
| `CalculateStatistics(records)` | Stats | Standard |
| `WriteToStream(writer, records, format)` | Output | Standard |
| `Sort(records)` | Utility | Standard |

### 1.3 Wrapper/Delegate Methods (Smoke Testing)
| Method | Location | Test Depth |
|--------|----------|------------|
| `ParsersTools.BedParse` | MCP Parsers | Smoke (1-2 tests) |
| `ParsersTools.BedFilter` | MCP Parsers | Smoke (1-2 tests) |
| `ParsersTools.BedMerge` | MCP Parsers | Smoke (1-2 tests) |
| `ParsersTools.BedIntersect` | MCP Parsers | Smoke (1-2 tests) |
| `SequenceIO.ParseBedString` | SequenceIO | Smoke (existing) |

---

## 2. Must Tests (Evidence-Based)

### 2.1 Coordinate System Validation
| # | Test | Evidence | Rationale |
|---|------|----------|-----------|
| M1 | Coordinate_ZeroBased_FirstBaseIsZero | UCSC FAQ | "The first base in a chromosome is numbered 0" |
| M2 | Coordinate_EndIsNonInclusive_LengthCorrect | UCSC FAQ | "chromEnd base is not included in the display" |
| M3 | Coordinate_ZeroLength_ValidForInsertions | UCSC FAQ | "chromStart=0, chromEnd=0 to represent an insertion" |
| M4 | Coordinate_First100Bases_StartZeroEndHundred | Wikipedia | "chr1:1-100 in browser = chromStart=0, chromEnd=100" |

### 2.2 Format Variants
| # | Test | Evidence | Rationale |
|---|------|----------|-----------|
| M5 | Parse_BED3_ThreeColumnsRequired | UCSC FAQ | "three required fields" |
| M6 | Parse_BED6_IncludesNameScoreStrand | UCSC FAQ | Fields 4-6 definition |
| M7 | Parse_BED12_IncludesBlocks | UCSC FAQ | Fields 10-12 definition |
| M8 | Parse_MixedFormatsNotAllowed_ConsistentColumns | Wikipedia | "Each row must have same number of columns" |

### 2.3 Score Validation
| # | Test | Evidence | Rationale |
|---|------|----------|-----------|
| M9 | Parse_Score_ClampedToRange0To1000 | UCSC FAQ; kent `BED_FIX_SCORE` | "A score between 0 and 1000"; clamping as kent does with BED_FIX_SCORE (plain bedToBigBed rejects) |
| M10 | Parse_Score_HigherThan1000_ClampedTo1000 | UCSC FAQ | Score must be in valid range |

### 2.4 Strand Validation
| # | Test | Evidence | Rationale |
|---|------|----------|-----------|
| M11 | Parse_Strand_Plus_Valid | UCSC FAQ | "+" is valid strand |
| M12 | Parse_Strand_Minus_Valid | UCSC FAQ | "-" is valid strand |
| M13 | Parse_Strand_Dot_NoStrand | UCSC FAQ | "." indicates no strand |

### 2.5 Header Line Handling
| # | Test | Evidence | Rationale |
|---|------|----------|-----------|
| M14 | Parse_TrackLine_Skipped | UCSC FAQ | "lines begin with the word 'browser' or 'track'" |
| M15 | Parse_BrowserLine_Skipped | UCSC FAQ | Browser settings lines |
| M16 | Parse_CommentLine_Skipped | Wikipedia | "#" denotes comment |

### 2.6 BED12 Block Validation
| # | Test | Evidence | Rationale |
|---|------|----------|-----------|
| M17 | Parse_BED12_FirstBlockStartMustBeZero | UCSC FAQ | "first blockStart value must be 0" |
| M18 | Parse_BED12_BlocksNotOverlap | UCSC FAQ | "Blocks may not overlap" |
| M19 | Parse_BED12_BlockCountMatchesArrays | UCSC FAQ | "number of items... should correspond to blockCount" |
| M20 | Parse_BED12_FinalBlockMustReachEnd | UCSC FAQ | "final blockStart + final blockSize must equal chromEnd" |

### 2.7 Interval Operations
| # | Test | Evidence | Rationale |
|---|------|----------|-----------|
| M21 | MergeOverlapping_AdjacentIntervals_Merged | BEDTools | Standard merge behavior |
| M22 | MergeOverlapping_OverlappingIntervals_Merged | BEDTools | Overlapping regions combine |
| M23 | MergeOverlapping_DifferentChromosomes_NotMerged | BEDTools | Only same-chrom merges |
| M24 | Intersect_OverlappingRegions_ReturnsIntersection | BEDTools | Intersection semantics |
| M25 | Intersect_NoOverlap_ReturnsEmpty | BEDTools | No false positives |

---

## 3. Should Tests (Implementation Quality)

### 3.1 Delimiter Handling
| # | Test | Rationale |
|---|------|-----------|
| S1 | Parse_TabSeparated_ParsesCorrectly | Standard delimiter |
| S2 | Parse_SpaceSeparated_ParsesCorrectly | Allowed per UCSC / BEDv1 `[ \t]+` |
| S3 | Parse_MixedTabAndSpaceSeparators_ReadsAllFields | BEDv1: separator may vary; bedToBigBed accepts (B20 F17) |

### 3.2 Edge Cases
| # | Test | Rationale |
|---|------|-----------|
| S4 | Parse_EmptyContent_ReturnsEmpty | Empty input handling |
| S5 | Parse_NullContent_ReturnsEmpty | Null safety |
| S6 | Parse_InvalidCoordinates_SkipsLine | Malformed data handling |
| S7 | Parse_TooFewColumns_SkipsLine | Insufficient data |
| S8 | Parse_WhitespaceOnly_ReturnsEmpty | Empty lines |

### 3.3 Filter Operations
| # | Test | Rationale |
|---|------|-----------|
| S9 | FilterByChrom_IsCaseSensitive | bedtools compares chromosome names exactly; BEDv1 sort is `LC_ALL=C` (B20 F15) |
| S10 | FilterByRegion_PartialOverlap_Included | Overlap semantics |
| S11 | FilterByStrand_InvalidStrand_NoMatch | Invalid input handling |

### 3.4 Statistics
| # | Test | Rationale |
|---|------|-----------|
| S12 | CalculateStatistics_EmptyRecords_ZeroCounts | Empty input |
| S13 | CalculateStatistics_ChromosomeCounts_Correct | Per-chrom counting |

### 3.5 I/O Operations
| # | Test | Rationale |
|---|------|-----------|
| S14 | ParseFile_NonexistentFile_Throws | File not found (B20 F75) |
| S15 | ParseFile_ValidFile_ParsesRecords | File I/O |
| S16 | WriteAndRead_Roundtrip_PreservesData | Data integrity |

---

## 4. Could Tests (Enhancement)

### 4.1 Performance
| # | Test | Rationale |
|---|------|-----------|
| C1 | Parse_LargeFile_CompletesInReasonableTime | Performance baseline |

### 4.2 Extended Validation
| # | Test | Rationale |
|---|------|-----------|
| C2 | Parse_BED12_ExonCoordinatesCalculatedCorrectly | Block → absolute coords |
| C3 | GetIntrons_MultipleBlocks_IntronRegionsCorrect | Intron extraction |
| C4 | ExpandIntervals_StrandAware_UpstreamDownstream | Strand-aware expansion |

---

## 5. Test Audit (Current Coverage)

### 5.1 BedParserTests.cs (Canonical — 74 tests)
| Category | Tests | Coverage | Status |
|----------|-------|----------|--------|
| Basic Parsing | 8 | BED3/6/12, empty, null, whitespace-only, headers, comments | ✓ |
| Record Properties | 4 | Length, HasBlocks(true/false), Score clamping | ✓ |
| Filtering | 7 | Chrom, case-insensitive, region, strand, invalid strand, length, score | ✓ |
| Interval Operations | 10 | ToIntervals, Overlaps, Intersect (overlap + no-overlap), Merge (overlap + adjacent + diff chrom), Subtract, Expand | ✓ |
| Block Operations | 2 | TotalBlockLength, GetIntrons (with exact coordinates) | ✓ |
| Statistics | 3 | Basic stats, chrom counts, empty | ✓ |
| Writing | 2 | WriteToStream (exact line output), Roundtrip (all fields) | ✓ |
| Edge Cases | 6 | Space-delimited (with values), invalid coords, few columns, chromStart>End, mixed columns, negative score | ✓ |
| File I/O | 2 | Nonexistent, valid file | ✓ |
| Utility | 4 | Sort, Coverage (exact depths), ExtractSequence, ExtractSequence minus strand (non-palindrome RC) | ✓ |
| Coordinate System | 4 | Zero-based, non-inclusive end, zero-length, browser conversion | ✓ |
| BED12 Validation | 10 | First blockStart, blockCount match, final block, exon coords, UCSC examples, overlapping blocks | ✓ |
| GenomicInterval | 3 | Length, Union, non-overlap intersect | ✓ |
| Expand Intervals | 2 | Zero expansion, upstream clamp | ✓ |
| UCSC Reference Data | 3 | Gene structure, ChIP-seq style, hg38 coords | ✓ |
| Mutation-Killing | 2 | Subtract || → && mutations | ✓ |

### 5.2 MCP Parsers Tests (Delegate — Smoke)
| File | Tests | Status |
|------|-------|--------|
| BedParseTests.cs | 5 | ✓ |
| BedFilterTests.cs | 8 | ✓ |
| BedMergeTests.cs | 4 | ✓ |
| BedIntersectTests.cs | 5 | ✓ |

### 5.3 SequenceIO Tests (Legacy Wrapper)
| Tests | Status |
|-------|--------|
| 5 | ✓ |

---

## 6. Deviations and Assumptions

Sources: UCSC BED FAQ, GA4GH BEDv1 (hts-specs `BEDv1.tex`), kent `loadAndValidateBed` (run as `bedToBigBed`), bedtools 2.31.1.
Spec-conformance tests added by the B20 review (F12-F20) live in `Unit/IO/BedParserSpecConformanceTests.cs`; every expected value there is a bedToBigBed / bedtools / Biopython output:

- **Coordinates**: unsigned decimal integers, chromStart <= chromEnd (negative / signed coordinates skipped, F12).
- **BEDn+m**: explicit `BedFormat` = number of BED fields, further fields custom (F13); Auto = first data line's width, BED10/11 read as BED9 + custom.
- **Field validation** (F14): strand `[-+.]`; thickStart/thickEnd in range (0 allowed), thickEnd >= thickStart; itemRgb `r,g,b[,a]` 0-255 or one integer; blockCount >= 1; block lists strict; BED12 block rules (start 0, ascending, no overlap, contained, last ends at chromEnd).
- **Score**: clamped to [0, 1000] (kent BED_FIX_SCORE); non-integer score → null. Deviation from plain bedToBigBed, which rejects.
- **Separators**: `[ \t]+`, single-tab mode allows spaces in name (F17).
- **Chromosome names**: exact (ordinal) everywhere; Sort = `LC_ALL=C sort -k1,1 -k2,2n -k3,3n` (F15).
- **Merge / intersect** = bedtools `merge [-d] [-s]` (BED3 output, F16) and `intersect [-s]` (A's fields only, F18); zero-length features are empty half-open intervals (bedtools widens them by one base — documented difference).
- **ExtractSequence** = bedtools `getfasta -s` (IUPAC, case kept, F19). **WriteToStream(Auto)** = one layout wide enough for all records (F20).
- **Header lines**: "track", "browser" (first word), "#" comment lines skipped.
- **Coordinate range** (F95): signed 64-bit, as bedtools; values above 2^63-1 skipped. `Unit/IO/BedParserInt64Tests.cs` (bedtools 2.31.1 values).
- **bigBed reading** (F96): `BigBedReader`; `Unit/IO/BigBedReaderTests.cs` compares header, items, autoSql and region queries of `bedToBigBed` fixtures (compressed little-endian; uncompressed big-endian) with `bigBedToBed`; truncated / non-bigBed input throws.

## 7. Canonical Test File

**Location:** `tests/Seqeron/Seqeron.Genomics.Tests/BedParserTests.cs`

All deep, evidence-based tests for BedParser consolidated here.
MCP wrapper tests remain separate with smoke-level coverage only.

## Audit R2-WP3 tests

`BedParser_ZeroLength_StrictScore_Tests` (bedtools 2.31.1, bedToBigBed), `BigBedReader_Summaries_AutoSql_Tests` (bigBedSummary, pyBigWig, bedToBigBed -as).

## Audit R2-WP4 tests

`BinaryWriterTests` (`BigBed_*`: bytes of `bedToBigBed -unc`, compressed round trip, BED15, 32-bit zoom limit, invalid input writes nothing); MCP `BinaryWriteToolTests`.

`BinaryWriterTests` (audit R3-WP2, expected bytes from `bedToBigBed -unc`): `ReadBedItems_*` (tab / white-space tokenisation, BED4 empty name, line endings, rejected lines, `-sort`), `BigBed_EmptyInput_NeedsTheColumnCount`, `BigBed_AllowOneBaseOverlap_*`, `ReadTwoBitSizes_*`, `ChromAlias_*`, `QueryByName_RepeatedChromosomeId_ThrowsInvalidData`; MCP `BinaryWriteToolTests.BigBedWrite_InputOptions_FollowBedToBigBed`.

## Audit R3-WP4: bigBed input

`Unit/IO/BigBedInput_Tests.cs`: gzip members, padding and damage; zip (one entry), `.bz2` / `.Z` rejected; gzip
chrom.sizes; non-UTF-8 bytes; `-fixScores`; one-base block overlap through `ReadRecords`. Compared with
`bedToBigBed` 2.10 by `writers_crosscheck.py bedinput` (571 cases, 0 differences).

## Compressed input

- `CompressedInput_Truncation_Tests` (F131-F133): gzip / BGZF BED (also `bgzip` output in `ReadBedItems`), truncated input, extra field, truncated bigBed data block.
