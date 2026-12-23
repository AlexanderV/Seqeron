# BED Format Parsing

| Field | Value |
|-------|-------|
| Algorithm Group | FileIO |
| Test Unit ID | PARSE-BED-001 |
| Related Projects | N/A |
| Implementation Status | Complete (BEDv1 text BED; bigBed reading and writing) |
| Last Reviewed | 2026-12-22 (B20 review, F12-F20) |

## 1. Overview

BED parsing reads tab-delimited genomic interval records whose required core is `chrom`, `chromStart`, and `chromEnd`.[1][2] In this repository, `BedParser` parses BED text, files, and readers; supports common BED3, BED4, BED5, BED6, and BED12 layouts; and exposes interval filtering, merging, intersection, subtraction, block expansion, statistics, and writing helpers. The coordinate model is the UCSC BED convention: `chromStart` is 0-based and `chromEnd` is non-inclusive.[1] Line validation follows the GA4GH BEDv1 specification[3] and the UCSC reference validator `loadAndValidateBed` (kent `src/lib/basicBed.c`, run as `bedToBigBed`)[4]; the interval operations follow bedtools 2.31.1[5].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

BED (Browser Extensible Data) is a plain-text interval format used to describe genomic regions for browsers, annotations, and interval analysis.[1][2] The format requires three columns and defines additional optional columns up to BED12.[1] Coordinates are 0-based and half-open, so a feature length is `chromEnd - chromStart`.[1]

### 2.2 Core Model

Standard BED columns are:[1][2]

| Column | Field | Required | Description |
|--------|-------|----------|-------------|
| 1 | `chrom` | Yes | Chromosome or scaffold name |
| 2 | `chromStart` | Yes | 0-based start position |
| 3 | `chromEnd` | Yes | Non-inclusive end position |
| 4 | `name` | No | Feature name |
| 5 | `score` | No | Score in the range `0..1000` |
| 6 | `strand` | No | `+`, `-`, or `.` |
| 7 | `thickStart` | No | Thick display start |
| 8 | `thickEnd` | No | Thick display end |
| 9 | `itemRgb` | No | RGB display color |
| 10 | `blockCount` | No | Number of BED12 blocks |
| 11 | `blockSizes` | No | Comma-separated block sizes |
| 12 | `blockStarts` | No | Comma-separated block starts relative to `chromStart` |

The common named variants are BED3, BED4, BED5, BED6, and BED12.[1][2]

The BED length relationship is:

$$
Length = chromEnd - chromStart
$$

For BED12 records, block coordinates expand as:

$$
blockStart_i^{absolute} = chromStart + blockStarts_i
$$

Zero-length features are allowed when `chromStart == chromEnd`, which represents an insertion point under the BED coordinate convention.[1]

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `Length = chromEnd - chromStart` | BED uses 0-based half-open coordinates.[1] |
| INV-02 | Valid BED coordinates satisfy `chromStart <= chromEnd` | Zero-length intervals are allowed, but negative length is invalid.[1] |
| INV-03 | For BED12, `blockCount` must match the lengths of `blockSizes` and `blockStarts` | The BED12 block model is defined by parallel block arrays.[1] |
| INV-04 | For BED12, the first block start is `0`, blocks do not overlap, and the last `blockStart + blockSize` equals `chromEnd - chromStart` | These are the standard BED12 block constraints.[1] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `filePath` | `string` | required | Path passed to `ParseFile(...)` | A missing file throws `FileNotFoundException` / `DirectoryNotFoundException`; an empty path throws `ArgumentException` |
| `content` | `string` | required | BED text passed to `Parse(...)` | Null or empty input yields no records |
| `reader` | `TextReader` | required | Streamed input passed to `Parse(...)` | Read line by line |
| `format` | `BedParser.BedFormat` | `Auto` | Number of leading BED fields (BEDv1 "BEDn+m") | `Auto`: the first data line's field count fixes the layout (3-9 = BED3-BED9, 12+ = BED12, 10/11 = BED9 + custom since BED10/BED11 are prohibited[3]) and lines with another count are skipped. Explicit `BED3`/`BED4`/`BED5`/`BED6`/`BED12`: exactly that many BED fields are parsed, further fields are custom and ignored (BED6 reads BED6+4 narrowPeak, as `bedToBigBed -type=bed6+4` does[4]); a line with fewer fields is skipped |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Chrom` | `string` | Chromosome or scaffold identifier |
| `ChromStart` | `long` | 0-based inclusive start coordinate |
| `ChromEnd` | `long` | 0-based exclusive end coordinate |
| `Name` | `string?` | Optional feature name |
| `Score` | `int?` | Optional score, clamped to `0..1000` (kent `BED_FIX_SCORE`[4]); a non-integer score is read as `null` |
| `Strand` | `char?` | Optional strand character `+`, `-`, or `.` |
| `ThickStart` / `ThickEnd` | `long?` | Optional BED display fields |
| `ItemRgb` | `string?` | Optional BED display field |
| `BlockCount` | `int?` | Optional BED12 block count |
| `BlockSizes` / `BlockStarts` | `long[]?` | Optional BED12 block arrays |
| `Length` | `long` | Derived feature length `ChromEnd - ChromStart` |
| `HasBlocks` | `bool` | Whether the parsed record carries BED12 block information |

### 3.3 Preconditions and Validation

Skipped lines: blank lines, comment lines (`#` with no whitespace before it[3]) and UCSC track-file header lines whose first word is `track` or `browser`[1]. Fields are separated by `[ \t]+`[3]; a line whose single-tab split already yields valid coordinates is read in single-tab mode, where a name may contain spaces[3]. A data line is **skipped** when it breaks a BEDv1[3] / kent `loadAndValidateBed`[4] rule:

| Rule | Source |
|------|--------|
| chromStart / chromEnd are unsigned decimal integers (no sign) and `chromStart <= chromEnd` | BEDv1 table 1 (`[0, 2^64-1]`); bedToBigBed "Unsigned integer may not begin with minus sign" |
| strand is exactly `+`, `-` or `.` | BEDv1 regex `[-+.]`; kent "Expecting + or - or . in strand" |
| thickStart, thickEnd unsigned, in `[chromStart, chromEnd]` (or 0 = no thick part, kent), `thickEnd >= thickStart` | BEDv1 §1.7-1.8; kent "thickStart after thickEnd", "out of range" |
| itemRgb is `r,g,b` (each 0-255; kent also takes `r,g,b,a`) or one unsigned integer | BEDv1 §1.9; kent colour parsing |
| blockCount >= 1; blockSizes / blockStarts are comma lists of exactly blockCount unsigned integers (optional trailing comma, no empty elements) | BEDv1 §1.10-1.12; kent |
| first blockStart is 0; blocks ascend without overlap; each block after the first starts before chromEnd and every block ends within the feature; the last block ends at chromEnd | UCSC FAQ[1]; BEDv1 §1.12; kent |

A score outside 0-1000 is clamped rather than rejected (kent `BED_FIX_SCORE`; plain `bedToBigBed` rejects it, custom tracks keep it). Coordinates are signed 64-bit (see 6.2).

## 4. Algorithm

### 4.1 High-Level Steps

1. Read the input line by line.
2. Skip blank lines and BED header/comment lines.
3. In `Auto` mode, determine the expected field count from the first data line.
4. Split the line into fields and parse the required BED3 coordinates.
5. Parse optional BED4-BED12 fields when present.
6. Apply BED12 consistency checks when block fields exist.
7. Yield a `BedRecord` for each valid line.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The repository recognizes these header line types and skips them during parsing:[1]

| Prefix | Meaning |
|--------|---------|
| `track ` | UCSC browser display settings |
| `browser ` | UCSC browser navigation settings |
| `#` | Comment line |

BED12 block-derived coordinates are expanded as:

```text
exonStart = chromStart + blockStarts[i]
exonEnd   = exonStart + blockSizes[i]
```

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `Parse` / `ParseFile` | `O(n)` | `O(1)` auxiliary | Linear scan over input lines |
| `FilterByChrom` / `FilterByRegion` / `FilterByStrand` | `O(r)` | `O(1)` auxiliary | `r` = number of records |
| `MergeOverlapping` | `O(r log r)` | `O(r)` | Dominated by sorting; options `maxDistance` (bedtools `-d`) and `strandSpecific` (`-s`) |
| `Intersect` | `O(a * b)` worst case | `O(b)` | Grouped by chromosome, but still quadratic in the worst case |
| `Subtract` | `O(a * b)` worst case | `O(a + b)` | Per-record interval subtraction |

## 5. Implementation Notes

### 5.0 Compressed input

A file that starts with the gzip magic is decompressed (as zlib `gzopen` and htslib). A truncated or corrupt one is
an `InvalidDataException`, never a shorter result; a BGZF file must end with its end-of-file marker block
(see [VCF_Parsing.md](VCF_Parsing.md) 5.4). A pipe, FIFO or `/dev/stdin` is read like a file (same section).

### 5.1 Location and Entry Points

**Implementation location:** [BedParser.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BedParser.cs)

- `BedParser.ParseFile(string, BedFormat)`: Parses BED records from a file path.
- `BedParser.Parse(string, BedFormat)` and `BedParser.Parse(TextReader, BedFormat)`: Parse BED records from text or a reader.
- `BedParser.FilterByChrom(...)`, `FilterByRegion(...)`, `FilterByStrand(...)`, `FilterByLength(...)`, `FilterByScore(...)`: Record-level filtering helpers.
- `BedParser.MergeOverlapping(...)`, `Intersect(...)`, `Subtract(...)`, `ExpandIntervals(...)`: Interval operations over parsed records.
- `BedParser.ExpandBlocks(...)`, `GetTotalBlockLength(...)`, `GetIntrons(...)`: BED12 block helpers.
- `BedParser.CalculateStatistics(...)`, `Sort(...)`, `CalculateCoverage(...)`, `WriteToStream(...)`: Statistics, ordering, coverage, and writing utilities. A sum of 64-bit lengths beyond 2^63-1 is reported as `long.MaxValue` (`TotalBases`, `GetTotalBlockLength`); the mean uses the exact sum (F103).
- [BigBedReader.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BigBedReader.cs): `BigBedReader.Open(path)` / `new BigBedReader(stream)`; `Chromosomes`, `AutoSql`, `FieldCount`, `DefinedFieldCount`, `ItemCount`; `ReadItems()` / `Query(chrom, start, end)` (raw columns) and `ReadRecords()` / `QueryRecords(...)` (`BedRecord`).

Indexed region queries on BGZF-compressed BED files with a tabix or CSI index return the raw lines through
`TabixReader` (see [VCF_Parsing.md](VCF_Parsing.md) 5.4).

### 5.2 Current Behavior

- Chromosome names are exact identifiers (ordinal, case-sensitive) in every filter, interval operation, statistic and in `Sort`, as in bedtools; `Sort` orders by chromosome in byte order, then chromStart, then chromEnd (BEDv1: `LC_ALL=C sort -k1,1 -k2,2n -k3,3n`).
- `MergeOverlapping(records, maxDistance = 0, strandSpecific = false)` = bedtools `merge [-d N] [-s]`: same-chromosome intervals merge when `next.start - current.end <= maxDistance` (0 merges book-ended intervals, -1 only overlapping ones); the result is BED3 (plus the strand with `strandSpecific`), sorted by chromosome and start. With `strandSpecific` records whose strand is not `+`/`-` are left out, as bedtools does.
- `Intersect(a, b, sameStrand = false)` = bedtools `intersect -a A -b B [-s]`: one record per overlapping pair, overlap coordinates, A's name/score/strand (never B's). With `sameStrand` a record with strand `.` matches nothing.
- `Subtract` keeps A's other fields on each remaining piece (bedtools `subtract`).
- `ExpandIntervals` follows bedtools `slop -s -l upstream -r downstream`: on `-` the upstream amount extends chromEnd; starts are clamped at 0 (no chromosome-size clamp) and ends saturate at `long.MaxValue`.
- `ExtractSequence` follows bedtools `getfasta -s`: on `-` the slice is reverse-complemented with the canonical IUPAC complement, keeping each base's case (`ACGTacgtNNRYacgT`, [2,14), `-` → `gtRYNNacgtAC`).
- `CalculateCoverage` yields depth change points (one row per constant-depth segment) rather than one row per base.
- `WriteToStream(..., BedFormat.Auto)` writes the smallest BEDn layout (3-9 or 12) that holds every populated field of every record, the same on every line, filling missing fields with the BEDv1 uninformative values.
- `SequenceIO.ParseBed` / `ToBed` delegate to the line parser and writer of `BedParser` (per-line width, so mixed-width input keeps every line).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- BED3-BED12 parsing with BEDv1 / kent field validation, `[ \t]+` separators and BEDn+m custom fields.[1][3][4]
- UCSC 0-based half-open coordinate semantics.[1][3]
- bedtools `merge` (`-d`, `-s`), `intersect` (`-s`), `subtract`, `slop -s`, `getfasta -s` and BEDv1 sort order.[3][5]

**Differences kept on purpose (documented, not simplifications):**

- Zero-length features are by default the empty half-open interval in merge/intersect/subtract. The `widenZeroLength` overloads of `MergeOverlapping`, `Intersect` and `Subtract` reproduce bedtools 2.31.1 (`Record::adjustZeroLength`: start-1, end+1): a merged cluster of two or more reports widened coordinates, a single-member cluster and a zero-length `-a` feature keep their own, a zero-length `-a` feature is removed by `subtract` only when fully covered.
- By default a score outside 0-1000 is clamped (kent `BED_FIX_SCORE`) and a non-integer score is read as no score. `BedScoreRule.Strict` rejects such lines as `bedToBigBed` does.

**Not implemented:**

- bigBed writing: `.bz2` and `.Z` input files (kent pipes them through `bzip2 -dc` / `gzip -dc`; .NET has no bzip2 or LZW decoder: `System.IO.Compression` offers Deflate, GZip, ZLib, Brotli and Zip only), which are rejected with `InvalidDataException`, and remote URLs (`-udcDir`); **users should rely on:** UCSC `bedToBigBed`, or decompress first.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty or null input | Returns no records | Explicit early-return guards |
| `track`, `browser`, or comment lines | Skipped | BED header/comment handling |
| `chromStart == chromEnd` | Parsed as a zero-length feature | BED permits insertion-point intervals.[1] |
| Invalid numeric coordinates (non-digit, signed, negative) | Line skipped | BEDv1 unsigned coordinates; bedToBigBed rejects them[3][4] |
| Invalid strand / thick / itemRgb / blocks | Line skipped | BEDv1 table 1; kent `loadAndValidateBed`[3][4] |
| Chromosome names differing only in case | Different chromosomes | bedtools compares names exactly[5] |

### 6.2 Limitations

Coordinates, thick bounds and block values are signed 64-bit (`BedRecord`, `GenomicInterval`, `SequenceIO.BedEntry`, MCP `BedRecordResult`), the range of bedtools (`CHRPOS = int64_t`). BEDv1 allows up to 2^64-1; a value above 2^63-1 is skipped, as bedtools rejects it.

## 7. Examples and Related Material

### 7.1 bigBed Reading

`BigBedReader` reads the binary indexed form of BED (Kent et al. 2010; layout as in kent `bbiFile.h`, `bPlusTree.c`, `cirTree.c`, `bigBed.c`): 64-byte header (magic `0x8789F2EB`, either byte order), zero-terminated autoSql text, chromosome B+ tree (`0x78CA8C91`), R-tree index (`0x2468ACE0`) and data blocks of `chromId, start, end, rest\0`, zlib-compressed when `uncompressBufSize > 0`. A region query is kent `bigBedIntervalQuery`: items with `start < qEnd && end > qStart`, plus zero-length items touching either end; an unknown `chr`-prefixed name is retried without the prefix. `ReadRecords`/`QueryRecords` read the first `definedFieldCount` columns (BED3-BED9 or BED12) by the `BedParser` field rules, so they equal parsing the `bigBedToBed` output; custom columns are in `BigBedItem.Rest`; an item that breaks a BED rule raises `InvalidDataException`. bigBed coordinates are unsigned 32-bit. `ZoomLevels` / `ReadZoomRecords` read the reduced-resolution records, `ReadTotalSummary` the whole-file summary (version 1 files: from the coarsest zoom), `Summarize` returns the values of `bigBedSummary` (kent `bbiSummaryArray`: the zoom level closest below half a bin, else the items; coverage, mean, min, max, std), `GetIndexedFields` / `QueryByName` use the extra B+ tree indexes (`bigBedNamedItems`). `AutoSqlDefinition` parses autoSql (kent `asParse.c`); `GetFieldNames` / `GetNamedFields` / `ValidateItem` name and check columns by the embedded definition, with the `bedToBigBed -as` rules (integer ranges, floats as `strtod`, string length, array counts; char, enum, set, lstring and object values are not checked, as there).

### 7.2 bigBed Writing

`BigBedWriter.Write` (MCP `bigbed_write`) is a port of kent `bedToBigBed` (`bedToBigBed.c`, `bbiWrite.c`, `bPlusTree.c`, `cirTree.c`, `rangeTree.c`, `basicBed.c`): header, autoSql (given text verbatim, else `bedAsDef`), total summary, chromosome B+ tree (ids are name ranks), data blocks of at most `ItemsPerSlot` (512) items, R-tree of `BlockSize` (256), up to 10 coverage-depth zoom levels and `-extraIndex` name indexes. Input rules are those of `bedToBigBed`: the items of a chromosome together and sorted by start, ends within `chrom.sizes`, standard columns by the BED rules, custom columns by their autoSql types, and `DefinedFieldCount` (`-type`) required with autoSql. Invalid input throws before the file is created.

`ReadBedItems` reads BED text as `bedToBigBed` does (kent `lineFileChopNext` / `lineFileChopCharNext`, `chopByWhite`, `chopByChar`): the first CR or LF decides the line ending (LF, CRLF, CR); empty and `#` lines are skipped (white-space-only lines and indented comments only before the first item when the separator is a tab); every line has the column count of the first. Without `TabSeparated` columns are runs of non-white characters (space, tab, VT, FF, CR, LF); with it they are split at single tabs, so a fourth column may be empty (BED4, `BigBedItem.HasEmptyName`). Lines `bedToBigBed` fails on throw `InvalidDataException`: track / browser lines (and a chromosome name starting with `track` / `browser` on the first line), leading white space without `-tab`, a byte order mark (it is part of the name), a NUL.

| `bedToBigBed` option | Library | MCP `bigbed_write` |
|---|---|---|
| `-tab` | `BigBedInputOptions.TabSeparated` | `tabSeparated` |
| `-sort` | `BigBedInputOptions.Sort` (order of `LC_ALL=C sort -k1,1 -k2,2n`, ties by the whole line) | `sort` |
| `-allow1bpOverlap` | `BigBedWriteOptions.AllowOneBaseOverlap` | `allow1bpOverlap` |
| `-sizesIs2Bit` | `BigBedWriter.ReadTwoBitSizes` | `sizesIs2Bit` |
| `-sizesIsChromAliasBb` | `BigBedChromosomeAliases.Open` (kent `bbiAlias.c`) | `sizesIsChromAliasBb` |
| `-fixScores` | `BigBedWriteOptions.FixScores` | `fixScores` |

Compressed files (kent `linefile.c`, chosen by the name): `ReadBedItems(path)` and `ReadChromosomeSizes(path)` decompress `.gz` as `gzip -dc` does (concatenated members and zero padding accepted; a truncated file, a wrong CRC or trailing data is an error, which `GZipStream` alone does not report) and `.zip` archives of one entry.

`-fixScores` stores 0 for a score that is not all digits and 1000 for one above 1000 when column 5 is a standard BED column. kent 2.10 differs in two cases, not copied: a score that is the last column is stored unchanged (so the file can hold `5000` or `foo`), and with fewer than five standard columns a custom column 5 is overwritten with 0.

Names and columns need not be UTF-8: bytes are kept, as kent keeps them. A byte that is not part of a UTF-8 sequence reads as the lone surrogate U+DC80..U+DCFF (`BigBedText`), and `BigBedText.GetBytes` gives the bytes back; this holds for `ReadBedItems(path)`, chromosome sizes, `.2bit` names and `BigBedReader`. A `TextReader` given by the caller has already decoded its bytes.

Without `DefinedFieldCount` empty input is an error (`bedToBigBed`: "is empty"); with it an empty bigBed is written. With `DefinedFieldCount` further columns are custom (`-type=bedN+m`). `ReadRecords` accepts blocks that overlap by one base, as `-allow1bpOverlap` stores them (a bigBed does not record the option). With `Compress = false` the file is byte-identical to `bedToBigBed -unc`; with compression only the zlib streams differ.

Further differences from `bedToBigBed` v2.10, both where it loses data: a BED15 `expScores` list is stored whole (kent's `sqlFloatArray` splits the string in place and only the first value is written), and no zoom level of more than 2^32 bases per record is written (kent multiplies an `int`; for 1,000 items of 2 Gb it writes a second level 3705030704).

### 7.3 Related Tests, Evidence, or Documents

- Tests: [BedParserTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/BedParserTests.cs), [BedParserSpecConformanceTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/BedParserSpecConformanceTests.cs) (oracle-locked: bedToBigBed, bedtools 2.31.1), [BedParserInt64Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/BedParserInt64Tests.cs), [BigBedReaderTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/BigBedReaderTests.cs) (oracle-locked: bedToBigBed / bigBedToBed), [BinaryWriterTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/BinaryWriterTests.cs)
- Related tests: [BedFilterTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/BedFilterTests.cs), [BedIntersectTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/BedIntersectTests.cs), [BedMergeTests.cs](../../../tests/Seqeron/Seqeron.Mcp.Parsers.Tests/BedMergeTests.cs)
- Test specification: [PARSE-BED-001.md](../../../tests/TestSpecs/PARSE-BED-001.md)

## 8. References

1. UCSC Genome Browser. BED format FAQ. https://genome.ucsc.edu/FAQ/FAQformat.html#format1
2. Wikipedia contributors. BED (file format). Wikipedia. https://en.wikipedia.org/wiki/BED_(file_format)
3. GA4GH File Formats Task Team. The Browser Extensible Data (BED) format, BEDv1. https://github.com/samtools/hts-specs (BEDv1.tex)
4. Kent WJ et al. UCSC kent source, `src/lib/basicBed.c` `loadAndValidateBedOpts`; `bedToBigBed` binary (hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64).
5. Quinlan AR, Hall IM (2010). BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics 26(6):841-842. bedtools 2.31.1.
