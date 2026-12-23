# bigbed_write

Convert BED text to a bigBed file as bedToBigBed does (index, zoom levels, optional autoSql and name indexes). Columns are split at white space unless tabSeparated; items of a chromosome must be together and sorted by start unless sort. Track and browser lines are rejected. Creates or overwrites the file; nothing is written when an item is invalid.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `bigbed_write` |
| **Method ID** | `BigBedWriter.Write` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

A port of UCSC bedToBigBed: with compress=false the file is byte-identical to bedToBigBed -unc, except that BED15 expScores are stored whole (bedToBigBed keeps the first value) and no zoom level above 2^32 bases is written. With autoSql, bedFields is required (as -type with -as).

## Core Documentation Reference

- Source: [BigBedWriter.cs#L50](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BigBedWriter.cs#L50)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | File path to write bigBed output |
| `content` | string | Yes | BED content, sorted by chromosome and start (or set sort) |
| `chromSizes` | string | Yes | chrom.sizes content: name and length per line; with sizesIs2Bit or sizesIsChromAliasBb, a file path |
| `autoSql` | string | No | autoSql (.as) text naming every column; needs bedFields |
| `bedFields` | integer | No | Number of standard BED columns, 3-15; default min(columns, 15) |
| `extraIndex` | string | No | Comma-separated string columns to index by name |
| `compress` | boolean | No | zlib-compress the data blocks (default true) |
| `tabSeparated` | boolean | No | Split columns at single tabs; columns may be empty or hold spaces (`-tab`) |
| `sort` | boolean | No | Sort first, as `LC_ALL=C sort -k1,1 -k2,2n` (`-sort`) |
| `allow1bpOverlap` | boolean | No | BED12 blocks may overlap by one base |
| `sizesIs2Bit` | boolean | No | `chromSizes` is a `.2bit` file path |
| `sizesIsChromAliasBb` | boolean | No | `chromSizes` is a chromAlias bigBed path; BED names may be any indexed alias |
| `fixScores` | boolean | No | A non-integer score (column 5, a standard BED column) becomes 0, one above 1000 becomes 1000 (`-fixScores`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `filePath` | string | File written |
| `itemCount` | integer | Items |
| `chromosomes` | integer | Chromosomes with items |
| `fieldCount` | integer | Columns per item |
| `definedFieldCount` | integer | Standard BED columns |
| `zoomLevels` | integer | Zoom levels |

## Errors

| Code | Message |
|------|---------|
| 1001 | filePath, content or chromSizes cannot be null or empty |
| 1002 | Unsorted or invalid item or line, unknown chromosome, invalid autoSql, .2bit or chromAlias file |
| 1003 | sizesIs2Bit and sizesIsChromAliasBb both set, or the file does not exist |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "bigbed_write",
  "arguments": {
    "filePath": "out.bb",
    "content": "chr1\t10\t50\ta\t100\t+\nchr1\t30\t80\tb\t200\t-\n",
    "chromSizes": "chr1\t10000\n"
  }
}
```

**Response:**
```json
{
  "filePath": "out.bb",
  "itemCount": 2,
  "chromosomes": 1,
  "fieldCount": 6,
  "definedFieldCount": 6,
  "zoomLevels": 1
}
```

## See Also

- [bigbed_read](bigbed_read.md)
- [bed_parse](bed_parse.md)
