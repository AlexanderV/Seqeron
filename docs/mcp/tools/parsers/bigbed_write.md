# bigbed_write

Convert sorted BED text to a bigBed file as bedToBigBed does (index, zoom levels, optional autoSql and name indexes). Items of a chromosome must be together and sorted by start. Creates or overwrites the file; nothing is written when an item is invalid.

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

- Source: [BigBedWriter.cs#L63](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BigBedWriter.cs#L63)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | File path to write bigBed output |
| `content` | string | Yes | BED content, sorted by chromosome and start |
| `chromSizes` | string | Yes | chrom.sizes content: name and length per line |
| `autoSql` | string | No | autoSql (.as) text naming every column; needs bedFields |
| `bedFields` | integer | No | Number of standard BED columns, 3-15; default min(columns, 15) |
| `extraIndex` | string | No | Comma-separated string columns to index by name |
| `compress` | boolean | No | zlib-compress the data blocks (default true) |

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
| 1002 | Unsorted or invalid item, unknown chromosome or invalid autoSql |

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
