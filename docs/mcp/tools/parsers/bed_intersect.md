# bed_intersect

Find intersecting regions between two BED datasets.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `bed_intersect` |
| **Method ID** | `BedParser.Intersect` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds intersecting (overlapping) regions between two sets of BED records. Returns one record per overlapping (A, B) pair, as bedtools `intersect -a A -b B` does: the overlapping part as coordinates with A's name, score and strand (B's fields are never copied). `sameStrand` is bedtools `-s`. Chromosome names match exactly (case-sensitive).

## Core Documentation Reference

- Source: [BedParser.cs#L319](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BedParser.cs#L319)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contentA` | string | Yes | First BED format content (features to intersect) |
| `contentB` | string | Yes | Second BED format content (reference features) |
| `sameStrand` | boolean | No | bedtools `-s`: only same-strand (`+`/`-`) overlaps (default false) |
| `format` | string | No | BED format of both contents (default `auto`, see [bed_parse](bed_parse.md)) |
| `widenZeroLength` | boolean | No (false) | bedtools 2.31.1 handling of zero-length features (widened by one base on each side); default: empty half-open intervals |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `records` | array | List of intersection BED records |
| `intersectionCount` | integer | Number of intersections found |
| `countA` | integer | Number of records in set A |
| `countB` | integer | Number of records in set B |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content A cannot be null or empty |
| 1002 | Content B cannot be null or empty |

## Examples

### Example 1: Find overlapping regions

**User Prompt:**
> Find where these two sets of features overlap

**Expected Tool Call:**
```json
{
  "tool": "bed_intersect",
  "arguments": {
    "contentA": "chr1\t100\t200",
    "contentB": "chr1\t150\t250"
  }
}
```

**Response:**
```json
{
  "records": [
    { "chrom": "chr1", "chromStart": 150, "chromEnd": 200, "length": 50 }
  ],
  "intersectionCount": 1,
  "countA": 1,
  "countB": 1
}
```

### Example 2: No overlap

**Expected Tool Call:**
```json
{
  "tool": "bed_intersect",
  "arguments": {
    "contentA": "chr1\t100\t200",
    "contentB": "chr1\t300\t400"
  }
}
```

**Response:**
```json
{
  "records": [],
  "intersectionCount": 0,
  "countA": 1,
  "countB": 1
}
```

### Example 3: Multiple overlaps

**Expected Tool Call:**
```json
{
  "tool": "bed_intersect",
  "arguments": {
    "contentA": "chr1\t100\t300",
    "contentB": "chr1\t150\t200\nchr1\t250\t350"
  }
}
```

**Response:**
```json
{
  "records": [
    { "chrom": "chr1", "chromStart": 150, "chromEnd": 200, "length": 50 },
    { "chrom": "chr1", "chromStart": 250, "chromEnd": 300, "length": 50 }
  ],
  "intersectionCount": 2,
  "countA": 1,
  "countB": 2
}
```

## Performance

- **Time Complexity:** O(n × m) in worst case, but optimized with chromosome indexing
- **Space Complexity:** O(n + m) for storing records and results

## See Also

- [bed_parse](bed_parse.md) - Parse BED format
- [bed_filter](bed_filter.md) - Filter BED records
- [bed_merge](bed_merge.md) - Merge overlapping records
