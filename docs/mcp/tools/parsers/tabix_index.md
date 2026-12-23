# tabix_index

Build the tabix (.tbi) or CSI (.csi) index of a coordinate-sorted BGZF file, as tabix (or, for BCF, bcftools index) does. Creates or overwrites the index file.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `tabix_index` |
| **Method ID** | `TabixIndexWriter.Build` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The input must be BGZF (see bgzf_compress), with the records of a sequence together and sorted by start. TBI holds positions below 2^29; use csi for longer sequences. preset "bcf" always writes CSI. The index content equals the one htslib builds (htslib writes bins in hash-table order, so the bytes can be ordered differently). A truncated or corrupt file (BGZF without its end-of-file marker included) is an error.

## Core Documentation Reference

- Source: [TabixIndexWriter.cs#L27](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/TabixIndexWriter.cs#L27)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | Path of the BGZF-compressed file |
| `preset` | string | No | 'vcf' (default), 'bed', 'gff', 'sam', 'bcf' or 'generic' |
| `csi` | boolean | No | Write a CSI index instead of TBI |
| `minShift` | integer | No | CSI minimal interval size in bits (default 14) |
| `indexPath` | string | No | Index path; default: filePath + .tbi or .csi |
| `sequenceColumn` | integer | No | generic: 1-based sequence name column |
| `beginColumn` | integer | No | generic: 1-based start column |
| `endColumn` | integer | No | generic: 1-based end column; 0 = none |
| `zeroBased` | boolean | No | generic: coordinates are 0-based half-open |
| `commentChar` | string | No | generic: header lines start with this character |
| `skipLines` | integer | No | generic: leading lines to skip |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `indexPath` | string | Index written |
| `format` | string | 'tbi' or 'csi' |

## Errors

| Code | Message |
|------|---------|
| 1001 | File not found |
| 1002 | Invalid preset |
| 1003 | The file is not BGZF-compressed, not sorted, or a position does not fit the index |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "tabix_index",
  "arguments": {
    "filePath": "genes.bed.gz",
    "preset": "bed"
  }
}
```

**Response:**
```json
{
  "indexPath": "genes.bed.gz.tbi",
  "format": "tbi"
}
```

## See Also

- [bgzf_compress](bgzf_compress.md)
- [tabix_query](tabix_query.md)
- [vcf_query_region](vcf_query_region.md)
