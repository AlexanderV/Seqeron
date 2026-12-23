# tabix_query

Lines of a BGZF-compressed, tabix/CSI-indexed tab-delimited file (BED, GFF, SAM, VCF or generic) that overlap a region, as tabix file seq:start-end (1-based, inclusive, whatever the file's own convention), with the header lines and indexed sequence names.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `tabix_query` |
| **Method ID** | `TabixReader.Query` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Region query on a BGZF-compressed, tabix- or CSI-indexed file (BED, GFF, SAM, VCF, generic), returning the lines `tabix file seq:start-end` returns. The region is 1-based inclusive whatever the file convention; the column layout comes from the index. For BCF use `vcf_query_region`. A truncated or corrupt file (BGZF without its end-of-file marker included) is an error.

## Core Documentation Reference

- Source: [TabixReader.cs#L10](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/TabixReader.cs#L10)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | Path of the BGZF-compressed file |
| `sequence` | string | Yes | Sequence name; an unknown name gives no lines |
| `start` | integer | No | Region start, 1-based, inclusive (default 1) |
| `end` | integer | No | Region end, inclusive (default: end of the sequence) |
| `indexPath` | string | No | Index path; default: the .csi or .tbi file next to filePath |
| `maxRecords` | integer | No | Maximum number of lines returned (default 1000) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequenceNames` | array | Indexed sequence names |
| `headerLines` | array | Leading meta lines (tabix -H) |
| `lines` | array | Matching lines as stored |
| `count` | integer | Lines returned |
| `truncated` | boolean | True when more lines follow maxRecords |

## Errors

| Code | Message |
|------|---------|
| 1001 | File not found |
| 1002 | start must be at least 1 |
| 1003 | end must not be before start |
| 1004 | No .csi or .tbi index found |
| 1005 | The index has no column layout (a BCF index?) |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "tabix_query",
  "arguments": {
    "filePath": "/data/genes.gff.gz",
    "sequence": "c1",
    "start": 500,
    "end": 600
  }
}
```

**Response:**
```json
{
  "sequenceNames": [
    "c1",
    "c2"
  ],
  "headerLines": [
    "##gff-version 3"
  ],
  "lines": [
    "c1\tsrc\tgene\t77\t577\t.\t+\t.\tID=g0",
    "c1\tsrc\tgene\t128\t628\t.\t+\t.\tID=g1",
    "c1\tsrc\tgene\t556\t30556\t.\t+\t.\tID=g2"
  ],
  "count": 3,
  "truncated": false
}
```

## See Also

- [vcf_query_region](vcf_query_region.md)
- [bigbed_read](bigbed_read.md)
