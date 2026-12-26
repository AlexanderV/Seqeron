# sam_parse

Parse SAM text (SAMv1): header lines, @SQ reference dictionary, and alignment records with all 11 mandatory fields and optional TAG:TYPE:VALUE fields. Every line is validated; a violation is an error naming the line. BAM is not read.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `sam_parse` |
| **Method ID** | `SequenceIO.ReadSam` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses SAM text (SAMv1 specification): header lines, the `@SQ` reference dictionary and the alignment records with the 11 mandatory fields and optional `TAG:TYPE:VALUE` fields. Values are as written (POS/PNEXT 1-based, `*` = unavailable, RNEXT `=` = same as RNAME). Every header and returned alignment line is validated; a violation is an error naming the line. BAM is not read.

In the C# API `SequenceIO.ReadSam` and `SequenceIO.ParseSam` read the records from the reader while they are enumerated, so they can be enumerated once; a second enumeration throws `InvalidOperationException`, `ToList()` keeps the records.

## Core Documentation Reference

- Source: [SequenceIO.Sam.cs#L209](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/SequenceIO.Sam.cs#L209)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | SAM format content to parse |
| `maxRecords` | integer | No | Maximum number of alignment records returned (default 1000); lines after the cut are not validated |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `header` | array | Header lines: recordType, fields (tag -> value), comment (@CO only) |
| `references` | array | @SQ name and length |
| `records` | array | readName, flag, referenceName, position, mappingQuality, cigar, mateReferenceName, matePosition, templateLength, sequence, quality, tags {name, type, value} |
| `count` | integer | Records returned |
| `truncated` | boolean | True when more records follow maxRecords |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content cannot be null or empty |
| 1002 | maxRecords must be at least 1 |
| 1003 | SAM line N: <violation> |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "sam_parse",
  "arguments": {
    "content": "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ref\tLN:45\nr001\t99\tref\t7\t30\t8M2I4M1D3M\t=\t37\t39\tTTAGATAAAGGATACTG\t*\tNM:i:1\n"
  }
}
```

**Response:**
```json
{
  "header": [
    {
      "recordType": "HD",
      "fields": {
        "VN": "1.6",
        "SO": "coordinate"
      }
    },
    {
      "recordType": "SQ",
      "fields": {
        "SN": "ref",
        "LN": "45"
      }
    }
  ],
  "references": [
    {
      "name": "ref",
      "length": 45
    }
  ],
  "records": [
    {
      "readName": "r001",
      "flag": 99,
      "referenceName": "ref",
      "position": 7,
      "mappingQuality": 30,
      "cigar": "8M2I4M1D3M",
      "mateReferenceName": "=",
      "matePosition": 37,
      "templateLength": 39,
      "sequence": "TTAGATAAAGGATACTG",
      "quality": "*",
      "tags": [
        {
          "name": "NM",
          "type": "i",
          "value": "1"
        }
      ]
    }
  ],
  "count": 1,
  "truncated": false
}
```

## See Also

- [sam_write](sam_write.md)
