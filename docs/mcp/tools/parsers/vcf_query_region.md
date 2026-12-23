# vcf_query_region

Records of a BGZF-compressed VCF (.tbi/.csi) or BCF (.csi) file that overlap a region, as bcftools view -r chrom:start-end (1-based, inclusive). A non-finite QUAL is returned as null.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `vcf_query_region` |
| **Method ID** | `IndexedVcfReader.Query` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Region query on a BGZF-compressed VCF (`.tbi` / `.csi`) or a BCF (`.csi`) file, as `bcftools view -r chrom:start-end`: records overlapping the 1-based inclusive region (REF, END, SVLEN, LEN). A non-finite QUAL is returned as null. A truncated or corrupt file (BGZF without its end-of-file marker included) is an error.

## Core Documentation Reference

- Source: [IndexedVcfReader.cs#L12](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/IndexedVcfReader.cs#L12)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | Path of the .vcf.gz or .bcf file |
| `chrom` | string | Yes | Contig name; an unknown contig gives no records |
| `start` | integer | No | Region start, 1-based, inclusive (default 1) |
| `end` | integer | No | Region end, inclusive (default: end of the contig) |
| `indexPath` | string | No | Index path; default: the .csi or .tbi file next to filePath |
| `maxRecords` | integer | No | Maximum number of records returned (default 1000) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fileFormat` | string | ##fileformat |
| `sampleNames` | array | Sample names |
| `records` | array | As vcf_parse records, plus format[] and samples[] |
| `count` | integer | Records returned |
| `truncated` | boolean | True when more records follow maxRecords |

## Errors

| Code | Message |
|------|---------|
| 1001 | File not found |
| 1002 | start must be at least 1 |
| 1003 | end must not be before start |
| 1004 | No .csi or .tbi index found |
| 1005 | The index was not built for VCF |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "vcf_query_region",
  "arguments": {
    "filePath": "/data/variants.vcf.gz",
    "chrom": "chr1",
    "start": 300,
    "end": 450
  }
}
```

**Response:**
```json
{
  "fileFormat": "VCFv4.4",
  "sampleNames": [
    "NA1",
    "NA2",
    "NA3"
  ],
  "records": [
    {
      "chrom": "chr1",
      "pos": 300,
      "id": ".",
      "ref": "C",
      "alt": [
        "."
      ],
      "qual": 0,
      "filter": [],
      "info": {
        "DP": "."
      },
      "variantType": "Reference",
      "format": [
        "GT",
        "DP"
      ],
      "samples": [
        {
          "GT": "0"
        },
        {
          "GT": ".",
          "DP": "."
        },
        {
          "GT": "1"
        }
      ]
    },
    {
      "chrom": "chr1",
      "pos": 400,
      "id": "del",
      "ref": "N",
      "alt": [
        "<DEL>"
      ],
      "filter": [],
      "info": {
        "SVLEN": "-50000"
      },
      "variantType": "Symbolic",
      "format": [
        "GT"
      ],
      "samples": [
        {
          "GT": "0/1"
        },
        {
          "GT": "0/0"
        },
        {
          "GT": "0/0"
        }
      ]
    }
  ],
  "count": 2,
  "truncated": false
}
```

## See Also

- [bcf_read](bcf_read.md)
- [tabix_query](tabix_query.md)
