# bcf_read

Read a BCF 2.2 file (BGZF, gzip or uncompressed) into the records vcf_parse would give for its VCF text, with FORMAT and sample values. A non-finite QUAL is returned as null.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `bcf_read` |
| **Method ID** | `BcfReader.ReadRecords` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads a BCF 2.2 file (BGZF, gzip or uncompressed). Each record equals what `vcf_parse` gives for its VCF text (htslib `vcf_format`), with FORMAT keys and per-sample values added. A non-finite QUAL is returned as null. A truncated or corrupt file (BGZF without its end-of-file marker included) is an error.

## Core Documentation Reference

- Source: [BcfReader.cs#L18](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BcfReader.cs#L18)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | Path of the BCF file |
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
| 1002 | maxRecords must be at least 1 |
| 1003 | Not a BCF file (wrong magic) |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "bcf_read",
  "arguments": {
    "filePath": "/data/variants.bcf",
    "maxRecords": 2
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
      "pos": 0,
      "id": "tel",
      "ref": "N",
      "alt": [
        "A"
      ],
      "filter": [],
      "info": {},
      "variantType": "SNP",
      "format": [
        "GT"
      ],
      "samples": [
        {
          "GT": "0|1"
        },
        {
          "GT": "1/1"
        },
        {
          "GT": "./."
        }
      ]
    },
    {
      "chrom": "chr1",
      "pos": 100,
      "id": "rs1;rs2",
      "ref": "A",
      "alt": [
        "G",
        "T"
      ],
      "qual": 29.1,
      "filter": [
        "PASS"
      ],
      "info": {
        "DP": "100000",
        "AC": "1,2",
        "AF": "0.5,1e-07",
        "NS": "alpha,beta,.",
        "CH": "x",
        "DB": "true"
      },
      "variantType": "SNP",
      "format": [
        "GT",
        "DP",
        "AD",
        "GL",
        "FT"
      ],
      "samples": [
        {
          "GT": "0|1",
          "DP": "12",
          "AD": "5,7,.",
          "GL": "-0.1,-2,-30,-1,-2,-3",
          "FT": "PASS"
        },
        {
          "GT": "1/2",
          "DP": ".",
          "AD": ".",
          "GL": ".",
          "FT": "q10"
        },
        {
          "GT": ".",
          "DP": "100",
          "AD": "40000,3,2",
          "GL": "0,inf,nan,-inf,.,1e+06",
          "FT": "."
        }
      ]
    }
  ],
  "count": 2,
  "truncated": true
}
```

## See Also

- [vcf_query_region](vcf_query_region.md)
- [vcf_parse](vcf_parse.md)
