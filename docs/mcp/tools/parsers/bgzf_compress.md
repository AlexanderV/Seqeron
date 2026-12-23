# bgzf_compress

Compress a file in BGZF, the block gzip format of bgzip (65280-byte blocks and the EOF marker), so that it can be indexed with tabix_index. Creates or overwrites the output file.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `bgzf_compress` |
| **Method ID** | `BgzfWriter.CompressFile` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Writes BGZF (SAMv1 4.1) with the block size and end-of-file marker of htslib. The result is read by bgzip, gzip, htslib and the Seqeron readers. The compressed bytes are not identical to bgzip output because the deflate implementation differs.

## Core Documentation Reference

- Source: [BgzfWriter.cs#L47](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BgzfWriter.cs#L47)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `inputPath` | string | Yes | Path of the file to compress |
| `outputPath` | string | Yes | Path of the BGZF file to write, e.g. input.vcf.gz |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `outputPath` | string | File written |
| `uncompressedBytes` | integer | Input size |
| `compressedBytes` | integer | Output size |

## Errors

| Code | Message |
|------|---------|
| 1001 | File not found |
| 1002 | outputPath must differ from the input file |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "bgzf_compress",
  "arguments": {
    "inputPath": "genes.bed",
    "outputPath": "genes.bed.gz"
  }
}
```

**Response:**
```json
{
  "outputPath": "genes.bed.gz",
  "uncompressedBytes": 24,
  "compressedBytes": 73
}
```

## See Also

- [tabix_index](tabix_index.md)
- [tabix_query](tabix_query.md)
