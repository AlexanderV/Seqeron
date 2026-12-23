# bcf_write

Encode VCF text as a BCF 2.2 file, as bcftools view -Ob (or -Ou). Every contig, FILTER, INFO and FORMAT used must be declared in the header. Creates or overwrites the file; nothing is written when a record is invalid.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `bcf_write` |
| **Method ID** | `BcfWriter.WriteVcfLine` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Records are encoded with the htslib rules (integer widths, dictionaries, GT encoding), so the uncompressed BCF bytes equal those of bcftools for the same VCF. compressed=false writes plain BCF bytes without BGZF framing. Index the compressed result with tabix_index preset "bcf".

## Core Documentation Reference

- Source: [BcfWriter.cs#L74](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BcfWriter.cs#L74)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | File path to write BCF output |
| `content` | string | Yes | VCF format content to write (header and records) |
| `compressed` | boolean | No | BGZF-compress the output (default true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `filePath` | string | File written |
| `recordsWritten` | integer | Records |
| `compressed` | boolean | BGZF-compressed |

## Errors

| Code | Message |
|------|---------|
| 1001 | filePath cannot be null or empty |
| 1002 | content cannot be null or empty |
| 1003 | Undeclared contig/FILTER/INFO/FORMAT or invalid record |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "bcf_write",
  "arguments": {
    "filePath": "out.bcf",
    "content": "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\trs1\tA\tG\t50\tPASS\t.\n"
  }
}
```

**Response:**
```json
{
  "filePath": "out.bcf",
  "recordsWritten": 1,
  "compressed": true
}
```

## See Also

- [bcf_read](bcf_read.md)
- [tabix_index](tabix_index.md)
- [vcf_write](vcf_write.md)
