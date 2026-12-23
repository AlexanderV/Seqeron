# contig_assemble

Build the sequence of GenBank CONTIG / EMBL CO records (join of accession.version spans, complement, gaps) from the referenced sequences supplied as FASTA. No network access; a missing or short entry is an error.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `contig_assemble` |
| **Method ID** | `GenBankParser.AssembleContig` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Also uses `EmblParser.AssembleContig`. The FASTA ID must equal the name used in the expression (`AB000001.1` when a version is stated). `gap(n)` / `gap(unkn100)` write N of that length; `gap()` needs `unknownGapLength`. The assembled sequence is upper case; a length different from the LOCUS/ID length is listed in `diagnostics`. A referenced entry that is itself a CON record must be supplied already assembled. A partial assembly is never returned. Spans and gaps adding up to more than 1,073,741,791 residues (the longest string) are an error.

## Core Documentation Reference

- Source: [GenBankParser.cs#L340](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/GenBankParser.cs#L340)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | GenBank or EMBL content with CON records |
| `referencesFasta` | string | Yes | FASTA of the referenced entries |
| `format` | string | No | Flat file format |
| `unknownGapLength` | integer | No | Number of N for gap() |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `records` | array | accession, length, sequence, diagnostics |
| `count` | integer | Number of assembled records |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content cannot be null or empty |
| 1002 | Referenced sequences cannot be null or empty / duplicated |
| 1003 | Entry cannot be resolved, is too short, or the expression is malformed |
| 1004 | No record with a CONTIG / CO line was found |

## Examples

### Example 1: Assemble a CON record

**Expected Tool Call:**
```json
{
  "tool": "contig_assemble",
  "arguments": {
    "content": "LOCUS       CON1                      12 bp    DNA     linear   CON 01-JAN-2000\nACCESSION   CON1\nCONTIG      join(AB1.1:1..4,gap(2),complement(AB2.1:1..6))\n//\n",
    "referencesFasta": ">AB1.1\nAACCGG\n>AB2.1\nAAACGT\n"
  }
}
```

**Response:**
```json
{
  "records": [
    {
      "accession": "CON1",
      "length": 12,
      "sequence": "AACCNNACGTTT",
      "diagnostics": []
    }
  ],
  "count": 1
}
```

## See Also

- [genbank_parse](genbank_parse.md)
- [embl_parse](embl_parse.md)
