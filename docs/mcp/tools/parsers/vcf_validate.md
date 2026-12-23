# vcf_validate

Check VCF content against VCF 4.3: header (##fileformat, meta-information lines, required attributes, unique IDs, reserved key definitions, #CHROM line) and data lines (columns, REF/ALT, INFO/FORMAT/FILTER declarations, Number and Type, genotypes). Reports each violation and whether htslib rejects the line.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `vcf_validate` |
| **Method ID** | `VcfParser.Validate` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Kinds: ColumnCount, InvalidChrom, InvalidPosition, InvalidId, InvalidRef, InvalidAlt, InvalidQual, InvalidFilter, InvalidKey, DuplicateKey, UndeclaredField, ValueCount, ValueType, InvalidGenotype, InvalidFileFormat, InvalidMetaLine, MissingMetaAttribute, InvalidMetaValue, DuplicateMetaId, ReservedKeyMismatch (files declaring VCFv4.3), InvalidHeaderLine. Parsing tools stay lenient.

## Core Documentation Reference

- Source: [VcfParser.Validation.cs#L144](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/VcfParser.Validation.cs#L144)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | VCF content to validate |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `valid` | boolean | True when no violation was found |
| `count` | integer | Number of violations |
| `diagnostics` | array | line, kind, field, sampleIndex, rejectedByHtslib, message |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content cannot be null or empty |

## Examples

### Example 1: Number=A violation

**Expected Tool Call:**
```json
{
  "tool": "vcf_validate",
  "arguments": {
    "content": "##fileformat=VCFv4.3\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nc\t5\t.\tA\tG\t.\tPASS\tAF=0.5,0.1\n"
  }
}
```

**Response:**
```json
{
  "valid": false,
  "count": 1,
  "diagnostics": [
    {
      "line": 4,
      "kind": "ValueCount",
      "field": "AF",
      "rejectedByHtslib": false,
      "message": "'AF=0.5,0.1' has 2 values; Number=A with 1 ALT."
    }
  ]
}
```

## See Also

- [vcf_parse](vcf_parse.md)
