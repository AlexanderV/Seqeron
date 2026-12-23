# vcf_validate

Check VCF content against VCF 4.3 and the version rules of 4.1-4.5: file (not empty, no byte order mark, final line separator), header (##fileformat, meta-information lines, required attributes, unique IDs, reserved key definitions of the declared version, assembly/pedigreeDB URLs, META/SAMPLE/PEDIGREE, ALT SV type prefixes, #CHROM line) and data lines (columns, sorted contiguous CHROM/POS, REF/ALT, INFO/FORMAT/FILTER declarations, Number and Type, genotypes, GP/CNP in 0..1), plus EBI vcf-validator record rules (no repeated or ALT=REF allele, no repeated variant, AF in 0..1, INFO CIGAR syntax) SVTYPE values, SVLEN length and sign before 4.4, AA characters, END (IMPRECISE=0; in 4.5 the longest allele), VCF 4.5 reserved definitions, local alleles and base-modification (Number=M) value counts, GT and 0..1 fractions, and, from VCFv4.4, the SVLEN, SVCLAIM, confidence-interval, tandem-repeat and PSL/PSO/PSQ rules. Reports each violation and whether htslib rejects the line.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `vcf_validate` |
| **Method ID** | `VcfParser.Validate` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Kinds: ColumnCount, InvalidChrom, InvalidPosition, InvalidId, InvalidRef, InvalidAlt, InvalidQual, InvalidFilter, InvalidKey, DuplicateKey, UndeclaredField, ValueCount, ValueType, InvalidGenotype, InvalidFileFormat, InvalidMetaLine, MissingMetaAttribute, InvalidMetaValue, DuplicateMetaId, ReservedKeyMismatch (declared versions 4.1-4.5), InvalidHeaderLine, ByteOrderMark, MissingFinalNewline, InvalidLineSeparator and InvalidCharacter (control characters in files declaring VCFv4.3+; `=` in INFO AA; white space in INFO values of 4.1/4.2), NonContiguousChrom, UnsortedPosition, DuplicateAltAllele, AltEqualsRef, DuplicateVariant, ValueOutOfRange (AF; GP/CNP from VCFv4.3), InvalidCigar, InvalidStructuralVariant (SVTYPE, END; SVLEN length before 4.4; the other rules from VCFv4.4) and InvalidPhasing (VCFv4.4+). The content must end with a line separator, as the last line of a VCF file does. Parsing tools stay lenient.

## Core Documentation Reference

- Source: [VcfParser.Validation.cs#L239](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/VcfParser.Validation.cs#L239)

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
