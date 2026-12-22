# rna_reverse_complement

Reverse-complement of an RNA sequence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `rna_reverse_complement` |
| **Method ID** | `MiRnaAnalyzer.GetReverseComplement` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Returns the reverse complement over the RNA alphabet: `A↔U`, `G↔C`, DNA `T` is complemented as `A`, and
IUPAC ambiguity codes are complemented (`R↔Y`, `K↔M`, `B↔V`, `D↔H`; `S`, `W`, `N` unchanged); other
characters (gaps etc.) pass through unchanged. Input is case-insensitive; output is upper-case for recognised codes. This is the operation
used to derive a miRNA seed's target pattern (e.g. let-7a seed `GAGGUAG` → `CUACCUC`).

## Core Documentation Reference

- Source: [MiRnaAnalyzer.cs#L405](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs#L405)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA (or DNA) nucleotide sequence |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reverseComplement` | string | Reverse complement (IUPAC codes complemented; other characters pass through) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: RNA reverse complement

**User Prompt:**
> Reverse-complement AUGC.

**Response:**
```json
{ "reverseComplement": "GCAU" }
```

### Example 2: Unrecognised character passes through

```json
{ "tool": "rna_reverse_complement", "arguments": { "rnaSequence": "AXGC" } }
```

**Response:**
```json
{ "reverseComplement": "GCXU" }
```

## Performance

- **Time Complexity:** O(n) where n is sequence length
- **Space Complexity:** O(n)

## See Also

- [can_pair](can_pair.md) — Watson-Crick / wobble pairing test
- [find_mirna_target_sites](find_mirna_target_sites.md) — seed-RC-based target search
