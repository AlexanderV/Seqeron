# poly_a_trim_index

Cut index of the cutadapt --poly-a trimmer (poly_a_trim_index): the poly-A tail (>= 3 bases, error rate <= 0.2, mismatch penalty 2) as the best-scoring suffix scanned from the 3' end. revcomp = false returns the tail start (keep [0, index)); revcomp = true the poly-T head end (keep [index, length)), the variant cutadapt applies to read 2. Returns the length (revcomp = false) or 0 (true) when nothing is trimmed.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `poly_a_trim_index` |
| **Method ID** | `SequenceAssembler.PolyATrimIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Cut index of the cutadapt --poly-a trimmer (poly_a_trim_index): the poly-A tail (>= 3 bases, error rate <= 0.2, mismatch penalty 2) as the best-scoring suffix scanned from the 3' end. revcomp = false returns the tail start (keep [0, index)); revcomp = true the poly-T head end (keep [index, length)), the variant cutadapt applies to read 2. Returns the length (revcomp = false) or 0 (true) when nothing is trimmed.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3522](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3522)
- Algorithm: [Quality Trimming](../../../algorithms/Assembly/Quality_Trimming.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Read bases. |
| `revcomp` | boolean | No | false = poly-A tail (default); true = poly-T head. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `index` | integer | Cut index: tail start (keep [0, index)) with revcomp = false, head end (keep [index, length)) with revcomp = true; the read length / 0 when nothing is trimmed. |

## Errors

| Code | Message |
|------|---------|
| 4001 | sequence is null |

## Examples

### Example 1: Poly-A tail

**Tool Call:**
```json
{
  "tool": "poly_a_trim_index",
  "arguments": {
    "sequence": "ACGTAAAAAA"
  }
}
```

**Response:**
```json
{
  "index": 4
}
```

### Example 2: Poly-T head (read 2 variant)

**Tool Call:**
```json
{
  "tool": "poly_a_trim_index",
  "arguments": {
    "sequence": "TTTTACGT",
    "revcomp": true
  }
}
```

**Response:**
```json
{
  "index": 4
}
```

## References

- cutadapt `qualtrim.poly_a_trim_index` (v5.2, `--poly-a`). Oracle: `tools/review/oracles/B10/trim_nextseq_polya_oracle.py`.
- [quality_trim_reads](quality_trim_reads.md)
