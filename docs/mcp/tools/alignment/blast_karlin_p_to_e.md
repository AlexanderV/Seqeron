# blast_karlin_p_to_e

BLAST_KarlinPtoE (ncbi_math / blast_stat.c): E = -ln(1 - p), computed with the BLAST_Log1p series so tiny p keep their precision (p = 1 gives INT4_MAX = 2147483647; p outside [0, 1] gives INT4_MIN = -2147483648, as BLAST). The sum-statistics conversion of blast_sum_statistics.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `blast_karlin_p_to_e` |
| **Method ID** | `BlastSumStatistics.KarlinPtoE` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

BLAST_KarlinPtoE (ncbi_math / blast_stat.c): E = -ln(1 - p), computed with the BLAST_Log1p series so tiny p keep their precision (p = 1 gives INT4_MAX = 2147483647; p outside [0, 1] gives INT4_MIN = -2147483648, as BLAST). The sum-statistics conversion of blast_sum_statistics.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BlastSumStatistics.cs#L41](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BlastSumStatistics.cs#L41)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `p` | number | Yes | P-value in [0, 1]. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `eValue` | number | E = -ln(1 - p) (BLAST_KarlinPtoE). |

## Errors

None: every input in range is valid; out-of-range input is reported through the result (see Description).

## Examples

### Example 1: p = 0.5

**Tool Call:**
```json
{
  "tool": "blast_karlin_p_to_e",
  "arguments": {
    "p": 0.5
  }
}
```

**Result:**
eValue 0.6931471805599453 (ln 2)

### Example 2: p = 1

**Tool Call:**
```json
{
  "tool": "blast_karlin_p_to_e",
  "arguments": {
    "p": 1
  }
}
```

**Result:**
eValue 2147483647 (INT4_MAX, as BLAST)

## References

- NCBI BLAST+ blast_stat.c BLAST_KarlinPtoE, ncbi_math.c BLAST_Log1p.
