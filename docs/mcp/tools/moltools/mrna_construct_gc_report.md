# mrna_construct_gc_report

GC windows of an eight-nucleotide sequence against bounds 0.1-0.9 (research-grade, alpha, not for clinical or diagnostic use).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_construct_gc_report` |
| **Method ID** | `MrnaConstructAssembler.AnalyzeGc` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Global GC and the minimum / maximum GC of every sliding window of a coding sequence, with a breach flag against caller bounds (inclusive; a window at least as long as the sequence is the whole sequence). Report only, never a rewrite (MRNA-ASSEMBLE-001 rule R11; the default window 50 nt and bounds 0.30-0.70 are assumptions that enclose the published BNT162b2 CDS, 0.38-0.66). Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaConstructAssembler.cs#L599](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaConstructAssembler.cs#L599)
- Algorithm doc: [Mrna_Construct_Assembly](../../../algorithms/MolTools/Mrna_Construct_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `cds` | string | Yes | Coding sequence, A/C/G/T/U, any case. |
| `window` | int | No | Window in nucleotides (>= 1; default 50). |
| `min` | double | No | Lower GC bound (default 0.30). |
| `max` | double | No | Upper GC bound (default 0.70). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `globalGc` | number | GC fraction of the whole sequence. |
| `minWindowGc` | number | Lowest sliding-window GC. |
| `maxWindowGc` | number | Highest sliding-window GC. |
| `breach` | boolean | True when a window falls outside [min, max]. |

## Errors

| Code | Message |
|------|---------|
| 1001 | CDS is empty or has a character outside ACGTU. |
| 1002 | window must be at least 1. |
| 1003 | min must not exceed max. |

## Examples

### Example 1

**User Prompt:**
> GC windows of an eight-nucleotide sequence against bounds 0.1-0.9.

**Expected Tool Call:**
```json
{"tool": "mrna_construct_gc_report", "arguments": {"cds": "GCGCATAT", "window": 4, "min": 0.1, "max": 0.9}}
```

**Response (abridged):**
```json
{"globalGc": 0.5, "minWindowGc": 0.0, "maxWindowGc": 1.0, "breach": true}
```

## Performance

- **Time Complexity:** linear in the CDS length (prefix sums)

## See Also

- [mrna_construct_assemble](mrna_construct_assemble.md)
