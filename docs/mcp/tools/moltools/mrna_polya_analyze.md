# mrna_polya_analyze

Diagnose a poly(A) tail.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_polya_analyze` |
| **Method ID** | `MrnaTailCap.AnalyzeTail` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Length, A-run lengths, longest A run, non-A elements (start and end with a non-A, no internal run of 4 or more A; 1-based start), open 3' end, and coded advisory issues: longest A run below 12 (PABP) or above 70 (assumption), masked non-A 3' end (Holtkamp 2006), non-A element outside positions 21..80 or flanked by fewer than 20 A (EP 3 167 059 B1), length below the A120 reference (Info), EMPTY_TAIL / INVALID_CHARACTER (Error).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaTailCap.cs#L254](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaTailCap.cs#L254)
- Algorithm doc: [Mrna_Cap_And_PolyA_Tail](../../../algorithms/MolTools/Mrna_Cap_And_PolyA_Tail.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `tail` | string | Yes | Tail sequence (A, C, G, U/T; case-insensitive). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `length` | integer | Tail length. |
| `aRuns` | integer[] | Lengths of all maximal A runs. |
| `longestARun` | integer | Longest A run. |
| `nonAElements` | object[] | Elements {start (1-based), length, sequence}. |
| `hasOpenThreePrimeEnd` | boolean | True if the last nucleotide is A. |
| `issues` | object[] | Coded issues {code, severity, message}. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Tail cannot be null. |

## Examples

### Example 1

**User Prompt:**
> Check this tail: 30 A, GCAUAUGACU, 70 A.

**Expected Tool Call:**
```json
{"tool": "mrna_polya_analyze", "arguments": {"tail": "A30 GCAUAUGACU A70 (written out in full)"}}
```

**Response (abridged):**
```json
{"length": 110, "aRuns": [30, 1, 1, 1, 70], "longestARun": 70, "nonAElements": [{"start": 31, "length": 10, "sequence": "GCAUAUGACU"}], "hasOpenThreePrimeEnd": true, "issues": [{"code": "LENGTH_BELOW_120", "severity": "Info", "message": "..."}]}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_cap_start_check](mrna_cap_start_check.md)
- [mrna_polya_build](mrna_polya_build.md)
