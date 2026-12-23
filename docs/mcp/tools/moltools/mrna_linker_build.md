# mrna_linker_build

Build a flexible (GGGGS)n or rigid A(EAAAK)nA linker.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_linker_build` |
| **Method ID** | `MrnaLinkerLibrary.BuildFlexibleLinker / BuildRigidLinker` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Builds a repeat linker: `flexible` = (GGGGS)n with n >= 1; `rigid` = A(EAAAK)nA with n = 2..5 (Arai 2001 via Chen, Zaro & Shen 2013).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaLinker.cs#L111](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaLinker.cs#L111)
- Algorithm doc: [Mrna_Epitope_Linker_Library](../../../algorithms/MolTools/Mrna_Epitope_Linker_Library.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `kind` | string | Yes | Linker family: flexible | rigid (case-insensitive). |
| `repeats` | integer | Yes | Number of repeats n (flexible: n >= 1; rigid: 2..5). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | The linker peptide. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Linker kind cannot be null or empty. |
| 1002 | Unknown linker kind 'X'. Expected: flexible | rigid. |
| 1003 | repeats outside the defined range (flexible n >= 1; rigid n = 2..5). |

## Examples

### Example 1

**User Prompt:**
> Give me a rigid A(EAAAK)2A linker.

**Expected Tool Call:**
```json
{"tool": "mrna_linker_build", "arguments": {"kind": "rigid", "repeats": 2}}
```

**Response (abridged):**
```json
{"sequence": "AEAAAKEAAAKA"}
```

## Performance

- **Time Complexity:** linear in the output size.

## See Also

- [mrna_linker_join](mrna_linker_join.md)
