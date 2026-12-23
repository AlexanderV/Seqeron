# mrna_construct_junction_screen

List the neo-epitope windows created by the two junctions of a three-epitope string (research-grade, alpha, not for clinical or diagnostic use).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_construct_junction_screen` |
| **Method ID** | `MrnaConstructAssembler.ScreenJunctions` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

For each of the N-1 junctions of a string-of-beads construct and each k, lists the k-mers of epitope_i + linker_i + epitope_(i+1) that span a junction (Schubert & Kohlbacher 2016, Genome Med 8:9; count = max(0, L+S+R-k+1) - max(0, L-k+1) - max(0, R-k+1), spacer length 0 legal) and flags those that also occur inside a planned epitope (MRNA-ASSEMBLE-001 rule R9). Report only: no binding prediction is made. Start is 0-based in the payload (first residue of the first epitope = 0). Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaConstructAssembler.cs#L561](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaConstructAssembler.cs#L561)
- Algorithm doc: [Mrna_Construct_Assembly](../../../algorithms/MolTools/Mrna_Construct_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `epitopes` | string[] | Yes | Planned epitopes in construct order (non-empty, the 20 standard amino acids). |
| `linkers` | string[] | No | One linker per junction (N-1 entries); 'None' or '' = no spacer. Omit to use uniform_linker. |
| `uniform_linker` | string | No | The same linker at every junction ('None' or '' = no spacer). Omit when linkers is given. Default GGGGSGGGGS. |
| `k` | int[] | No | Window sizes k (each >= 1; default [9]). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `junctions` | array | Windows spanning a junction: junction, start, k, peptide, inPlannedEpitope. |
| `count` | integer | Number of windows. |
| `flaggedCount` | integer | Windows that also occur inside a planned epitope. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Epitopes cannot be null or empty. |
| 1002 | Linker count must be N-1, or provide at most one of linkers / uniform_linker. |
| 1003 | k must be at least 1. |

## Examples

### Example 1

**User Prompt:**
> List the neo-epitope windows created by the two junctions of a three-epitope string.

**Expected Tool Call:**
```json
{"tool": "mrna_construct_junction_screen", "arguments": {"epitopes": ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"], "linkers": ["HDH", "HH"], "k": [9]}}
```

**Response (abridged):**
```json
{"count": 21, "flaggedCount": 0, "junctions": "21 windows: 11 at junction 0, 10 at junction 1"}
```

## Performance

- **Time Complexity:** O(N x k x (L + S + R))

## See Also

- [mrna_linker_join](mrna_linker_join.md)
- [mrna_construct_assemble](mrna_construct_assemble.md)
