# mrna_linker_join

Join epitopes with linkers into a string-of-beads protein.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_linker_join` |
| **Method ID** | `MrnaLinkerLibrary.Join` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Assembles a polyepitope string-of-beads protein: N epitopes joined by N-1 linkers (Schubert & Kohlbacher 2016). Give either `linkers` (one per junction) or `uniform_linker` (same spacer everywhere); `None` (pVACvector) or an empty string is no spacer. Returns the sequence and 0-based end-exclusive spans.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaLinker.cs#L130](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaLinker.cs#L130)
- Algorithm doc: [Mrna_Epitope_Linker_Library](../../../algorithms/MolTools/Mrna_Epitope_Linker_Library.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `epitopes` | string[] | Yes | Epitope peptides in order (non-empty, 20 standard amino acids; lower case accepted). |
| `linkers` | string[] | No | One linker per junction (N-1); `None` or `` = no spacer. Exactly one of `linkers` / `uniform_linker`. |
| `uniform_linker` | string | No | The same linker at every junction. Exactly one of `linkers` / `uniform_linker`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | Joined protein. |
| `epitopeSpans` | array | {start, end} per epitope, 0-based, end-exclusive. |
| `linkerSpans` | array | {start, end} per junction; empty span for no spacer. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Epitopes cannot be null or empty. |
| 1002 | Provide exactly one of linkers or uniform_linker. |
| 1003 | N epitopes need N-1 linkers, or a residue outside the 20 standard amino acids. |

## Examples

### Example 1

**User Prompt:**
> Join KLLEEVLLL, ALADGVQKV and SVASTTTGV with the linkers HDH and HH.

**Expected Tool Call:**
```json
{"tool": "mrna_linker_join", "arguments": {"epitopes": ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"], "linkers": ["HDH", "HH"]}}
```

**Response (abridged):**
```json
{"sequence": "KLLEEVLLLHDHALADGVQKVHHSVASTTTGV", "epitopeSpans": [{"start": 0, "end": 9}, {"start": 12, "end": 21}, {"start": 23, "end": 32}], "linkerSpans": [{"start": 9, "end": 12}, {"start": 21, "end": 23}]}
```

## Performance

- **Time Complexity:** linear in the output size.

## See Also

- [mrna_linker_junction_kmers](mrna_linker_junction_kmers.md)
- [mrna_signal_insert](mrna_signal_insert.md)
