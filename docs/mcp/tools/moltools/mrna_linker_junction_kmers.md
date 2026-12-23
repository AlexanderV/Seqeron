# mrna_linker_junction_kmers

Junction-spanning k-mers of an epitope pair.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_linker_junction_kmers` |
| **Method ID** | `MrnaLinkerLibrary.GetJunctionKmers` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Enumerates the k-mers of left + linker + right that span an epitope/linker boundary (windows lying entirely inside the left or the right epitope are excluded): the neo-epitope candidates a junction creates (Schubert & Kohlbacher 2016).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaLinker.cs#L174](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaLinker.cs#L174)
- Algorithm doc: [Mrna_Epitope_Linker_Library](../../../algorithms/MolTools/Mrna_Epitope_Linker_Library.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `left` | string | Yes | Left epitope. |
| `linker` | string | Yes | Linker (`None` or empty = no spacer). |
| `right` | string | Yes | Right epitope. |
| `k` | integer | Yes | k-mer length, >= 1. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `kmers` | array | {start, length, peptide}; start is 0-based in left + linker + right. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Linker cannot be null (use empty or None for no spacer). |
| 1002 | k must be at least 1. |
| 1003 | Empty epitope or residue outside the 20 standard amino acids. |

## Examples

### Example 1

**User Prompt:**
> Which 9-mers span the junction of KLLEEVLLL-HDH-ALADGVQKV?

**Expected Tool Call:**
```json
{"tool": "mrna_linker_junction_kmers", "arguments": {"left": "KLLEEVLLL", "linker": "HDH", "right": "ALADGVQKV", "k": 9}}
```

**Response (abridged):**
```json
{"kmers": [{"start": 1, "length": 9, "peptide": "LLEEVLLLH"}, "... 11 in total, last {start 11, HALADGVQK}"]}
```

## Performance

- **Time Complexity:** linear in the output size.

## See Also

- [mrna_linker_join](mrna_linker_join.md)
