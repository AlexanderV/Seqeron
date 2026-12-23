# mrna_polya_build

Build a poly(A) tail with its DNA encodings.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_polya_build` |
| **Method ID** | `MrnaTailCap.BuildSegmentedPolyATail` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Give exactly one of: length (homopolymer An; A120 is the reference, Holtkamp 2006), segment_lengths + spacers (segmented tail of Trepotec 2019; spacers = segments-1 or one reused), or preset 'bnt162b2' (A30 + GCAUAUGACU + A70 = 110 nt, EP 3 167 059 B1). Returns the RNA tail, the coding-strand DNA and the template-strand DNA (reverse complement; poly(A) appears as poly(T)).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaTailCap.cs#L189](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaTailCap.cs#L189)
- Algorithm doc: [Mrna_Cap_And_PolyA_Tail](../../../algorithms/MolTools/Mrna_Cap_And_PolyA_Tail.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `length` | integer | No | Homopolymer length (>= 1). |
| `segment_lengths` | integer[] | No | A segment lengths (each >= 1). |
| `spacers` | string[] | No | Spacers (segments-1, or one reused; A, C, G, U/T). |
| `preset` | string | No | 'bnt162b2'. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tailRna` | string | RNA tail. |
| `codingStrandDna` | string | U replaced by T. |
| `templateStrandDna` | string | Reverse complement, 5'->3'. |
| `length` | integer | Tail length. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Provide exactly one of length, segment_lengths (+ spacers) or preset. |
| 1002 | Unknown preset 'X'. Expected: bnt162b2. |
| 1003 | Spacer count must be 1 (reused) or segments-1. |
| 1004 | Length or segment shorter than 1. |

## Examples

### Example 1

**User Prompt:**
> Build the BNT162b2 poly(A) tail and its template strand.

**Expected Tool Call:**
```json
{"tool": "mrna_polya_build", "arguments": {"preset": "bnt162b2"}}
```

**Response (abridged):**
```json
{"tailRna": "A30 GCAUAUGACU A70 (110 nt)", "codingStrandDna": "A30 GCATATGACT A70", "templateStrandDna": "T70 AGTCATATGC T30", "length": 110}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_polya_analyze](mrna_polya_analyze.md)
