# mrna_cap_start_check

Check an IVT template start against a cap analogue.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_cap_start_check` |
| **Method ID** | `MrnaTailCap.AnalyzeTranscriptionStart` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Finds the T7 class III promoter TAATACGACTCACTATA (first occurrence defines +1), reads +1+2 and validates it against the cap analogue: ARCA needs G at +1; CleanCap AG and the BNT162b2 analogue need AG (TriLink N-7113); trinucleotide m7GpppN(m)pG needs N+G (Sikorski 2020). Warnings: non-purine +1, AG start without AG cap, GGG slippage, low capping of pyrimidine-first trinucleotides (Imburgio 2000; Kuzmine 2003). Compatible = no Error issue.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaTailCap.cs#L127](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaTailCap.cs#L127)
- Algorithm doc: [Mrna_Cap_And_PolyA_Tail](../../../algorithms/MolTools/Mrna_Cap_And_PolyA_Tail.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `template` | string | Yes | Template coding strand, 5'->3' (U read as T; case-insensitive). |
| `analogue` | string | No | none | arca | cleancap_ag | cleancap_ag_3ome | bnt162b2 | trinucleotide (default none). |
| `first_nucleotide` | string | No | A, C, G, T/U; required for trinucleotide. |
| `with_2ome` | boolean | No | Trinucleotide with 2'-O-methyl (Cap1, default true); false = Cap0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `promoterIndex` | integer | 0-based index of the promoter, -1 if absent. |
| `initiator` | string | Template +1+2. |
| `requiredInitiator` | string | Initiator the analogue requires (empty for none). |
| `capType` | string | None | Cap0 | Cap1 | Cap2. |
| `isCompatible` | boolean | True iff no Error issue. |
| `issues` | object[] | Coded issues {code, severity, message}. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Template cannot be null or empty. |
| 1002 | Unknown analogue 'X'. Expected: none | arca | cleancap_ag | cleancap_ag_3ome | bnt162b2 | trinucleotide. |
| 1003 | first_nucleotide (one of A, C, G, T, U) is required for a trinucleotide. |

## Examples

### Example 1

**User Prompt:**
> Does this template start work with CleanCap AG? TAATACGACTCACTATAGGGCCACC

**Expected Tool Call:**
```json
{"tool": "mrna_cap_start_check", "arguments": {"template": "TAATACGACTCACTATAGGGCCACC", "analogue": "cleancap_ag"}}
```

**Response (abridged):**
```json
{"promoterIndex": 0, "initiator": "GG", "requiredInitiator": "AG", "capType": "Cap1", "isCompatible": false, "issues": [{"code": "INITIATOR_MISMATCH", "severity": "Error", "message": "..."}, {"code": "START_GGG_SLIPPAGE", "severity": "Warning", "message": "..."}]}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_polya_analyze](mrna_polya_analyze.md)
