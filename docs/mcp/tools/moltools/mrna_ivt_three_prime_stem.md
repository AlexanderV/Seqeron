# mrna_ivt_three_prime_stem

Measure 3'-end self-complementarity of a transcript.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_ivt_three_prime_stem` |
| **Method ID** | `MrnaIvtTemplate.ThreePrimeSelfComplementarityStem` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Longest stem (at least 2 base pairs, hairpin loop at least 3 nt) closing at the 3' terminus inside the 3'-terminal window; 0 when none. Advisory: 2-3 bp 3'-end hairpins can prime RNA-templated extension (Gholamalipour 2018; Cazenave and Uhlenbeck 1994).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaIvtTemplate.cs#L230](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaIvtTemplate.cs#L230)
- Algorithm doc: [Mrna_IVT_Template_Design](../../../algorithms/MolTools/Mrna_IVT_Template_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `transcript` | string | Yes | Transcript in DNA spelling. |
| `window` | integer | No | 3'-terminal nucleotides inspected (default 20). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `stemPairs` | integer | Longest 3'-terminal stem in base pairs; 0 if none. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Transcript cannot be null or empty. |
| 1002 | window below 1. |

## Examples

### Example 1

**User Prompt:**
> Can the 3' end of this transcript fold back?

**Expected Tool Call:**
```json
{"tool": "mrna_ivt_three_prime_stem", "arguments": {"transcript": "AAAAAAAAAAAAAAAAAAAAGCCTTTTGGC"}}
```

**Response (abridged):**
```json
{"stemPairs": 3}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_ivt_template_check](mrna_ivt_template_check.md)
