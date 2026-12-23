# mrna_ivt_template_check

One-call IVT plasmid design check.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_ivt_template_check` |
| **Method ID** | `MrnaIvtTemplate.AnalyzeTemplate` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Promoters, termination signals in the transcript (+1 up to the poly(A) end), the 3'-end stem, the eligible linearisation enzymes and warnings (no promoter, no eligible enzyme, termination signal, 3' stem). Composition of the other mrna_ivt_* tools.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaIvtTemplate.cs#L379](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaIvtTemplate.cs#L379)
- Algorithm doc: [Mrna_IVT_Template_Design](../../../algorithms/MolTools/Mrna_IVT_Template_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `plasmid` | string | Yes | Plasmid DNA, top strand. |
| `poly_a_end` | integer | Yes | 0-based exclusive poly(A) end. For a reverse-strand-only promoter: first index of the poly(T) tract. |
| `circular` | boolean | No | Circular plasmid (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `promoters` | object[] | As mrna_ivt_find_promoters. |
| `terminationSignals` | object[] | As mrna_ivt_termination_signals. |
| `threePrimeStemPairs` | integer | As mrna_ivt_three_prime_stem. |
| `linearization` | object[] | As mrna_ivt_linearization_sites. |
| `warnings` | string[] | Advisory messages. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Plasmid cannot be null or empty. |
| 1002 | poly_a_end outside 0..length. |

## Examples

### Example 1

**User Prompt:**
> Check my IVT plasmid design.

**Expected Tool Call:**
```json
{"tool": "mrna_ivt_template_check", "arguments": {"plasmid": "(plasmid sequence)", "poly_a_end": 376}}
```

**Response (abridged):**
```json
{"promoters": [{"start": 0, "transcriptionStart": 17, "isForwardStrand": true, "matched": "TAATACGACTCACTATAG", "mismatches": 0}], "terminationSignals": [], "threePrimeStemPairs": 0, "linearization": [{"enzyme": "BspQI", "status": "Eligible", "siteCount": 1, "runOffEnd": 376, "extraBases": 0, "overhang": "FivePrime", "isTypeIIS": true, "dsrna3PrimeOverhangRisk": false}], "warnings": []}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_ivt_find_promoters](mrna_ivt_find_promoters.md)
- [mrna_ivt_termination_signals](mrna_ivt_termination_signals.md)
- [mrna_ivt_three_prime_stem](mrna_ivt_three_prime_stem.md)
- [mrna_ivt_linearization_sites](mrna_ivt_linearization_sites.md)
