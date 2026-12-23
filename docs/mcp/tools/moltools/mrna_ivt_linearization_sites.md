# mrna_ivt_linearization_sites

List eligible linearisation enzymes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_ivt_linearization_sites` |
| **Method ID** | `MrnaIvtTemplate.FindLinearizationSites` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Eligible enzymes (unique site, run-off at or after the poly(A) end), ordered: extra bases = 0 first, then blunt or 5' overhang before 3' overhang, then extra bases, then name. Default panel = all 754 REBASE enzymes.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaIvtTemplate.cs#L287](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaIvtTemplate.cs#L287)
- Algorithm doc: [Mrna_IVT_Template_Design](../../../algorithms/MolTools/Mrna_IVT_Template_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `plasmid` | string | Yes | Plasmid DNA, top strand. |
| `poly_a_end` | integer | Yes | 0-based exclusive poly(A) end. For a reverse-strand-only promoter: first index of the poly(T) tract. |
| `circular` | boolean | No | Circular plasmid (default true). |
| `enzymes` | string[] | No | Optional enzyme panel. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `candidates` | object[] | Eligible assessments (fields as mrna_ivt_assess_linearization). |

## Errors

| Code | Message |
|------|---------|
| 1001 | Plasmid cannot be null or empty. |
| 1002 | Unknown restriction enzyme 'X'. |
| 1003 | poly_a_end outside 0..length. |

## Examples

### Example 1

**User Prompt:**
> Which enzymes can linearise this IVT plasmid right after the poly(A)?

**Expected Tool Call:**
```json
{"tool": "mrna_ivt_linearization_sites", "arguments": {"plasmid": "(plasmid sequence)", "poly_a_end": 376}}
```

**Response (abridged):**
```json
{"candidates": [{"enzyme": "BspQI", "status": "Eligible", "siteCount": 1, "runOffEnd": 376, "extraBases": 0, "overhang": "FivePrime", "isTypeIIS": true, "dsrna3PrimeOverhangRisk": false}]}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_ivt_assess_linearization](mrna_ivt_assess_linearization.md)
- [mrna_ivt_template_check](mrna_ivt_template_check.md)
