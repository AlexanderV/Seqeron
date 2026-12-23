# mrna_ivt_assess_linearization

Assess linearising a plasmid with one enzyme.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_ivt_assess_linearization` |
| **Method ID** | `MrnaIvtTemplate.AssessLinearization` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Site count (equal to Biopython search), run-off end = top-strand cut - ovhg, extra non-poly(A) bases (0 = scarless; BspQI/SapI in reverse orientation one base after the poly(A) give 0), overhang class and dsRNA risk of a 3' overhang (Mu 2018; NEB; Grier 2016). The transcript direction is that of the sole T7 promoter.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaIvtTemplate.cs#L266](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaIvtTemplate.cs#L266)
- Algorithm doc: [Mrna_IVT_Template_Design](../../../algorithms/MolTools/Mrna_IVT_Template_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `plasmid` | string | Yes | Plasmid DNA, top strand. |
| `poly_a_end` | integer | Yes | 0-based exclusive poly(A) end (0..length). For a reverse-strand-only promoter: first index of the poly(T) tract. |
| `enzyme` | string | Yes | Enzyme name (754 REBASE enzymes; case-insensitive). |
| `circular` | boolean | No | Circular plasmid (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `enzyme` | string | Canonical enzyme name. |
| `status` | string | Eligible | NoSite | MultipleSites | SiteInsideTranscript | TruncatesPolyA. |
| `siteCount` | integer | Sites as counted by Biopython search. |
| `runOffEnd` | integer|null | Exclusive end of the run-off template in the supplied coordinates. |
| `extraBases` | integer|null | runOffEnd - polyAEnd (0 = scarless; negative = truncated). |
| `overhang` | string | Blunt | FivePrime | ThreePrime. |
| `isTypeIIS` | boolean | Cuts outside its recognition site. |
| `dsrna3PrimeOverhangRisk` | boolean | 3' overhang (Mu 2018). |

## Errors

| Code | Message |
|------|---------|
| 1001 | Plasmid cannot be null or empty. |
| 1002 | Enzyme cannot be null or empty. |
| 1003 | Unknown restriction enzyme 'X'. |
| 1004 | poly_a_end outside 0..length. |

## Examples

### Example 1

**User Prompt:**
> Can I linearise this plasmid with BspQI after the poly(A)?

**Expected Tool Call:**
```json
{"tool": "mrna_ivt_assess_linearization", "arguments": {"plasmid": "(plasmid sequence)", "poly_a_end": 376, "enzyme": "BspQI"}}
```

**Response (abridged):**
```json
{"enzyme": "BspQI", "status": "Eligible", "siteCount": 1, "runOffEnd": 376, "extraBases": 0, "overhang": "FivePrime", "isTypeIIS": true, "dsrna3PrimeOverhangRisk": false}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_ivt_linearization_sites](mrna_ivt_linearization_sites.md)
