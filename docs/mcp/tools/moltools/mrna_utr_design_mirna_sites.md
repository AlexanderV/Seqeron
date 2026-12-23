# mrna_utr_design_mirna_sites

Design miRNA detargeting sites.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_utr_design_mirna_sites` |
| **Method ID** | `MrnaUtrDesign.DesignTargetSites` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Designs perfectly complementary miRNA target sites for the 3'UTR (detargeting): the reverse complement of the whole mature miRNA repeated copies times, joined by an optional spacer; RNA alphabet (Brown 2006 Nat Med 12:585; Jain 2018 Nucleic Acid Ther 28:285). Copies and spacer are caller choices. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaUtrDesign.cs#L250](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaUtrDesign.cs#L250)
- Algorithm doc: [Mrna_Utr_Design](../../../algorithms/MolTools/Mrna_Utr_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mirna_name` | string | Yes | miRNA name, e.g. hsa-miR-122-5p. |
| `mirna_sequence` | string | Yes | Mature miRNA sequence (RNA or DNA alphabet). |
| `copies` | integer | Yes | Number of site copies (>= 1). |
| `spacer` | string | No | Spacer between copies (ACGU/T; default none). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | Designed sites, RNA alphabet. |
| `copies` | integer | Number of copies. |
| `length` | integer | Length of the design in nt. |

## Errors

| Code | Message |
|------|---------|
| 1001 | miRNA sequence cannot be null or empty. |
| 1002 | copies must be at least 1. |
| 1003 | Spacer outside ACGTU. |

## Examples

### Example 1

**User Prompt:**
> Design two miR-122 detargeting sites separated by AAAA.

**Expected Tool Call:**
```json
{"tool": "mrna_utr_design_mirna_sites", "arguments": {"mirna_name": "hsa-miR-122-5p", "mirna_sequence": "UGGAGUGUGACAAUGGUGUUUG", "copies": 2, "spacer": "AAAA"}}
```

**Response (abridged):**
```json
{"sequence": "CAAACACCAUUGUCACACUCCAAAAACAAACACCAUUGUCACACUCCA", "copies": 2, "length": 48}
```

## Performance

- **Time Complexity:** linear in the output length

## See Also

- [mrna_utr_screen_mirna_sites](mrna_utr_screen_mirna_sites.md)
