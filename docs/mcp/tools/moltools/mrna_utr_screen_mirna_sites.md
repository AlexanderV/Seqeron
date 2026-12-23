# mrna_utr_screen_mirna_sites

Screen a 3'UTR for miRNA target sites.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_utr_screen_mirna_sites` |
| **Method ID** | `MrnaUtrDesign.ScreenMiRnaSites` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Screens a 3'UTR for target sites of the given mature miRNAs with the canonical site finder (8mer, 7mer-m8, 7mer-A1, 6mer, offset 6mer; Bartel 2009; TargetScan-style scores): one entry per miRNA in input order. Use it to check that a vaccine 3'UTR carries no site of a detargeting miRNA (miR-122, miR-142; Brown 2006) or to verify a designed site. Positions are 0-based, end inclusive. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaUtrDesign.cs#L233](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaUtrDesign.cs#L233)
- Algorithm doc: [Mrna_Utr_Design](../../../algorithms/MolTools/Mrna_Utr_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `three_prime_utr` | string | Yes | 3'UTR sequence (DNA or RNA alphabet, any case). |
| `mirnas` | array | Yes | Mature miRNAs as {name, sequence} objects (miRBase, RNA or DNA alphabet). |
| `min_score` | number | No | Minimum predicted-repression score of a reported site (default 0 = all). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `screens` | array | One entry per miRNA, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | 3'UTR cannot be null or empty. |
| 1002 | At least one miRNA is required. |
| 1003 | Every miRNA needs a non-empty sequence. |
| 1004 | Character outside ACGTU. |

## Examples

### Example 1

**User Prompt:**
> Does this 3'UTR contain a miR-122 target site?

**Expected Tool Call:**
```json
{"tool": "mrna_utr_screen_mirna_sites", "arguments": {"three_prime_utr": "GCGCGCCAAACACCAUUGUCACACUCCACGCGCG", "mirnas": [{"name": "hsa-miR-122-5p", "sequence": "UGGAGUGUGACAAUGGUGUUUG"}]}}
```

**Response (abridged):**
```json
{"screens": [{"miRnaName": "hsa-miR-122-5p", "sites": [{"start": 20, "end": 27, "type": "Seed8mer", "targetSequence": "CAAACACCAUUGUCACACUCCA", "seedMatchLength": 8, "score": 0.2779, "contextScore": -0.2779}]}]}
```

## Performance

- **Time Complexity:** linear in the UTR length per miRNA

## See Also

- [mrna_utr_design_mirna_sites](mrna_utr_design_mirna_sites.md)
