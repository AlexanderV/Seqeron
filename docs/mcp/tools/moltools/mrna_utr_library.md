# mrna_utr_library

List the published mRNA UTR elements.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_utr_library` |
| **Method ID** | `MrnaUtrDesign.Library` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Lists the published UTR elements (DNA alphabet) with the citation of the opened source and their natural-gene segments: BNT162b2 5'UTR (52 nt) and 3'UTR (295 nt = AES 136 nt + mtRNR1 139 nt; WHO INN 11889), mRNA-1273 5'UTR (56 nt) and 3'UTR (116 nt; Moderna 3.2.S.1.2), human HBA1, HBA2 and HBB 5'/3'UTR (RefSeq). Optional id selects one element, optional part filters. The hBg / 2hBg 3'UTR elements are not included (source unreachable). Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaUtrDesign.cs#L97](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaUtrDesign.cs#L97)
- Algorithm doc: [Mrna_Utr_Design](../../../algorithms/MolTools/Mrna_Utr_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `id` | string | No | Optional element id, e.g. BNT162b2_5UTR (case-insensitive). |
| `part` | string | No | Optional filter: FivePrime | ThreePrime (case-insensitive). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `elements` | array | Matching library elements. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown UTR element 'X'. Expected one of: ... |
| 1002 | Unknown part 'X'. Expected: FivePrime | ThreePrime. |

## Examples

### Example 1

**User Prompt:**
> Show me the BNT162b2 3'UTR and its AES / mtRNR1 segments.

**Expected Tool Call:**
```json
{"tool": "mrna_utr_library", "arguments": {"id": "BNT162b2_3UTR"}}
```

**Response (abridged):**
```json
{"elements": [{"id": "BNT162b2_3UTR", "part": "ThreePrime", "sequence": "CTCGAGCTGGTACTGCATGCACGCAATGCTAGCTGCCCCTTTCCCGTCCTGGGTACCCCGAGTCTCCCCCGACCTCGGGTCCCAGGTATGCTCCCACCTCCACCTGCCCCACTCACCACCTCTGCTAGTTCCAGACACCTCCCAAGCACGCAGCAATGCAGCTCAAAACGCTTAGCCTAGCCACACCCCCACGGGAAACAGCAGTGATTAACCTTTAGCAATAAACGAAAGTTTAACTAAGCTATACTAACCCCAGGGTTGGTCAATTTCGTGCCAGCCACACCCTGGAGCTAGC", "source": "WHO INN 11889 positions 3880-4174 (AES + mtRNR1 segments; Xia 2021 Vaccines 9:734)", "segments": [{"name": "AES", "start": 6, "end": 142, "reference": "NM_001130.6", "identities": 134, "alignedLength": 136}, {"name": "mtRNR1", "start": 142, "end": 281, "reference": "NC_012920.1", "identities": 139, "alignedLength": 139}]}]}
```

## Performance

- **Time Complexity:** constant (ten fixed elements)

## See Also

- [mrna_utr_analyze_five_prime](mrna_utr_analyze_five_prime.md)
