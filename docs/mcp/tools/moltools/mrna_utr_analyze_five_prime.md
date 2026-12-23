# mrna_utr_analyze_five_prime

Analyse a 5'UTR: Kozak context, upstream AUGs and structure.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_utr_analyze_five_prime` |
| **Method ID** | `MrnaUtrDesign.AnalyzeFivePrimeUtr` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Analyses a 5'UTR in front of a CDS: Kozak context of the CDS start (-6..-1, AUG, +4, +5; -3R/+4G class Strong/Adequate/Weak after Noderer 2014; matches to GCCRCC+G of Kozak 1987 and RYMRMV+GC of Noderer 2014), every upstream AUG with its frame, first in-frame stop and kind (UpstreamOrf closed uORF, OverlappingOrf out-of-frame oORF, InFrameExtension; Johnstone 2016, Calvo 2009), and the MFE of the UTR and of UTR + first CDS nucleotides classified Low / TransitionBand (-25..-35) / High / Blocking (<= -50 kcal/mol; Kozak 1986, Babendure 2006; cut points are assumptions). The class is a rule of thumb, not a quantitative efficiency. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaUtrDesign.cs#L221](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaUtrDesign.cs#L221)
- Algorithm doc: [Mrna_Utr_Design](../../../algorithms/MolTools/Mrna_Utr_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `five_prime_utr` | string | Yes | 5'UTR sequence (DNA or RNA alphabet, any case; empty allowed). |
| `cds` | string | Yes | CDS or its head; must start with AUG/ATG, at least 3 nt. |
| `cds_head_length` | integer | No | Number of CDS nucleotides folded together with the UTR (default 30, clipped to the CDS length). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `utr` | string | The 5'UTR, upper-case RNA alphabet. |
| `kozak` | object |  |
| `upstreamAugs` | array | Every AUG of the 5'UTR in increasing start. |
| `structure` | object | Structure check. |

## Errors

| Code | Message |
|------|---------|
| 1001 | 5'UTR cannot be null. |
| 1002 | CDS cannot be null or empty. |
| 1003 | cds_head_length must be non-negative. |
| 1004 | The CDS must start with AUG. |
| 1005 | Character outside ACGTU. |

## Examples

### Example 1

**User Prompt:**
> Check this 5'UTR for upstream AUGs and the Kozak context of the CDS start.

**Expected Tool Call:**
```json
{"tool": "mrna_utr_analyze_five_prime", "arguments": {"five_prime_utr": "AAAUGGCCUAACC", "cds": "AUGGCUGAAGCUGCCGAAGGCUAA"}}
```

**Response (abridged):**
```json
{"utr": "AAAUGGCCUAACC", "kozak": {"augIndex": 13, "context": "CUAACCAUGGC", "minusThree": "A", "plusFour": "G", "strength": "Strong", "consensusMatches": 4, "nodererMotifMatches": 7}, "upstreamAugs": [{"start": 2, "frame": 2, "stopEnd": 11, "kind": "UpstreamOrf", "context": {"augIndex": 2, "context": "----AAAUGGC", "minusThree": null, "plusFour": "G", "strength": "Adequate", "consensusMatches": 1, "nodererMotifMatches": 4}}], "structure": {"mfeUtr": 0, "dotBracketUtr": ".............", "mfeWithCdsHead": -10.61, "dotBracketWithCdsHead": "...((((((.....((((.......)))).)))))).", "cdsHeadLength": 24, "risk": "Low"}}
```

## Performance

- **Time Complexity:** Zuker fold of the 5'UTR (+ CDS head); cubic in the window length

## See Also

- [mrna_utr_library](mrna_utr_library.md)
- [mrna_utr_screen_mirna_sites](mrna_utr_screen_mirna_sites.md)
