# mrna_construct_verify_round_trip

Check that the CDS ATGAAATGATGA (two tandem stops) translates to MK (research-grade, alpha, not for clinical or diagnostic use).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_construct_verify_round_trip` |
| **Method ID** | `MrnaConstructAssembler.VerifyRoundTrip` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Translates a coding sequence (DNA or RNA, including its stop codons) and compares it with the planned protein (MRNA-ASSEMBLE-001 rules R4, R7; reference implementation Biopython 1.89 translate): ATG start (a TTG/CTG start is refused although Biopython accepts it), length a multiple of three, a terminal run of stop codons (the two tandem stops TGATGA of BNT162b2 are one valid run), no stop before that run, translation equal to the plan. Failures are Error issues NOT_MULTIPLE_OF_THREE, NO_START_ATG, INTERNAL_STOP (codon index), NO_TERMINAL_STOP, PROTEIN_MISMATCH; nothing is repaired. Optional epitope spans cut the translation into the recovered epitopes. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaConstructAssembler.cs#L512](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaConstructAssembler.cs#L512)
- Algorithm doc: [Mrna_Construct_Assembly](../../../algorithms/MolTools/Mrna_Construct_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `cds` | string | Yes | Coding sequence including the stop codon(s), A/C/G/T/U, any case. |
| `planned_protein` | string | Yes | Planned protein without stop (one-letter). |
| `epitope_spans` | SpanDto[] | No | Optional epitope spans in the protein (0-based, end-exclusive) from which the recovered epitopes are cut. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `translatedToStop` | string | Translation up to the first stop. |
| `translatedFull` | string | Full translation with stops as *. |
| `matches` | boolean | Translation to the first stop equals the planned protein. |
| `startsWithAtg` | boolean | First codon is ATG. |
| `stopCodonCount` | integer | Length of the terminal run of stop codons. |
| `internalStopIndex` | integer|null | Codon index of the first stop before the terminal run. |
| `frameOk` | boolean | Length is a multiple of three. |
| `recoveredEpitopes` | array | Epitopes cut at the supplied spans. |
| `issues` | array | Error issues. |
| `isValid` | boolean | True when no issue has severity Error. |

## Errors

| Code | Message |
|------|---------|
| 1001 | CDS or planned protein is empty. |
| 1002 | Character outside ACGTU, or a span outside the planned protein. |

## Examples

### Example 1

**User Prompt:**
> Check that the CDS ATGAAATGATGA (two tandem stops) translates to MK.

**Expected Tool Call:**
```json
{"tool": "mrna_construct_verify_round_trip", "arguments": {"cds": "ATGAAATGATGA", "planned_protein": "MK"}}
```

**Response (abridged):**
```json
{"translatedToStop": "MK", "translatedFull": "MK**", "matches": true, "startsWithAtg": true, "stopCodonCount": 2, "internalStopIndex": null, "frameOk": true, "recoveredEpitopes": [], "issues": [], "isValid": true}
```

## Performance

- **Time Complexity:** linear in the CDS length

## See Also

- [mrna_construct_assemble](mrna_construct_assemble.md)
