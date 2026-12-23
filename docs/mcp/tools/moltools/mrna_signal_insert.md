# mrna_signal_insert

Insert a signal peptide and MITD around an epitope string.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_signal_insert` |
| **Method ID** | `MrnaSignal.Insert` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Builds protein = signal peptide + payload [+ MITD]: tPA (UniProtKB P00750 1..22), IgKappa (P01661 1..20) or SEC (HLA-C 1..24 + GS, Nature 2026 Methods) in front, the 55-residue MHC class I trafficking domain (HLA-B*15:01 308..362) at the C terminus (Kreiter 2008; Vormehr 2015). Junction-neutral fusion; spans are 1-based inclusive.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaSignal.cs#L60](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaSignal.cs#L60)
- Algorithm doc: [Mrna_Signal_Peptide_MITD](../../../algorithms/MolTools/Mrna_Signal_Peptide_MITD.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `epitope_string` | string | Yes | Payload peptide / polyepitope (20 standard amino acids; lower case accepted). |
| `signal_peptide` | string | Yes | tPA | IgKappa | SEC (case-insensitive). |
| `add_mitd` | boolean | No | Append the MITD (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `protein` | string | signal + payload [+ MITD]. |
| `signalPeptideLength` | integer | Length of the signal element (not the in vivo cleavage site). |
| `payloadStart` | integer | 1-based inclusive. |
| `payloadEnd` | integer | 1-based inclusive. |
| `mitdStart` | integer|null | 1-based; null without MITD. |
| `mitdEnd` | integer|null | 1-based; null without MITD. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Epitope string cannot be null or empty. |
| 1002 | Signal peptide cannot be null or empty. |
| 1003 | Unknown signal peptide 'X'. Expected: tPA | IgKappa | SEC. |
| 1004 | Residue outside the 20 standard amino acids. |

## Examples

### Example 1

**User Prompt:**
> Add the tPA signal peptide, no MITD, to NLVPMVATVGILGFVFTL.

**Expected Tool Call:**
```json
{"tool": "mrna_signal_insert", "arguments": {"epitope_string": "NLVPMVATVGILGFVFTL", "signal_peptide": "tPA", "add_mitd": false}}
```

**Response (abridged):**
```json
{"protein": "MDAMKRGLCCVLLLCGAVFVSPNLVPMVATVGILGFVFTL", "signalPeptideLength": 22, "payloadStart": 23, "payloadEnd": 40, "mitdStart": null, "mitdEnd": null}
```

## Performance

- **Time Complexity:** linear in the output size.

## See Also

- [mrna_linker_join](mrna_linker_join.md)
