# mrna_immunostim_profile

Innate-immune-sensing risk profile of an mRNA sequence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_immunostim_profile` |
| **Method ID** | `MrnaImmunostim.Analyze` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Profiles the innate-immune-sensing liabilities of an in-vitro-transcribed mRNA sequence: occurrences of the TLR7/8 stimulatory motifs (RNA40 of Heil 2004, GUCCUUCAA of Hornung 2005, UGUGU / UGU of Judge 2005), uridine count and unmodified-uridine count U x (1 - f) for a declared modified-uridine fraction f (Kariko 2005, 2008), dsRNA hazards of the minimum-free-energy fold (longest uninterrupted helix with 30 / 40 / 500 bp length-scale flags, 5' paired blunt end for RIG-I when uncapped, 3' self-priming hairpin; Hornung 2006, Schlee 2009, Gholamalipour 2018, Mu 2018) and CpG content (informational, DNA-only, never changes the risk). The Low / Elevated / High class is a transparent decision table, not a validated score; the antisense by-product is not modelled. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaImmunostim.cs#L241](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaImmunostim.cs#L241)
- Algorithm doc: [Mrna_Immunostim](../../../algorithms/MolTools/Mrna_Immunostim.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `transcript` | string | Yes | Transcript, RNA or DNA coding strand (ACGUT, any case). |
| `modified_uridine_fraction` | number | No | Fraction of uridines replaced by a modified nucleoside, 0..1 (default 0); only 1 suppresses the TLR7/8 ssRNA channel. |
| `is_capped` | boolean | No | True when the transcript carries a 5' cap (default false: raw T7 transcript with 5' triphosphate). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `motifs` | array | Stimulatory motif occurrences (0-based), start ascending then length descending. |
| `uridines` | object | Uridine profile. |
| `dsRna` | object | Helix metrics of the MFE structure. |
| `cpg` | object | CpG content (informational, DNA-only). |
| `rigI5pppRisk` | boolean | Uncapped, f < 1, 5' nucleotide paired and blunt. |
| `threePrimeExtensionHazard` | boolean | Last nucleotide ends a helix of >= 2 bp. |
| `helixAtLeast30` | boolean | Helix >= 30 bp (length-scale fact, not a threshold of activation). |
| `helixAtLeast40` | boolean | Helix >= 40 bp. |
| `helixAtLeast500` | boolean | Helix >= 500 bp (MDA5 length scale). |
| `risk` | string | Low | Elevated | High (decision table, not a validated score). |
| `notes` | array | Research-grade statement and not-modelled caveats. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Transcript cannot be null or empty. |
| 1002 | modified_uridine_fraction must be within [0, 1]. |
| 1003 | Character outside ACGUT. |

## Examples

### Example 1

**User Prompt:**
> Does this transcript carry TLR7/8 motifs or dsRNA hazards?

**Expected Tool Call:**
```json
{"tool": "mrna_immunostim_profile", "arguments": {"transcript": "AAAAAAAAAAGUCCUUCAAAAAAAAAAA", "modified_uridine_fraction": 0, "is_capped": true}}
```

**Response (abridged):**
```json
{"motifs": [{"motif": "GUCCUUCAA", "source": "Hornung 2005", "start": 10, "length": 9}], "uridines": {"length": 28, "uridines": 3, "uridineFraction": 0.10714285714285714, "unmodifiedUridines": 3, "guFraction": 0.14285714285714285, "tlr78SsRnaChannelActive": true}, "dsRna": {"structure": "............................", "longestUninterruptedHelix": 0, "longestHelixStart": -1, "threePrimeTerminalHelix": 0, "fivePrimePartner": -1, "fivePrimeThreePrimeOverhang": -1, "pairedFraction": 0}, "cpg": {"cgCount": 0, "observedExpected": 0, "kriegHexamerStarts": [], "tlr9RelevantToRna": false}, "rigI5pppRisk": false, "threePrimeExtensionHazard": false, "helixAtLeast30": false, "helixAtLeast40": false, "helixAtLeast500": false, "risk": "Elevated", "notes": ["Research-grade, alpha, not for clinical or diagnostic use.", "The antisense by-product at the promoter-less template end is not modelled (template property, see MRNA-IVT-001).", "Helix thresholds 30/40/500 bp are assay and length-scale facts, the risk class is a transparent decision table, not a validated score.", "Forsbach 2008 TLR8 motifs and UR/URR are not implemented (source unreachable)."]}
```

## Performance

- **Time Complexity:** linear in the transcript plus the cubic-time Zuker fold

## See Also

- [mrna_utr_analyze_five_prime](mrna_utr_analyze_five_prime.md)
