# calculate_mfe_index

Minimal folding free energy index of Zhang et al. (2006): MFEI = AMFE/(G+C)%, AMFE = 100*|MFE|/length.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `calculate_mfe_index` |
| **Method ID** | `MiRnaAnalyzer.CalculateMfeIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MFEI = AMFE / (G+C)% with AMFE = 100*|MFE| / length (Zhang, Pan, Cox, Cobb & Anderson 2006, Cell Mol Life Sci 63:246-254). The MFE magnitude is used so the published criterion MFEI >= 0.85 for pre-miRNAs applies to the negative dG of the folder. Pure arithmetic from a supplied free energy, length and GC percentage (no folding). Inputs are validated: `length` must be > 0, `freeEnergy` finite, `gcPercent` in (0, 100] (the index is undefined without G/C).

## Core Documentation Reference

- Source: [MiRnaAnalyzer.cs#L2726](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs#L2726)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `freeEnergy` | number | Yes | Free energy of the MFE structure (kcal/mol, typically negative; finite) |
| `length` | integer | Yes | Sequence length in nucleotides (> 0) |
| `gcPercent` | number | Yes | G+C content as a percentage in (0, 100] |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mfei` | number | MFEI (dimensionless, >= 0) |

## Errors

| Code | Message |
|------|---------|
| 1001 | length must be > 0 |
| 1001 | Free energy must be finite. |
| 1001 | GC percent must be in (0, 100]. |

## Examples

### Example 1: hsa-mir-21: dG -35.13, 72 nt, GC 35/72

**Request:**
```json
{"freeEnergy": -35.13, "length": 72, "gcPercent": 48.611111111111114}
```

**Response (abridged):**
```json
{"mfei": 1.0037142857142858}
```

## See Also

- [assess_hairpin_by_mfe](assess_hairpin_by_mfe.md)
- [classify_pre_mirna](classify_pre_mirna.md)
