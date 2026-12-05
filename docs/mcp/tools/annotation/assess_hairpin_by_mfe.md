# assess_hairpin_by_mfe

Assess one candidate as a pre-miRNA hairpin from its real MFE fold: single hairpin, >= 16 bp, 3-25 nt loop, MFEI >= 0.85.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `assess_hairpin_by_mfe` |
| **Method ID** | `MiRnaAnalyzer.AssessHairpinByMfe` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Folds the candidate with the canonical Zuker-Stiegler MFE engine (Turner 2004) and accepts it only if the MFE structure is a single hairpin (no branching) with >= 16 base pairs (Ambros et al. 2003, RNA 9:277), an apical loop of 3-25 nt (Bartel 2004, Cell 116:281) and MFEI >= `minMfei` (Zhang, Pan, Cox, Cobb & Anderson 2006, Cell Mol Life Sci 63:246; default 0.85; MFEI = AMFE/(G+C)%, AMFE = 100*|dG|/length). Returns the structure, stem base pairs, terminal-loop start/size, free energy (kcal/mol), AMFE and MFEI over the whole candidate (0-based span). `found` = false (`hairpin` null) when any criterion rejects it. One MFE fold; candidate capped at 1000 nt.

## Core Documentation Reference

- Source: [MiRnaAnalyzer.cs#L2834](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs#L2834)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `candidate` | string | Yes | Candidate nucleotide sequence (RNA or DNA; T read as U; case-insensitive; max 1000 nt) |
| `minMfei` | number | No | Minimum MFEI to accept (Zhang 2006: 0.85) (default 0.85) |
| `minLoopSize` | integer | No | Minimum hairpin loop size of the folder (NNDB minimum 3) (default 3) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `found` | boolean | False when the candidate is rejected by any criterion |
| `hairpin` | object | Hairpin features (start, end, sequence, dotBracket, stemBasePairs, terminalLoopStart, terminalLoopSize, freeEnergy, amfe, mfei); null when not found |

## Errors

| Code | Message |
|------|---------|
| 1001 | Candidate cannot be null or empty |
| 1001 | candidate must be at most 1000 nt |
| 1001 | minMfei must be a finite value >= 0 |
| 1001 | minLoopSize must be >= 0 |

## Examples

### Example 1: hsa-mir-21 hairpin (miRBase MI0000077)

**Request:**
```json
{"candidate": "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA"}
```

**Response (abridged):**
```json
{"found": true, "hairpin": {"start": 0, "end": 71, "freeEnergy": -35.13, "mfei": 1.0037142857142858}}
```

## See Also

- [find_pre_mirna_hairpins_by_mfe](find_pre_mirna_hairpins_by_mfe.md)
- [calculate_mfe_index](calculate_mfe_index.md)
- [classify_pre_mirna](classify_pre_mirna.md)
