# find_pre_mirna_hairpins_by_mfe

Window scan that returns the accepted pre-miRNA hairpins together with their MFE-derived features (dot-bracket, bp, loop, dG, AMFE, MFEI).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_pre_mirna_hairpins_by_mfe` |
| **Method ID** | `MiRnaAnalyzer.FindPreMiRnaHairpinsByMfe` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Folds every window of `minHairpinLength`..`maxHairpinLength` nt with the canonical MFE engine (Turner 2004) and returns the accepted hairpins with dot-bracket, stem base pairs, terminal-loop start/size, free energy (kcal/mol), AMFE and MFEI (Zhang 2006) - the features that [find_pre_mirna_hairpins](find_pre_mirna_hairpins.md) (mature/star labels, free energy only) does not report. Acceptance as in [assess_hairpin_by_mfe](assess_hairpin_by_mfe.md): single hairpin, >= 16 bp (Ambros 2003), 3-25 nt loop (Bartel 2004), MFEI >= `minMfei`. Spans are 0-based inclusive in the input; overlapping windows of the same locus are all reported.

## Core Documentation Reference

- Source: [MiRnaAnalyzer.cs#L2744](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs#L2744)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Nucleotide sequence to scan (RNA or DNA; T read as U) |
| `minHairpinLength` | integer | No | Minimum window length (nt) (default 55) |
| `maxHairpinLength` | integer | No | Maximum window length (nt) (default 120) |
| `minMfei` | number | No | Minimum MFEI to accept (Zhang 2006: 0.85) (default 0.85) |
| `minLoopSize` | integer | No | Minimum hairpin loop size of the folder (NNDB minimum 3) (default 3) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hairpins` | array | Accepted hairpins (start, end, sequence, dotBracket, stemBasePairs, terminalLoopStart, terminalLoopSize, freeEnergy, amfe, mfei) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | minHairpinLength must be >= 1 |
| 1001 | maxHairpinLength must be >= minHairpinLength |
| 1001 | minMfei must be a finite value >= 0 |
| 1001 | minLoopSize must be >= 0 |

## Examples

### Example 1: 57-nt designed hairpin

**Request:**
```json
{"sequence": "GCAUAGCUAGCUAGCUAGCUAGCUAGAAAUUUUAGCUAGCUAGCUAGCUAGCUAUGC"}
```

**Response (abridged):**
```json
{"hairpins": [{"start": 0, "end": 56, "freeEnergy": -48.48, "stemBasePairs": 27}]}
```

## Performance

- **Cost:** All window energies from one banded fill, structures traced only for windows passing the MFEI screen (150 nt input, 3 000 windows: about 0.8 s; was about 5.7 s with one fold per window).

## See Also

- [assess_hairpin_by_mfe](assess_hairpin_by_mfe.md)
- [find_pre_mirna_hairpins](find_pre_mirna_hairpins.md)
