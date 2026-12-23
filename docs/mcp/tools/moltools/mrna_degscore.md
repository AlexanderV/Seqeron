# mrna_degscore

DegScore 2.1 degradation score and in-solution half-life.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_degscore` |
| **Method ID** | `MrnaStability.CalculateDegScore` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

DegScore 2.1 (Leppek 2022, Nat Commun 13:1536; eternagame/DegScore) of an mRNA: a ridge-regression per-nucleotide degradation score from the nucleotide and bpRNA loop type (E/H/I/B/M/S) in a +-12-nt window, summed over [start_index, end_index), mapped to est_k_deg = 0.00217096 x score + 0.0522089 per hour and half-life ln2 / k. The structure is the given dot-bracket or, if omitted, the repository Turner-2004 MFE structure (EternaFold, the tool's default folder, is not reproduced). mask_uridines zeroes the score at every U (the published pseudouridine mimic only). The half-life is an in-solution (accelerated hydrolysis) value for unmodified RNA, not an in-cell half-life. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaStability.cs#L260](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaStability.cs#L260)
- Algorithm doc: [Mrna_Stability](../../../algorithms/MolTools/Mrna_Stability.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | RNA sequence (DNA T read as U; case-insensitive; A, C, G, U, T only). |
| `structure` | string | No | Dot-bracket structure ('(', ')', '.') of the same length; omit to fold the MFE structure. |
| `mask_uridines` | boolean | No | Set the score of every U to zero (published pseudouridine mimic; default false). |
| `start_index` | integer | No | First summed position, 0-based (default 0). |
| `end_index` | integer | No | End of the summed range, exclusive, 0-based (default: sequence length). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | Normalised RNA sequence. |
| `structure` | string | Structure used (given or MFE). |
| `loopTypes` | string | bpRNA loop type per nucleotide (E/H/I/B/M/S). |
| `perPosition` | number[] | DegScore of every nucleotide (all positions, whatever the range). |
| `score` | number | Sum over [start_index, end_index). |
| `estimatedKDegPerHour` | number | m x score + b (hours^-1). |
| `estimatedHalfLifeHours` | number|null | ln2 / k (in-solution half-life, hours); null if the rate is not positive. |
| `uridinesMasked` | boolean | Whether the U mask was applied. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty. |
| 1002 | Symbol outside A, C, G, U, T / structure of another length, with another character or unbalanced. |
| 1003 | Range outside 0 <= start <= end <= N. |

## Examples

### Example 1

**User Prompt:**
> What are the DegScore and half-life of GGGUUUCCC folded as (((...)))?

**Expected Tool Call:**
```json
{"tool": "mrna_degscore", "arguments": {"sequence": "GGGUUUCCC", "structure": "(((...)))"}}
```

**Response (abridged):**
```json
{"loopTypes": "SSSHHHSSS", "score": 3.883, "estimatedHalfLifeHours": 11.430771365678682}
```

## Performance

- **Time Complexity:** O(25 N) for a given structure; plus the MFE fold O(N^3) when the structure is omitted.

## See Also

- [mrna_unpaired_profile](mrna_unpaired_profile.md)
- [mrna_stability_assess](mrna_stability_assess.md)
