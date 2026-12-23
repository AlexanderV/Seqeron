# mrna_aup_init

AUP_init,14 translation-initiation accessibility.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_aup_init` |
| **Method ID** | `MrnaStability.CalculateAupInit` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

AUP_init,14 (Wayment-Steele 2021): the mean unpaired probability of the first 14 nucleotides of the coding sequence, evaluated in the McCaskill ensemble of the WHOLE construct (5'UTR + CDS + 3'UTR), so the UTRs shape it. A higher value means a more exposed ribosome initiation site and is expected to correlate with higher translation efficiency. The window must lie inside the construct (no clipping). Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaStability.cs#L370](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaStability.cs#L370)
- Algorithm doc: [Mrna_Stability](../../../algorithms/MolTools/Mrna_Stability.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `construct` | string | Yes | The folded RNA, for example 5'UTR + CDS (+ 3'UTR) (DNA T read as U; A, C, G, U, T only). |
| `cds_start` | integer | Yes | 0-based index of the first CDS nucleotide (the start of the AUG). |
| `window` | integer | No | Window length (default 14). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aupInit` | number | Mean unpaired probability of the window in the ensemble of the whole construct. |
| `cdsStart` | integer | Echo of cds_start. |
| `window` | integer | Echo of window. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Construct cannot be null or empty. |
| 1002 | Symbol outside A, C, G, U, T. |
| 1003 | The window is not inside the construct, or shorter than 1. |

## Examples

### Example 1

**User Prompt:**
> What is the AUP_init,14 at position 20 of a 48-nt poly-A construct?

**Expected Tool Call:**
```json
{"tool": "mrna_aup_init", "arguments": {"construct": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", "cds_start": 20}}
```

**Response (abridged):**
```json
{"aupInit": 1.0, "cdsStart": 20, "window": 14}
```

## Performance

- **Time Complexity:** O(N^3) (one fold of the whole construct).

## See Also

- [mrna_unpaired_profile](mrna_unpaired_profile.md)
- [mrna_stability_assess](mrna_stability_assess.md)
