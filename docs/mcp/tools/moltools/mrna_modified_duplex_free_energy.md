# mrna_modified_duplex_free_energy

Duplex free energy with pseudouridine.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_modified_duplex_free_energy` |
| **Method ID** | `MrnaModifiedNucleosides.PredictDuplexFreeEnergy` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Predicted dG37 (kcal/mol) of a perfect RNA duplex (top strand 5'-3' with its complement) with pseudouridine at the given positions: Hudson, Bloomingdale and Znosko 2013 Eq. 5 = 4.09 + nearest-neighbour stacks (Psi-A from Table 3, Watson-Crick from Turner 2004 / Xia 1998) + end penalties (0.31 terminal Psi-A, 0.45 terminal U-A). Reproduces the 24 published predictions within 0.011.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaModifiedNucleosides.cs#L191](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaModifiedNucleosides.cs#L191)
- Algorithm doc: [Mrna_Modified_Nucleosides](../../../algorithms/MolTools/Mrna_Modified_Nucleosides.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `top_strand` | string | Yes | Top strand 5'-3' (A, C, G, U/T; at least 2 nt). |
| `psi_positions` | integer[] | No | Psi positions, 0-based, each a U; omit for the unmodified duplex. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `topStrand` | string | Normalised top strand. |
| `deltaG37` | number | Duplex dG37 (kcal/mol). |
| `pseudouridineCount` | integer | Number of Psi. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Top strand cannot be null or empty. |
| 1002 | Psi at a non-U position / duplicate position. |
| 1003 | Only A, C, G and U can form the duplex. |

## Examples

### Example 1

**User Prompt:**
> Predict the duplex free energy of CGAUACG with a pseudouridine at position 3.

**Expected Tool Call:**
```json
{"tool": "mrna_modified_duplex_free_energy", "arguments": {"top_strand": "CGAUACG", "psi_positions": [3]}}
```

**Response (abridged):**
```json
{"topStrand": "CGAUACG", "deltaG37": -10.12, "pseudouridineCount": 1}
```

## Performance

- **Time Complexity:** linear in the input size (plus the Turner evaluation / MFE for a missing dot_bracket).

## See Also

- [mrna_modified_substitute](mrna_modified_substitute.md)
- [mrna_modified_free_energy](mrna_modified_free_energy.md)
