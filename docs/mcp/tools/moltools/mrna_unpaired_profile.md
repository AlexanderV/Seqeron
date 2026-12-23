# mrna_unpaired_profile

Unpaired probabilities, SUP and AUP of an RNA.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_unpaired_profile` |
| **Method ID** | `MrnaStability.CalculateUnpairedProfile` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Equilibrium probability that each nucleotide is unpaired in the McCaskill ensemble (Turner 2004 / NNDB parameters, 37 C): p_unpaired(i) = 1 - sum_j p(i:j), their sum SUP and the mean AUP = SUP / N (Wayment-Steele 2021, NAR 49:10604, eq. 4-6; AUP 0.34-0.40 is typical of conventionally designed mRNAs, 0.22-0.28 of Eterna designs). Also returns the ensemble free energy and the MFE structure. O(N^3): about 9 s for 1000 nt. Values differ slightly from ViennaRNA's default parameter file. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaStability.cs#L345](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaStability.cs#L345)
- Algorithm doc: [Mrna_Stability](../../../algorithms/MolTools/Mrna_Stability.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | RNA sequence (DNA T read as U; case-insensitive; A, C, G, U, T only; at most 46 340 nt). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `pUnpaired` | number[] | Probability that each nucleotide is unpaired. |
| `sup` | number | Sum of the unpaired probabilities. |
| `aup` | number | SUP / N. |
| `ensembleFreeEnergy` | number | -RT ln Z (kcal/mol). |
| `mfeStructure` | string | Minimum-free-energy structure (dot-bracket). |
| `mfeFreeEnergy` | number | Its free energy (kcal/mol). |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty. |
| 1002 | Symbol outside A, C, G, U, T / sequence longer than 46 340 nt. |

## Examples

### Example 1

**User Prompt:**
> How exposed is the open chain AAAAAAAAAA?

**Expected Tool Call:**
```json
{"tool": "mrna_unpaired_profile", "arguments": {"sequence": "AAAAAAAAAA"}}
```

**Response (abridged):**
```json
{"sup": 10.0, "aup": 1.0}
```

## Performance

- **Time Complexity:** O(N^3) time, O(N^2) space (about 9 s for 1000 nt).

## See Also

- [mrna_aup_init](mrna_aup_init.md)
- [mrna_cleavage_rate](mrna_cleavage_rate.md)
