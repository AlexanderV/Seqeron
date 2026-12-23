# mrna_codon_mfe

Minimum free energy of an RNA under Turner 2004 without dangling ends (ViennaRNA dangles = 0).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_codon_mfe` |
| **Method ID** | `MrnaCodonStructure.CalculateMfeNoDangles` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Exact Zuker recursion with the energy model of Zhang et al. 2023 (dangling ends do not contribute); differs from the default dangles = 2 energy. At most 6000 nt; T is read as U; empty gives 0.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaCodonStructure.cs#L157](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.cs#L157)
- Algorithm doc: [Mrna_Codon_Structure_Joint_Design](../../../algorithms/MolTools/Mrna_Codon_Structure_Joint_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | RNA (or DNA, T read as U) sequence, A/C/G/U/T, at most 6000 nt. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mfe` | number | kcal/mol, rounded to 0.01 (never positive). |
| `length` | integer | Sequence length. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null. |
| 1002 | A character is not A, C, G, U or T, or the sequence is longer than 6000 nt. |

## Examples

### Example 1

**User Prompt:**
> Dangle-free MFE of AUGAACGAUACGGAGGCGAUC.

**Expected Tool Call:**
```json
{"tool": "mrna_codon_mfe", "arguments": {"sequence": "AUGAACGAUACGGAGGCGAUC"}}
```

**Response (abridged):**
```json
{"mfe": -1.1, "length": 21}
```

## Performance

- O(n^3) time, 3 n^2 ints; measured 1600 nt 2.5 s, 3819 nt 16-20 s CPU.

## See Also

- [mrna_codon_design](mrna_codon_design.md)
- [mrna_codon_score](mrna_codon_score.md)
- [mrna_codon_count_codings](mrna_codon_count_codings.md)
- [cai_from_organism_table](cai_from_organism_table.md)
