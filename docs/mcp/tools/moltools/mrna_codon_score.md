# mrna_codon_score

Score a coding sequence with the LinearDesign objective (MFE, CAI, MFE - lambda * sum ln w).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_codon_score` |
| **Method ID** | `MrnaCodonStructure.CalculateObjective` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Dangle-free Turner 2004 MFE, sum of ln w and CAI = exp(mean ln w) over ALL codons including Met, Trp and the stop (w = f / f_max within the synonymous family; differs from the Sharp-Li / CodonW CAI of cai_from_organism_table), and the objective MFE - lambda * sum ln w. At most 6000 nt, length a multiple of 3.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaCodonStructure.cs#L171](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.cs#L171)
- Algorithm doc: [Mrna_Codon_Structure_Joint_Design](../../../algorithms/MolTools/Mrna_Codon_Structure_Joint_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `coding_sequence` | string | Yes | Coding sequence (DNA or RNA; T read as U), length a multiple of 3, at most 6000 nt. |
| `target_organism` | object | Yes | Codon usage: preset id (EColiK12 | Yeast | Human) or inline custom table of all 64 RNA codons with positive frequencies. |
| `lambda` | number | No | Weight of the codon-adaptation term (finite; default 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mfe` | number | Dangle-free MFE, kcal/mol. |
| `cai` | number | CAI over all codons. |
| `sumLogAdaptiveness` | number | Sum of ln w. |
| `objective` | number | mfe - lambda * sumLogAdaptiveness. |
| `lambda` | number | Echo of lambda. |
| `codons` | integer | Number of codons. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Coding sequence cannot be null or empty. |
| 1002 | Length not a multiple of 3, an unknown codon, or a table that is not 64 positive codon frequencies. |
| 1003 | lambda is not finite. |

## Examples

### Example 1

**User Prompt:**
> Score AUGCCAAACACCCUGGCAUGCCCC for human cells at lambda 3.

**Expected Tool Call:**
```json
{"tool": "mrna_codon_score", "arguments": {"coding_sequence": "AUGCCAAACACCCUGGCAUGCCCC", "target_organism": {"preset": "Human"}, "lambda": 3.0}}
```

**Response (abridged):**
```json
{"mfe": -6.0, "cai": 0.9177, "sumLogAdaptiveness": -0.6869, "objective": -3.9393, "lambda": 3.0, "codons": 8}
```

## Performance

- Dominated by the O(n^3) fold (see mrna_codon_mfe).

## See Also

- [mrna_codon_design](mrna_codon_design.md)
- [mrna_codon_mfe](mrna_codon_mfe.md)
- [mrna_codon_count_codings](mrna_codon_count_codings.md)
- [cai_from_organism_table](cai_from_organism_table.md)
