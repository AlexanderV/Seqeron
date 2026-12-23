# mrna_codon_count_codings

log10 of the number of mRNA sequences that encode a protein (standard genetic code).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_codon_count_codings` |
| **Method ID** | `MrnaCodonStructure.CountSynonymousCodingsLog10` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Sum over residues of log10 of the codon degeneracy (A, G, P, T, V 4; C, D, E, F, H, K, N, Q, Y 2; I and the stop '*' 3; L, R, S 6; M, W 1); the SARS-CoV-2 spike with its stop codon gives 632.373 (2.36 x 10^632; Zhang et al. 2023).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaCodonStructure.cs#L210](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.cs#L210)
- Algorithm doc: [Mrna_Codon_Structure_Joint_Design](../../../algorithms/MolTools/Mrna_Codon_Structure_Joint_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `protein` | string | Yes | Protein, one-letter, case-insensitive (20 amino acids and '*'). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `log10Codings` | number | log10 of the number of codings. |
| `residues` | integer | Number of residues. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Protein cannot be null. |
| 1002 | A residue is not one of the 20 amino acids or '*'. |

## Examples

### Example 1

**User Prompt:**
> How many ways can MNDTEAI be encoded?

**Expected Tool Call:**
```json
{"tool": "mrna_codon_count_codings", "arguments": {"protein": "MNDTEAI"}}
```

**Response (abridged):**
```json
{"log10Codings": 2.5843, "residues": 7}
```

## Performance

- Linear in the protein length.

## See Also

- [mrna_codon_design](mrna_codon_design.md)
- [mrna_codon_mfe](mrna_codon_mfe.md)
- [mrna_codon_score](mrna_codon_score.md)
- [cai_from_organism_table](cai_from_organism_table.md)
