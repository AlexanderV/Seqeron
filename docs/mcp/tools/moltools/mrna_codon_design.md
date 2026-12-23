# mrna_codon_design

Design the coding sequence of a protein jointly with its secondary structure (LinearDesign class).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_codon_design` |
| **Method ID** | `MrnaCodonStructure.Design` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Minimises MFE - lambda * sum ln w(codon) over every synonymous codon choice together with the structure (Zhang et al. 2023, eq. 5; lattice parsing). Turner 2004 without dangling ends (ViennaRNA dangles = 0); w = f / f_max within the synonymous family (stop codons form a family); CAI over ALL codons including Met, Trp and the stop. beam_size null = exact (coding sequence at most 4000 nt = 1333 codons); beam_size b prunes to the top b items per right end (never better than exact). leader_unpaired applies the 5' leader step (slow). Not implemented: 33-bp helix limit, alternative genetic codes, adjacent-codon and restriction-site constraints.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaCodonStructure.cs#L100](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.cs#L100)
- Algorithm doc: [Mrna_Codon_Structure_Joint_Design](../../../algorithms/MolTools/Mrna_Codon_Structure_Joint_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `protein` | string | Yes | Protein, one-letter, case-insensitive: 20 amino acids and optionally a trailing '*'. |
| `target_organism` | object | Yes | Expression host codon usage: preset id (EColiK12 | Yeast | Human) or inline custom table of all 64 RNA codons with positive frequencies. |
| `lambda` | number | No | Weight of the codon-adaptation term (finite; default 0). |
| `beam_size` | integer | No | Beam size (>= 1) or null for the exact search. |
| `leader_unpaired` | boolean | No | Apply the 5' leader step (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `protein` | string | Upper-cased protein. |
| `sequence` | string | Designed coding sequence (RNA). |
| `structure` | string | Dot-bracket of the sequence (its dangle-free MFE structure). |
| `mfe` | number | kcal/mol, rounded to 0.01. |
| `cai` | number | exp(mean ln w) over all codons. |
| `sumLogAdaptiveness` | number | Sum of ln w. |
| `objective` | number | mfe - lambda * sumLogAdaptiveness. |
| `lambda` | number | Echo of lambda. |
| `beamSize` | integer | Echo of beam_size (null = exact). |

## Errors

| Code | Message |
|------|---------|
| 1001 | Protein cannot be null or empty. |
| 1002 | A residue is not one of the 20 amino acids or '*', an internal '*', a table that is not 64 positive codon frequencies, or a coding sequence above 4000 nt. |
| 1003 | lambda is NaN or infinite, or beam_size < 1. |

## Examples

### Example 1

**User Prompt:**
> Design MPNTLACP for human cells with lambda 3.

**Expected Tool Call:**
```json
{"tool": "mrna_codon_design", "arguments": {"protein": "MPNTLACP", "target_organism": {"preset": "Human"}, "lambda": 3.0}}
```

**Response (abridged):**
```json
{"protein": "MPNTLACP", "sequence": "AUGCCAAACACCCUGGCAUGCCCC", "structure": "((((((.......)))))).....", "mfe": -6.0, "cai": 0.9177, "sumLogAdaptiveness": -0.6869, "objective": -3.9393, "lambda": 3.0, "beamSize": null}
```

## Performance

- Exact: dense O(n^2) memory, O(n^3) worst case; measured (Release, shared 4 cores) 110 aa 3-4 s, 238 aa 6-8 s, 500 aa 44 s, 800 aa 103 s, 1273 aa 400 s (413 MB). Beam saves search time only.

## See Also

- [mrna_codon_mfe](mrna_codon_mfe.md)
- [mrna_codon_score](mrna_codon_score.md)
- [mrna_codon_count_codings](mrna_codon_count_codings.md)
- [cai_from_organism_table](cai_from_organism_table.md)
