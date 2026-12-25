# rna_structure_energy

Nearest-neighbour free energy (Turner 2004 by default) of a given RNA secondary structure (RNAeval counterpart).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_structure_energy` |
| **Method ID** | `RnaSecondaryStructure.CalculateFreeEnergy` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Evaluates the free energy ΔG°37 (kcal/mol) of a pseudoknot-free dot-bracket structure loop by loop with
exactly the energy model minimised by `minimum_free_energy`: exterior helix ends with d2 terminal mismatches /
dangles and AU/GU penalties, hairpins (special loops, mismatch bonuses, all-C), stacks (incl. the GGUC/CUGG
three-stack), bulges, interior loops (int11/int21/int22 and the generic rules) and linear d2 multiloops
(9.3 − 0.9 per helix). It is the counterpart of ViennaRNA 2.7.2 `RNAeval -d2` / `eval_structure`; the energy of
the MFE structure equals the MFE. The loop terms listed here are those of the default `turner2004` model;
`turner1999` has no all-C term and no GGUC/CUGG three-stack and uses its own multiloop constants (ViennaRNA 2.x loop
rules).

## Core Documentation Reference

- Source: [RnaSecondaryStructure.cs#L1850](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs#L1850) (`CalculateFreeEnergy`)
- Algorithm: [RNA_Free_Energy.md](../../../algorithms/RnaStructure/RNA_Free_Energy.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA sequence (T read as U, case-insensitive) |
| `dotBracket` | string | Yes | Structure of the same length using only `(`, `)` and `.` |
| `temperature` | number | No | Absolute temperature in Kelvin (default 310.15 = 37 °C); every parameter of the selected set is rescaled with its enthalpy, dG(T) = dH - (dH - dG37)*T/310.15 (ViennaRNA md.temperature); must be positive |
| `model` | string | No | Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 free energies from the NNDB with ViennaRNA 2.x loop rules; close to, but not identical with, ViennaRNA's rna_turner1999 set). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `energy` | number | Free energy of the structure (kcal/mol, 2 dp) |

## Errors

| Code | Message | When |
|------|---------|------|
| 1002 | Unknown energy model '{model}'; expected turner2004 or turner1999. | model is not turner2004 or turner1999 |
| 1001 | Sequence cannot be null or empty | the sequence is null or empty |
| 1001 | Structure cannot be null | dotBracket is null |
| 1001 | Only '(', ')' and '.' are allowed (pseudoknot-free structure). | dotBracket has another character |
| 1001 | Dot-bracket must be balanced and as long as the sequence. | unbalanced or wrong length |
| 1001 | Non-canonical pair ({i},{j}). | a paired position holds bases that cannot pair |
| 1001 | Pair ({i},{j}) closes a hairpin loop of {size} nucleotides; the nearest-neighbour rules prohibit hairpin loops of fewer than 3. | a hairpin loop of fewer than 3 nt |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |

## Examples

### Example 1: hairpin

```json
{ "tool": "rna_structure_energy", "arguments": { "rnaSequence": "GGGAAACCC", "dotBracket": "(((...)))" } }
```

**Response:** `{ "energy": -1.12 }` (ViennaRNA `eval_structure`, NNDB-precision parameters: −1.12).

### Example 2: three-way multiloop

```json
{ "tool": "rna_structure_energy", "arguments": { "rnaSequence": "GAGGGAAAACCCAGGGAAAACCCAC", "dotBracket": "(.(((....))).(((....))).)" } }
```

**Response:** `{ "energy": -1.54 }` (ViennaRNA: −1.54).

## Performance

- **Time Complexity:** O(n) loops, O(n) per loop scan.
- **Space Complexity:** O(n).

## See Also

- [minimum_free_energy](minimum_free_energy.md)
- [multibranch_loop_energy](multibranch_loop_energy.md)
- [terminal_mismatch_energy](terminal_mismatch_energy.md)
