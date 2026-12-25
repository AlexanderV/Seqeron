# rna_mfe_structure

Minimum-free-energy RNA secondary structure (RNAfold counterpart).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_mfe_structure` |
| **Method ID** | `RnaSecondaryStructure.PredictStructureMfe` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Folds an RNA sequence into its minimum-free-energy pseudoknot-free secondary structure by Zuker–Stiegler
dynamic programming and traceback with the Turner 2004 nearest-neighbour parameters by default (`model` selects turner1999, whose loop rules are those of the ViennaRNA 2.x model) and the ViennaRNA d2 model
(`RNAfold` default: terminal mismatches / dangles on every helix end, linear multiloop 9.3 + 0·unpaired − 0.9·branch,
interior loops ≤ 30 nt, lonely pairs allowed). Returns the dot-bracket, the base pairs and the MFE, which equals
`minimum_free_energy` and `rna_structure_energy` of the returned structure. When several structures share the
optimum the traceback returns one of them deterministically (it can differ from RNAfold's choice; the energy is the
same). Unlike `predict_rna_structure` (assembly of isolated hairpin stem-loops), this is the global optimum including
multiloops, bulges and interior loops.

## Core Documentation Reference

- Source: [RnaSecondaryStructure.cs#L1603](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs#L1603) (`PredictStructureMfe`, `CalculateMfeStructure`)
- Algorithm: [Minimum_Free_Energy.md](../../../algorithms/RnaStructure/Minimum_Free_Energy.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA sequence; T read as U, case-insensitive; other characters (N, IUPAC, gaps) never pair |
| `minLoopSize` | integer | No | Minimum hairpin loop size (default 3; values < 3 behave as 3, as ViennaRNA `md.min_loop_size`) |
| `temperature` | number | No | Absolute temperature in Kelvin (default 310.15 = 37 °C); every parameter of the selected set is rescaled with its enthalpy, dG(T) = dH - (dH - dG37)*T/310.15 (ViennaRNA md.temperature); must be positive |
| `model` | string | No | Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 free energies from the NNDB with ViennaRNA 2.x loop rules; close to, but not identical with, ViennaRNA's rna_turner1999 set). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | Upper-cased sequence (T → U) |
| `dotBracket` | string | MFE structure |
| `basePairs` | array | Base pairs (0-based) |
| `minimumFreeEnergy` | number | ΔG°37 of the structure (kcal/mol) |

## Errors

| Code | Message | When |
|------|---------|------|
| 1002 | Unknown energy model '{model}'; expected turner2004 or turner1999. | model is not turner2004 or turner1999 |
| 1001 | Sequence cannot be null or empty | the sequence is null or empty |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |
| 1001 | The input is too long for this quadratic-memory computation: a {rows} × {width} table exceeds the largest array ({max} elements). | sequence longer than 46340 nt (inputs in which no two bases can pair return without building the table) |

## Examples

### Example 1: Hairpin

**User Prompt:**
> Fold "GGGAAAACCC".

**Expected Tool Call:**
```json
{ "tool": "rna_mfe_structure", "arguments": { "rnaSequence": "GGGAAAACCC" } }
```

**Response:**
```json
{ "sequence": "GGGAAAACCC", "dotBracket": "(((....)))", "minimumFreeEnergy": -2.02 }
```
ViennaRNA 2.7.2 `RNA.fold` (NNDB-precision Turner 2004 file): `(((....)))` −2.02.

### Example 2: Two hairpins

```json
{ "tool": "rna_mfe_structure", "arguments": { "rnaSequence": "GAGGGAAAACCCAGGGAAAACCCAC" } }
```
→ `..(((....))).(((....)))..`, −7.04 (= `RNA.fold`).

## Performance

- **Time Complexity:** O(n³) (multiloop split) + O(n²·30²) (interior loops); ~0.8 s at n = 500, ~3.5 s at n = 1000 (Release).
- **Space Complexity:** O(n²).

## See Also

- [minimum_free_energy](minimum_free_energy.md) — the MFE value only
- [rna_structure_energy](rna_structure_energy.md) — energy of a given structure
- [predict_rna_structure](predict_rna_structure.md) — stem-loop assembly
