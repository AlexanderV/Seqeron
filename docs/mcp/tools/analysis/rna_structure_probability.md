# rna_structure_probability

Boltzmann probability of one RNA structure within its equilibrium ensemble.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_structure_probability` |
| **Method ID** | `RnaSecondaryStructure.CalculateStructureProbability` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

p(S) = exp((G_ens − E_S)/RT), with G_ens = −RT ln Z the ensemble free energy and RT = 1.98717·10⁻³·T kcal/mol (McCaskill 1990; ViennaRNA 2.7.2 `pr_structure` / `vrna_pr_energy`). The exponent is evaluated as a difference so large |E| cannot overflow. Take `structureEnergy` from `rna_structure_energy` / `rna_mfe_structure` and `ensembleEnergy` from `rna_partition_function` (`ensembleFreeEnergy`), both at the same temperature. Oracle: for GGGGAAAACCCCAUAUGGGAAACCCAUAUAGCGCAAUUGCGC at 37 °C ViennaRNA gives E(MFE) = −19.5, G_ens = −19.637210845947266, `pr_structure` = 0.8004122102306863 (open chain: 1.4538200247141185e-14); the closed form with R = 1.98717e-3 kcal/mol/K gives 0.800411788508953 (4.2e-7 apart: ViennaRNA kT rounding).

## Core Documentation Reference

- Source: [RnaSecondaryStructure.PartitionFunction.cs#L299](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.PartitionFunction.cs#L299)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `structureEnergy` | number | Yes | Free energy of the structure (kcal/mol) |
| `ensembleEnergy` | number | Yes | Ensemble free energy −RT ln Z (kcal/mol) |
| `temperature` | number | No | Kelvin, default 310.15 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `probability` | number | Boltzmann probability exp((G_ens − E_S)/RT) |

## Errors

| Code | Message | When |
|------|---------|------|
| 1001 | The probability exp((ensembleEnergy - structureEnergy)/RT) is not a finite number. | energies are not finite or structureEnergy lies so far below ensembleEnergy that the ratio overflows |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |

A structure energy below the ensemble energy is physically impossible for a structure of that ensemble; only rounding of
the inputs makes the result exceed 1 by a small amount. Larger values mean the two energies do not belong together.

## Examples

### Example 1: MFE structure

```json
{ "tool": "rna_structure_probability", "arguments": { "structureEnergy": -19.5, "ensembleEnergy": -19.637210845947266 } }
```

**Response:** `{ "probability": 0.800411788508953 }` (ViennaRNA `pr_structure`: 0.80041221).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## See Also

- [rna_partition_function](rna_partition_function.md)
- [rna_structure_energy](rna_structure_energy.md)
