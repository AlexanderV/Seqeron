# rna_region_accessibility

Probability that a contiguous RNA region is entirely unpaired in the equilibrium ensemble (structural accessibility), with its opening energy.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_region_accessibility` |
| **Method ID** | `RnaSecondaryStructure.CalculateRegionUnpairedProbability` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Returns `P(region unpaired) = Z_open / Z` of the McCaskill partition function, Turner 2004 by default (see `model`) (the engine of
`rna_partition_function`), where `Z_open` sums the Boltzmann weights of the structures in which no base of the region
pairs, and the opening energy `-RT ln P` (kcal/mol; Kertesz et al. 2007; `RnaSecondaryStructure.CalculateRegionOpeningEnergy`). The ensemble is the whole sequence: the value
equals ViennaRNA `RNAplfold -u` for window `W >= n` and span `L >= n` (`RNA.pfl_fold_up(seq, u, n, n)`) and the exact
hard-constraint ratio `exp(-(G_constrained - G_ensemble)/RT)`. It is not the sliding-window local average of RNAplfold with
`W < n` (use [rna_windowed_accessibility](rna_windowed_accessibility.md)), and it is not the product of the per-base unpaired probabilities returned by `rna_partition_function`.

With `model` = turner1999 the Boltzmann factors are those of ViennaRNA with that file and its default model (`pf_smooth = 1`: dangle and exterior / multibranch mismatch energies are smoothed, so a 0 term contributes -0.017 kcal/mol; `minimum_free_energy` and `rna_structure_energy` use the unsmoothed values).

## Core Documentation Reference

- Source: [RnaSecondaryStructure.PartitionFunction.cs#L408](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.PartitionFunction.cs#L408)
- Algorithm: [Turner_McCaskill_Partition_Function.md](../../../algorithms/RnaStructure/Turner_McCaskill_Partition_Function.md)
- Evidence: [RNA-ACCESS-001-Evidence.md](../../../Evidence/RNA-ACCESS-001-Evidence.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA sequence (T read as U, case-insensitive; N / IUPAC never pair) |
| `windowEnd` | integer | Yes | 0-based inclusive last position of the region |
| `windowLength` | integer | Yes | Region length u >= 1 (TargetScan uses 14); the region must lie inside the sequence |
| `minLoopSize` | integer | No | Minimum hairpin loop size (default 3; values < 3 clamped) |
| `temperature` | number | No | Kelvin (default 310.15 = 37 °C); must be positive |
| `model` | string | No | Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `windowStart`, `windowEnd`, `windowLength` | integer | The queried region (0-based inclusive) |
| `unpairedProbability` | number | Z_open / Z in [0, 1] |
| `openingEnergy` | number or null | -RT ln P (kcal/mol), computed in the log domain: finite even when `unpairedProbability` underflows to 0 |
| `temperature` | number | Kelvin |

## Errors

| Code | Message | When |
|------|---------|------|
| 1002 | Unknown energy model '{model}'; expected turner2004 or turner1999. | model is not turner2004 or turner1999 |
| 1001 | Sequence cannot be null or empty | the sequence is null or empty |
| 1002 | Window length must be positive. | windowLength < 1 |
| 1002 | The unpaired window must lie entirely within the sequence. | windowEnd < 0 or >= n, or windowLength > windowEnd + 1 |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |
| 1001 | The input is too long for this quadratic-memory computation: a {rows} × {width} table exceeds the largest array ({max} elements). | sequence longer than 46340 nt (inputs in which no two bases can pair return without building the table) |

## Examples

```json
{ "tool": "rna_region_accessibility",
  "arguments": { "rnaSequence": "GUCUCUGUGCGCAGCACAUGCUCGAGUCGUCGUGA", "windowEnd": 34, "windowLength": 14 } }
```

**Response (abridged):** `unpairedProbability 0.0305` (ViennaRNA constrained ensemble 0.030532), `openingEnergy 2.15`.

## Performance

- **Time Complexity:** O(n^3) (two partition-function fills). **Space Complexity:** O(n^2).

## See Also

- [rna_windowed_accessibility](rna_windowed_accessibility.md)
- [rna_partition_function](rna_partition_function.md)
- [rna_mfe_structure](rna_mfe_structure.md)
