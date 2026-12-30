# rna_windowed_accessibility

RNAplfold local partition function: window-averaged probability that a u-nucleotide region ending at each position is unpaired, plus window-averaged base-pair probabilities.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_windowed_accessibility` |
| **Method ID** | `RnaSecondaryStructure.CalculateWindowedPartition` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Implements the sliding-window ensemble of Bernhart, Hofacker and Stadler (2006) (Turner 2004 by default, see `model`; the engine of
`rna_partition_function`): for every window `[a, a+W-1]` the ensemble of pseudoknot-free structures whose pairs span at
most `L` nucleotides is weighted with McCaskill's recursion, and the base-pair probabilities and the probabilities that a
u-nucleotide region is unpaired are averaged over all windows that contain the pair / region (ViennaRNA 2.7.2
`RNAplfold -W -L -u`, `RNA.pfl_fold_up`, `RNA.pfl_fold`; `partfunc/pf_window.c`: `compute_pU`, `probability_correction`).
`unpairedProbabilities[y][u-1]` is the `_lunp` table: the probability that positions `y-u+1..y` (0-based, inclusive) are
all unpaired. TargetScan uses `W = 80`, `L = 40` and reads `u = 14`.

It is not the mean of independent window folds (the loops shared by neighbouring windows are weighted once, and pairs and
regions are averaged over different numbers of windows). `W` larger than the sequence is set to the sequence length and
`L` larger than `W` to `W` (ViennaRNA `fold_compound.c`); `W = L = n` equals `rna_region_accessibility` and
`rna_partition_function`. Entries with `u > y + 1` do not fit in the sequence and are `null`.

With `model` = turner1999 the Boltzmann factors are those of ViennaRNA with that file and its default model (`pf_smooth = 1`: dangle and exterior / multibranch mismatch energies are smoothed, so a 0 term contributes -0.017 kcal/mol; `minimum_free_energy` and `rna_structure_energy` use the unsmoothed values).

## Core Documentation Reference

- Source: [RnaSecondaryStructure.WindowedPartition.cs#L90](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.WindowedPartition.cs#L90)
- Algorithm: [Turner_McCaskill_Partition_Function.md](../../../algorithms/RnaStructure/Turner_McCaskill_Partition_Function.md)
- Evidence: [RNA-ACCESS-001-Evidence.md](../../../Evidence/RNA-ACCESS-001-Evidence.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA sequence (T read as U, case-insensitive; N / IUPAC never pair) |
| `windowSize` | integer | No | Window size W >= 2 (default 80) |
| `maxBasePairSpan` | integer | No | Maximum base-pair span L >= 2 (default 40); above W it is set to W |
| `maxUnpairedLength` | integer | No | Largest region length u, 1 <= u <= W (default 14) |
| `pairProbabilityCutoff` | number | No | Report window-averaged pairs with P >= cutoff (default 0.01, as RNAplfold `-c`) |
| `minLoopSize` | integer | No | Minimum hairpin loop size (default 3; values < 3 clamped) |
| `temperature` | number | No | Kelvin (default 310.15 = 37 °C); must be positive |
| `model` | string | No | Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 as in ViennaRNA's rna_turner1999.par, bundled under the ViennaRNA licence; ViennaRNA 2.x loop rules). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `windowSize`, `maxBasePairSpan`, `maxUnpairedLength` | integer | Effective (clamped) W, L and the number of region lengths |
| `temperature` | number | Kelvin |
| `unpairedProbabilities` | array of arrays | `[y][u-1]` window-averaged P(region of u nt ending at y unpaired); `null` where `u > y + 1` |
| `basePairProbabilities` | array | `{position1, position2, probability}` of the window-averaged pair probabilities >= cutoff |

## Errors

| Code | Message | When |
|------|---------|------|
| 1002 | Unknown energy model '{model}'; expected turner2004 or turner1999. | model is not turner2004 or turner1999 |
| 1001 | The input is too long for this quadratic-memory computation: a {rows} × {width} table exceeds the largest array ({max} elements). | sequence length × maxUnpairedLength exceeds the largest array |
| 1001 | Sequence cannot be null or empty | the sequence is null or empty |
| 1002 | Window size must be at least 2. | windowSize < 2 |
| 1002 | Maximum base-pair span must be at least 2. | maxBasePairSpan < 2 |
| 1002 | maxUnpairedLength must be at least 1. | maxUnpairedLength < 1 |
| 1002 | Unpaired region length must be between 0 and the window size. | maxUnpairedLength > windowSize |
| 1002 | pairProbabilityCutoff must be >= 0. | pairProbabilityCutoff < 0 or NaN |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |
| 1001 | The input is too long for this quadratic-memory computation: a {rows} × {width} table exceeds the largest array ({max} elements). | sequence length × min(windowSize, length) exceeds the largest array |

## Examples

```json
{ "tool": "rna_windowed_accessibility",
  "arguments": { "rnaSequence": "GUCUGUGAGAUACAGCAGUAUACUAGCAGACAUGCACACACACGCAUGUACUAGCAGCAC",
                 "windowSize": 30, "maxBasePairSpan": 15, "maxUnpairedLength": 4 } }
```

**Response (abridged):** `unpairedProbabilities[57][3] = 0.1364` (ViennaRNA `pfl_fold_up` 0.136402; the mean over independent window folds is 0.2016), `[30][3] = 0.3215`, `[10][3] = 0.2862`.

## Performance

- **Time Complexity:** O(n·L²) for the inside/outside recursions plus O(n·W·L) for the window exterior sums and O(n·u·W) for the region probabilities. **Space Complexity:** O(n·L + n·W + n·u) (band storage; n = 1000, W = 80, L = 40, u = 14 takes well under a second).

## See Also

- [rna_region_accessibility](rna_region_accessibility.md)
- [rna_partition_function](rna_partition_function.md)
