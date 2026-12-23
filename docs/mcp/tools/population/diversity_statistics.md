# diversity_statistics

Compute combined nucleotide-diversity statistics from a set of aligned sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `diversity_statistics` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateDiversityStatistics` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Given an aligned set of equal-length sequences, computes in one pass:

- **π** (nucleotide diversity) — average per-site pairwise differences,
- **Watterson's θ** = S / (a₁·L), a₁ = Σ_{i=1}^{n-1} 1/i,
- **Tajima's D** from k̂ = π·L, S and n (Tajima 1989),
- **S** — number of segregating (polymorphic) sites,
- **n** — sample size,
- **expected heterozygosity** — gene diversity (1 − Σp²) per site, and its unbiased form n/(n−1)·(1 − Σp²) (equal to π),
- **analyzedSites** — columns analysed.

Only A/C/G/T (U = T, case-insensitive) and digit allele codes are data; a column with a gap, N or ambiguity code in any sequence is excluded from every statistic (`missingData = complete_deletion`, the default). Observed heterozygosity cannot be derived from haploid sequences and is always `null`.

With `missingData = available_case` every column with at least one determined allele is analysed (nᵢ determined, kᵢ distinct alleles at site i; L such columns):

- π = Σ differing pairs / Σ compared pairs (pixy, Korunes & Samuk 2021),
- θ_W = [Σ (kᵢ − 1)/a₁(nᵢ)] / L and D = (Σ per-site mean differences − Σ (kᵢ − 1)/a₁(nᵢ)) / √(e₁s + e₂s(s−1)) with s = Σ(kᵢ − 1) and e₁, e₂ at n̄ = round(Σnᵢ/L) (Bailey, Stevison & Samuk 2025; pixy 2.2.6). D is `null` when s = 0 or n̄ < 4,
- gene diversity is averaged over sites with at least two determined alleles.

Undefined statistics are `null`: fewer than 2 sequences or no complete column; Tajima's D also when S = 0 or n < 4.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
- Algorithm doc: [Diversity_Statistics.md](../../../algorithms/Population_Genetics/Diversity_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string[] | Yes | Aligned sequences of equal length |
| `missingData` | string | No | `complete_deletion` (default) or `available_case` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `nucleotideDiversity` | number \| null | π, average per-site pairwise differences |
| `wattersonTheta` | number \| null | Watterson's θ per site |
| `tajimasD` | number \| null | Tajima's D |
| `segregatingSites` | integer | Number of polymorphic sites S |
| `sampleSize` | integer | Number of sequences n |
| `heterozygosityObserved` | null | Always null (needs genotypes) |
| `heterozygosityExpected` | number \| null | Gene diversity (1 − Σp²) per site |
| `heterozygosityExpectedUnbiased` | number \| null | n/(n−1)·(1 − Σp²) per site |
| `analyzedSites` | integer | Columns analysed |
| `missingData` | string | Missing-data handling used |
| `sumOfPairwiseDifferences` | number | Sum over sites of the mean pairwise differences |
| `mutationCount` | integer | Sum over sites of (observed alleles − 1) |
| `differingComparisons` | integer | Pairwise comparisons that differ |
| `totalComparisons` | integer | Pairwise comparisons between determined alleles |
| `missingComparisons` | integer | available_case: comparisons lost to missing data |

## Errors

Unequal sequence lengths or an unknown `missingData` value raise an argument error.

## Examples

### Example 1: Wikipedia Tajima's D example

**User Prompt:**
> Compute diversity statistics for these 5 aligned sequences (length 20).

**Expected Tool Call:**
```json
{
  "tool": "diversity_statistics",
  "arguments": {
    "sequences": [
      "00000000000000000000",
      "00100000000010000010",
      "00000000000010000010",
      "00000010000000000010",
      "00000010000010000010"
    ]
  }
}
```

**Response (key fields):**
```json
{
  "nucleotideDiversity": 0.1,
  "wattersonTheta": 0.096,
  "tajimasD": 0.273,
  "segregatingSites": 4,
  "sampleSize": 5
}
```

π = k̂/L = 2.0/20 = 0.1; θ_W = 4/(a₁·20) with a₁ = 25/12 ≈ 0.096; D ≈ 0.273 (Wikipedia hand-calculation).

### Example 2: Three sequences, length 8

**User Prompt:**
> Diversity statistics for ACGTACGT / ACGTATGT / ACGTACGA.

**Expected Tool Call:**
```json
{
  "tool": "diversity_statistics",
  "arguments": { "sequences": ["ACGTACGT", "ACGTATGT", "ACGTACGA"] }
}
```

**Response:**
```json
{
  "nucleotideDiversity": 0.16667,
  "wattersonTheta": 0.16667,
  "tajimasD": null,
  "segregatingSites": 2,
  "sampleSize": 3,
  "heterozygosityObserved": null,
  "heterozygosityExpected": 0.11111,
  "heterozygosityExpectedUnbiased": 0.16667,
  "analyzedSites": 8
}
```

S = 2 (positions 5, 7); k̂ = 4/3, π = 4/(3·8) = 1/6; a₁(3) = 3/2, θ_W = 2/(1.5·8) = 1/6; n = 3, so D is undefined; H_exp = 1/9, unbiased = (3/2)·(1/9) = 1/6.

### Example 3: Missing data (available case)

**Expected Tool Call:**
```json
{
  "tool": "diversity_statistics",
  "arguments": {
    "sequences": ["ACGTACGTAC", "ACGTACGTAC", "ACGAACNTAC", "ATGAACGTNC", "ATNAAGGTNC", "NTGAAGGTNN"],
    "missingData": "available_case"
  }
}
```

**Response (key fields, pixy 2.2.6 values):**
```json
{
  "nucleotideDiversity": 0.21186,
  "wattersonTheta": 0.13139,
  "tajimasD": 1.54128,
  "totalComparisons": 118,
  "missingComparisons": 32
}
```

## Performance

- **Time Complexity:** O(n·L)
- **Space Complexity:** O(n·L)

## References

- Tajima, F. (1989). Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. *Genetics* 123:585–595.
- Watterson, G. A. (1975). On the number of segregating sites. *Theor. Popul. Biol.* 7:256–276.
- Nei, M. (1978). Estimation of average heterozygosity and genetic distance. *Genetics* 89:583–590.
- Korunes, K. L., Samuk, K. (2021). pixy. *Mol. Ecol. Resour.* 21:1359–1368.
- Bailey, N., Stevison, L., Samuk, K. (2025). Correcting for bias in estimates of θw and Tajima's D from missing data. *Mol. Ecol. Resour.* e14104.

## See Also

- [nucleotide_diversity](nucleotide_diversity.md), [wattersons_theta](wattersons_theta.md), [tajimas_d](tajimas_d.md)
