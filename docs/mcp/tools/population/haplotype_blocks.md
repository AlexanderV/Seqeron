# haplotype_blocks

Detect haplotype blocks from adjacent-variant linkage disequilibrium.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `haplotype_blocks` |
| **Method ID** | `PopulationGeneticsAnalyzer.FindHaplotypeBlocks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Haplotype blocks by the D' confidence-interval definition of Gabriel et al. (2002) as implemented in Haploview and PLINK 1.9 `--blocks`: variants below `minMaf` are ignored; a pair is in strong LD when the bounds of |D'| are above 0.70 and at least 0.98, and shows recombination when the upper bound is below 0.90; candidate blocks are taken longest first and accepted when more than 95% of informative pairs are strong (with the small-block rules for 2-4 variants and the 20 kb / 30 kb limits for 2 / 3 variants). Each block reports EM haplotype frequencies of at least `minHaplotypeFrequency` (default 0.01); `limitSmallBlockSpan = false` lifts the 20 kb / 30 kb limits. Pass variants of one chromosome. As PLINK and Haploview, only founders are used (`founders`), and with `chromosomeX` males are hemizygous (`males`): a homozygous male call is one haplotype and a heterozygous one is missing. PLINK also drops samples without a phenotype unless `no-pheno-req`; there is no phenotype here. See the algorithm document for the full rules.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs#L2694](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs#L2694)
- Algorithm doc: [Linkage_Disequilibrium.md](../../../algorithms/Population_Genetics/Linkage_Disequilibrium.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | Variants with `variantId`, `position`, and per-individual `genotypes` (0/1/2, negative = missing) |
| `minMaf` | number | No | Ignore variants with a smaller minor allele frequency (default 0.05) |
| `strongLowCi` | number | No | Lower D' bound for strong LD (default 0.70) |
| `strongHighCi` | number | No | Upper D' bound for strong LD (default 0.98) |
| `recombinationHighCi` | number | No | Upper D' bound below which a pair shows recombination (default 0.90) |
| `informativeFraction` | number | No | Strong share of informative pairs to exceed (default 0.95) |
| `maxSpan` | integer | No | Maximum block span, bp (default 200000) |
| `limitSmallBlockSpan` | boolean | No | Limit 2-variant blocks to 20 kb and 3-variant blocks to 30 kb (default true) |
| `minHaplotypeFrequency` | number | No | Haplotypes with a smaller estimated frequency are not reported (default 0.01) |
| `founders` | boolean[] | No | Per individual; only founders are used (default all) |
| `chromosomeX` | boolean | No | Variants on chromosome X (default false) |
| `males` | boolean[] | With `chromosomeX` | Per individual; true for males |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | Detected blocks |
| `items[].start` | integer | Position of the first variant in the block |
| `items[].end` | integer | Position of the last variant in the block |
| `items[].variants` | string[] | Variant ids in the block |
| `items[].haplotypes` | object[] | EM haplotype frequencies; one `0`/`1` character per block variant |

## Errors

Genotype lists of different lengths, a genotype above 2 or an option out of range are rejected, as are `founders`/`males` of the wrong length and `chromosomeX` without `males`. Fewer than 2 variants yields no blocks.

## Examples

### Example 1: Three identical variants form one block

**User Prompt:**
> Find haplotype blocks for three variants with identical genotypes in 18 individuals at positions 100, 200, 300.

**Expected Tool Call:**
```json
{"tool": "haplotype_blocks", "arguments": {"variants": [{"variantId": "V1", "position": 100, "genotypes": [0, 0, 1, 1, 2, 2, 0, 0, 1, 1, 2, 2, 0, 0, 1, 1, 2, 2]}, {"variantId": "V2", "position": 200, "genotypes": [0, 0, 1, 1, 2, 2, 0, 0, 1, 1, 2, 2, 0, 0, 1, 1, 2, 2]}, {"variantId": "V3", "position": 300, "genotypes": [0, 0, 1, 1, 2, 2, 0, 0, 1, 1, 2, 2, 0, 0, 1, 1, 2, 2]}]}}
```

**Response:**
```json
{"items": [{"start": 100, "end": 300, "variants": ["V1", "V2", "V3"], "haplotypes": [{"haplotype": "000", "frequency": 0.5}, {"haplotype": "111", "frequency": 0.5}]}]}
```

With only the 6 individuals `0,0,1,1,2,2` the confidence interval is too wide and no block is returned, although r² = 1.

### Example 2: An independent variant separates two blocks

**User Prompt:**
> Detect blocks where V3 is uncorrelated with its neighbours.

**Expected Tool Call:**
```json
{"tool": "haplotype_blocks", "arguments": {"variants": [{"variantId": "V1", "position": 100, "genotypes": [0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2]}, {"variantId": "V2", "position": 200, "genotypes": [0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2]}, {"variantId": "V3", "position": 300, "genotypes": [0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2]}, {"variantId": "V4", "position": 400, "genotypes": [0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2]}, {"variantId": "V5", "position": 500, "genotypes": [0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 0, 0, 1, 1, 1, 2, 2, 2]}]}}
```

**Response:**
```json
{"items": [{"start": 100, "end": 200, "variants": ["V1", "V2"], "haplotypes": [{"haplotype": "00", "frequency": 0.5}, {"haplotype": "11", "frequency": 0.5}]}, {"start": 400, "end": 500, "variants": ["V4", "V5"], "haplotypes": [{"haplotype": "00", "frequency": 0.5}, {"haplotype": "11", "frequency": 0.5}]}]}
```

### Example 3: Chromosome X with hemizygous males

**User Prompt:**
> Find blocks for two chrX SNPs in 48 females and 18 males.

**Expected Tool Call:**
```json
{"tool": "haplotype_blocks", "arguments": {"variants": [{"variantId": "s0", "position": 100, "genotypes": [2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 0, 0, 2, 2]}, {"variantId": "s1", "position": 200, "genotypes": [2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 0, 0, 2, 0, 2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 0, 0, 2, 0, 2, 2, 2, 2, 2, 2, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 0, 0, 2, 0]}], "chromosomeX": true, "males": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true, true, true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true, true, true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true, true, true, true, true, true]}}
```

**Response:**
```json
{"items": [{"start": 100, "end": 200, "variants": ["s0", "s1"], "haplotypes": [{"haplotype": "11", "frequency": 0.5}, {"haplotype": "00", "frequency": 0.473684}, {"haplotype": "10", "frequency": 0.026316}]}]}
```

The haplotype frequencies equal `plink --ld` on the same data (males counted once).

## Performance

- **Time Complexity:** O(v · w · n) for the pair intervals (w = variants within `maxSpan`), plus the haplotype EM per block
- **Space Complexity:** O(v · w)

## References

- Gabriel, S. B. et al. (2002). The structure of haplotype blocks in the human genome. *Science* 296:2225–2229.

## See Also

- [linkage_disequilibrium](linkage_disequilibrium.md)
