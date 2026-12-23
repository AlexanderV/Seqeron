# runs_of_homozygosity

Identify runs of homozygosity (ROH) from per-SNP genotype calls.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `runs_of_homozygosity` |
| **Method ID** | `PopulationGeneticsAnalyzer.FindROH` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds ROH on one chromosome of one individual (positions need not be pre-sorted). `method: "plink"` (default) is the PLINK `--homozyg` scanning-window algorithm: a SNP is eligible when the share of covering windows with few heterozygous/missing calls reaches `windowThreshold`; consecutive eligible SNPs are cut at gaps > `maxGap` (and by `maxHeterozygotes` if given) and filtered by SNP count, length (end − start + 1) and density. `method: "consecutive"` is the window-free method of Marras et al. 2015 with detectRUNS rules. Genotype 0/2 homozygous, 1 heterozygous, negative missing.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
- Algorithm doc: [Runs_Of_Homozygosity.md](../../../algorithms/Population_Genetics/Runs_Of_Homozygosity.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genotypes` | object[] | Yes | Per-SNP `{position, genotype}` (0/1/2, negative = missing) of one chromosome |
| `minSnps` | integer | No | Minimum SNPs in a run (default 100) |
| `minLength` | integer | No | Minimum run length in bp (default 1,000,000) |
| `maxHeterozygotes` | integer | No | Maximum heterozygotes in a run (default: unlimited for plink, 0 for consecutive) |
| `maxGap` | integer | No | Maximum bp between neighbouring SNPs (default 1,000,000) |
| `method` | string | No | `plink` (default) or `consecutive` |
| `windowSnps` | integer | No | plink: window size in SNPs (default 50) |
| `windowMaxHeterozygotes` | integer | No | plink: heterozygotes per window hit (default 1) |
| `windowMaxMissing` | integer | No | plink: missing calls per window hit (default 5) |
| `windowThreshold` | number | No | plink: minimum window hit rate in (0, 1] (default 0.05) |
| `maxBpPerSnp` | integer | No | plink: maximum bp per SNP of a run (default 50,000) |
| `maxMissing` | integer | No | consecutive: missing calls per run (default 0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | Reported runs |
| `items[].start` | integer | Position of the first SNP in the run |
| `items[].end` | integer | Position of the last SNP in the run |
| `items[].snpCount` | integer | Number of SNPs in the run |

## Errors

| Code | Message |
|------|---------|
| 1001 | Threshold out of range, genotype code above 2, or unknown `method`. |

## Examples

### Example 1: One uninterrupted run (consecutive method)

**User Prompt:**
> Find ROH in 5 homozygous SNPs spaced 20 kb apart, at least 5 SNPs and 80 kb.

**Expected Tool Call:**
```json
{
  "tool": "runs_of_homozygosity",
  "arguments": {
    "genotypes": [
      {"position": 0, "genotype": 0},
      {"position": 20000, "genotype": 0},
      {"position": 40000, "genotype": 0},
      {"position": 60000, "genotype": 0},
      {"position": 80000, "genotype": 0}
    ],
    "method": "consecutive",
    "minSnps": 5,
    "minLength": 80000
  }
}
```

**Response:**
```json
{ "items": [{ "start": 0, "end": 80000, "snpCount": 5 }] }
```

5 SNPs span 80 kb, meeting both minima: one run.

### Example 2: Run shorter than minSnps → no runs

**User Prompt:**
> The same SNPs with minSnps = 100.

**Expected Tool Call:**
```json
{
  "tool": "runs_of_homozygosity",
  "arguments": {
    "genotypes": [
      {"position": 0, "genotype": 0},
      {"position": 20000, "genotype": 0},
      {"position": 40000, "genotype": 0},
      {"position": 60000, "genotype": 0},
      {"position": 80000, "genotype": 0}
    ],
    "minSnps": 100
  }
}
```

**Response:**
```json
{ "items": [] }
```

## Performance

- **Time Complexity:** O(n log n) (positions sorted internally)
- **Space Complexity:** O(n)

## References

- PLINK 1.9 `--homozyg` documentation; Chang, C. C. et al. (2015). *GigaScience* 4:7.
- Marras, G. et al. (2015). *Anim. Genet.* 46(2):110–121 (consecutive-runs method).

## See Also

- [inbreeding_from_roh](inbreeding_from_roh.md)
