# observed_heterozygosity

Observed heterozygosity of one locus: fraction of genotyped individuals carrying at least two different alleles.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `observed_heterozygosity` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateObservedHeterozygosity` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

As scikit-allel `heterozygosity_observed`. A call that is empty or holds a negative (missing) allele is excluded; the value is `null` when no individual is genotyped. It needs genotypes of individuals, so `diversity_statistics` (haploid sequences) cannot provide it.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genotypeCalls` | integer[][] | Yes | One genotype call per individual: the allele indices it carries (negative = missing). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `heterozygosityObserved` | number \| null |  |

## Errors

| Code | Message |
|------|---------|
| 2001 | A genotype call cannot be null. |

## Examples

### Two heterozygotes of three called

**Tool Call:**
```json
{"tool": "observed_heterozygosity", "arguments": {"genotypeCalls": [[0, 1], [1, 1], [0, 2], [-1, 0]]}}
```

**Response:**
```json
{"heterozygosityObserved": 0.6666666666666666}
```

The fourth call has a missing allele and is excluded.

## See Also

- [diversity_statistics](diversity_statistics.md)
- [hardy_weinberg_test](hardy_weinberg_test.md)
