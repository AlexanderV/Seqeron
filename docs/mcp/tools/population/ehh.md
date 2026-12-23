# ehh

Extended haplotype homozygosity of a set of extended haplotypes (Sabeti et al. 2002).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `ehh` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateEhh(haplotypes, handling, missingAlleles)` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The fraction of chromosome pairs identical over the whole window: 1 for one chromosome, 0 for none. Missing alleles (`.` and `?` by default) follow `missingAlleleHandling`: `assume_shared` (scikit-allel; a pair keeps sharing across a missing allele) or `exclude_chromosome` (rehh; `null` when fewer than two chromosomes remain). For the decay away from a core SNP use `ehh_decay`.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes` | string[] | Yes | Extended haplotypes over the window, one string per core-carrying chromosome, all of equal length. |
| `missingAlleleHandling` | string | No | assume_shared (default) or exclude_chromosome. |
| `missingAlleles` | string | No | Characters read as missing (default ".?"). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ehh` | number \| null |  |

## Errors

| Code | Message |
|------|---------|
| 2001 | All haplotypes must have the same length. |
| 2002 | Unknown missingAlleleHandling '<value>': expected assume_shared or exclude_chromosome. |

## Examples

### One identical pair of six

**Tool Call:**
```json
{"tool": "ehh", "arguments": {"haplotypes": ["0110", "0110", "0111", "1110"]}}
```

**Response:**
```json
{"ehh": 0.16666666666666666}
```

Only the first two haplotypes are identical: C(2,2)/C(4,2) = 1/6.

## See Also

- [ehh_decay](ehh_decay.md)
- [ihs_from_haplotypes](ihs_from_haplotypes.md)
