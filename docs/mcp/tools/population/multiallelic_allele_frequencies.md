# multiallelic_allele_frequencies

Frequency of every allele at one multi-allelic locus from per-individual genotype calls (scikit-allel to_frequencies).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `multiallelic_allele_frequencies` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateAlleleFrequencies(genotypeCalls)` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

A call lists the allele indices an individual carries (0 = reference, 1.. = alternates, as VCF `GT`), any ploidy. A negative index is a missing allele and leaves the allele number. Element `i` of the result is the frequency of allele `i`, up to the highest observed index; the list is empty when no allele is called.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genotypeCalls` | integer[][] | Yes | One genotype call per individual: the allele indices it carries (negative = missing). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `frequencies` | number[] | Element i is the frequency of allele index i. |

## Errors

| Code | Message |
|------|---------|
| 2001 | A genotype call cannot be null. |
| 2002 | Allele indices are limited to 100000. |

## Examples

### Three alleles, one missing allele

**Tool Call:**
```json
{"tool": "multiallelic_allele_frequencies", "arguments": {"genotypeCalls": [[0, 1], [2, 2], [-1, 0]]}}
```

**Response:**
```json
{"frequencies": [0.4, 0.2, 0.4]}
```

Five alleles are called: two of allele 0, one of allele 1, two of allele 2.

## See Also

- [multiallelic_minor_allele_frequency](multiallelic_minor_allele_frequency.md)
- [allele_frequencies](allele_frequencies.md)
