# multiallelic_minor_allele_frequency

Minor allele frequency of a multi-allelic locus: second most common allele, or all non-major alleles.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `multiallelic_minor_allele_frequency` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateMultiallelicMAF` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Frequencies are computed as in `multiallelic_allele_frequencies`. `second_most_common` is the dbSNP / textbook MAF; `non_major` is 1 minus the major allele frequency (PLINK 2 `--maf` default). 0 for a monomorphic locus, `null` when no allele is called.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genotypeCalls` | integer[][] | Yes | One genotype call per individual: the allele indices it carries (negative = missing). |
| `definition` | string | No | second_most_common (default) or non_major; case-insensitive. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `maf` | number \| null |  |

## Errors

| Code | Message |
|------|---------|
| 2001 | Unknown definition '<value>': expected second_most_common or non_major. |
| 2002 | Allele indices are limited to 100000. |

## Examples

### Non-major definition

**Tool Call:**
```json
{"tool": "multiallelic_minor_allele_frequency", "arguments": {"genotypeCalls": [[0, 1], [2, 2], [-1, 0]], "definition": "non_major"}}
```

**Response:**
```json
{"maf": 0.6}
```

Frequencies are 0.4, 0.2, 0.4; everything but the major allele is 0.6 (the second most common allele has 0.4).

## See Also

- [multiallelic_allele_frequencies](multiallelic_allele_frequencies.md)
- [minor_allele_frequency](minor_allele_frequency.md)
