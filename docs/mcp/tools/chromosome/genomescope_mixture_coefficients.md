# genomescope_mixture_coefficients

The mixture coefficients alpha_1..alpha_n of the GenomeScope 2.0 k-mer spectrum model (model_functions.R predict{p}_{t}, or the _unique variant for the single-copy part): the probability weights of a k-mer occurring j times for ploidy p (1..6), topology t (0..max of the ploidy: ploidy 1-3: 1; 4: 2; 5: 5; 6: 16), heterozygosity rates r1..rn (n = 0, 1, 2, 4, 6, 10 for topology 0 and p - 1 for topologies >= 1), k-mer length k and repetitiveness d in [0, 1]. They satisfy sum_j j * alpha_j = p * (1 + d) for the full model and p * (1 - d) for the unique part. isZeroModel = true (empty coefficients) when the model is 0 (rates sum above 1 or d > 1).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `genomescope_mixture_coefficients` |
| **Method ID** | `GenomeAssemblyAnalyzer.GenomeScopeMixtureCoefficients` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The mixture coefficients alpha_1..alpha_n of the GenomeScope 2.0 k-mer spectrum model (model_functions.R predict{p}_{t}, or the _unique variant for the single-copy part): the probability weights of a k-mer occurring j times for ploidy p (1..6), topology t (0..max of the ploidy: ploidy 1-3: 1; 4: 2; 5: 5; 6: 16), heterozygosity rates r1..rn (n = 0, 1, 2, 4, 6, 10 for topology 0 and p - 1 for topologies >= 1), k-mer length k and repetitiveness d in [0, 1]. They satisfy sum_j j * alpha_j = p * (1 + d) for the full model and p * (1 - d) for the unique part. isZeroModel = true (empty coefficients) when the model is 0 (rates sum above 1 or d > 1).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.GenomeScopeFit.cs#L254](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.GenomeScopeFit.cs#L254)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `ploidy` | integer | Yes | Ploidy 1..6. |
| `topology` | integer | Yes | Topology 0..max of the ploidy (0 = the base model of the ploidy). |
| `rates` | array | Yes | Heterozygosity rates r1..rn. |
| `k` | integer | Yes | k-mer length (>= 1). |
| `repetitiveness` | number | Yes | Repetitiveness d in [0, 1]. |
| `uniquePart` | boolean | No | The _unique variant (single-copy part of the model). (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isZeroModel` | boolean | see the tool description |
| `coefficients` | array | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- GenomeScope 2.0 `model_functions.R`; oracle `tools/review/oracles/B10/genomescope_models.py`.
