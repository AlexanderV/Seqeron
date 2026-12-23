# estimate_ancestry_unsupervised

Joint maximum-likelihood estimation of ancestry proportions and ancestral allele frequencies.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `estimate_ancestry_unsupervised` |
| **Method ID** | `PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Unsupervised ADMIXTURE (Alexander, Novembre & Lange 2009): random start, five FRAPPE EM steps, then block relaxation (one sequential-quadratic-programming update of every individual's q, then of every SNP's f) with quasi-Newton acceleration (Zhou, Alexander & Lange 2011), stopping when the log-likelihood changes by less than `tolerance`. q and f are kept in [1e-5, 1 − 1e-5] as ADMIXTURE 1.3.0 does. The result is a local maximum that depends on `seed` (run several seeds and keep the highest `logLikelihood`); the labels K1..Kk are arbitrary. Frequencies refer to the allele the genotypes count (ADMIXTURE's `.P` refers to the other allele of a `.bed` file). `bootstrapReplicates > 0` adds moving-block-bootstrap standard errors and bias of q (ADMIXTURE `-B`), 3 iterations per replicate.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.Ancestry.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.Ancestry.cs)
- Algorithm doc: [Ancestry_Estimation.md](../../../algorithms/Population_Genetics/Ancestry_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `individuals` | object[] | Yes | `individualId` and `genotypes` (0/1/2; other values missing), equal lengths |
| `populations` | integer | Yes | K, at least 2 |
| `seed` | integer | No | Random start and bootstrap (default 43) |
| `algorithm` | string | No | `block` (default) or `em` |
| `secantConditions` | integer | No | Quasi-Newton q (default 3; 0 = none) |
| `maxIterations` | integer | No | Default 1000 |
| `tolerance` | number | No | Default 1e-4 |
| `bootstrapReplicates` | integer | No | 0 = none |
| `bootstrapBlockSize` | integer | No | Block length in SNPs |
| `snpPositions` | object[] | No | `{chromosome, position}` per SNP, used when no block size is given |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | object | `individualId`, `proportions` (K1..Kk), and with bootstrap `standardErrors`, `bias` |
| `populations[]` | object | `populationId`, `alleleFrequencies` (null for a SNP without genotypes) |
| `logLikelihood` | number | Eq. 2 without binomial coefficients (as ADMIXTURE prints it) |
| `iterations`, `converged` | integer, boolean | Main-algorithm iterations |
| `blockSize` | integer | Bootstrap only |

## Errors

No individuals, unequal genotype lengths, an individual without any genotype, K below 2, negative options, an unknown `algorithm`, or a bootstrap without a usable block size.

## Examples

### Example 1: Two groups fixed for opposite alleles

**User Prompt:**
> Split these four individuals into two ancestral populations.

**Expected Tool Call:**
```json
{"tool": "estimate_ancestry_unsupervised", "arguments": {"individuals": [{"individualId": "a", "genotypes": [2, 2, 2, 2, 2, 2]}, {"individualId": "b", "genotypes": [2, 2, 2, 2, 2, 2]}, {"individualId": "c", "genotypes": [0, 0, 0, 0, 0, 0]}, {"individualId": "d", "genotypes": [0, 0, 0, 0, 0, 0]}], "populations": 2}}
```

**Response:**
```json
{"items": [{"individualId": "a", "proportions": {"K1": 1e-05, "K2": 0.99999}}, {"individualId": "b", "proportions": {"K1": 1e-05, "K2": 0.99999}}, {"individualId": "c", "proportions": {"K1": 0.99999, "K2": 1e-05}}, {"individualId": "d", "proportions": {"K1": 0.99999, "K2": 1e-05}}], "populations": [{"populationId": "K1", "alleleFrequencies": [1e-05, 1e-05, 1e-05, 1e-05, 1e-05, 1e-05]}, {"populationId": "K2", "alleleFrequencies": [0.99999, 0.99999, 0.99999, 0.99999, 0.99999, 0.99999]}], "logLikelihood": -0.00096, "iterations": 2, "converged": true}
```

## Performance

- **Time Complexity:** O(iterations · individuals · SNPs · K²)
- **Space Complexity:** O((individuals + SNPs) · K) beyond the genotypes

## References

- Alexander, D. H., Novembre, J., Lange, K. (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research* 19(9):1655–1664.
- Zhou, H., Alexander, D., Lange, K. (2011). A quasi-Newton acceleration for high-dimensional optimization algorithms. *Statistics and Computing* 21:261–273.

## See Also

- [estimate_ancestry](estimate_ancestry.md)
