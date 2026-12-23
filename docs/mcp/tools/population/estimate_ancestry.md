# estimate_ancestry

Estimate per-individual ancestry proportions against fixed reference populations.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `estimate_ancestry` |
| **Method ID** | `PopulationGeneticsAnalyzer.EstimateAncestry` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Projection ADMIXTURE (`-P`): for each individual the ancestry vector q (one fraction per reference population) is the maximum-likelihood estimate of the binomial admixture model (Alexander, Novembre & Lange 2009, Eq. 2) with the reference allele-1 frequencies held fixed. The default optimizer is ADMIXTURE's block relaxation (sequential quadratic programming); `algorithm = "em"` selects the FRAPPE EM update (Eq. 4), which converges slowly and can stop well short of the maximum at the default tolerance. Iteration stops when the log-likelihood gain is below `tolerance` (Eq. 5). `bootstrapReplicates > 0` adds moving-block-bootstrap standard errors and bias (ADMIXTURE `-P -B`): SNP blocks of `bootstrapBlockSize` (or ceil(10 Mb / mean marker spacing) from `snpPositions`) are resampled and q is re-estimated with 3 iterations. For unknown reference frequencies use [estimate_ancestry_unsupervised](estimate_ancestry_unsupervised.md).

- Genotype `Genotypes[j]` is the number of copies of allele 1 at SNP j (0, 1, or 2); any other value is treated as missing and that SNP is skipped. (ADMIXTURE's `.bed` input counts the other allele; pass frequencies and genotypes for the same allele.)
- A SNP whose observed allele has frequency 0 in every panel is uninformative and is skipped.
- Each individual's genotype length must equal the reference-panel SNP count; otherwise the call fails and names the individual.
- Proportions are keyed by reference-population id and sum to 1. With `maxIterations = 0` the uniform starting point 1/K is returned.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
- Algorithm doc: [Ancestry_Estimation.md](../../../algorithms/Population_Genetics/Ancestry_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `individuals` | object[] | Yes | Individuals with `individualId` and `genotypes` (0/1/2 per SNP) |
| `referencePops` | object[] | Yes | Reference populations with `populationId` and `alleleFrequencies` (allele-1 freq per SNP) |
| `maxIterations` | integer | No | Maximum iterations per individual (default 100, at most 100000) |
| `algorithm` | string | No | `block` (default) or `em` |
| `tolerance` | number | No | Log-likelihood gain stopping threshold (default 1e-4) |
| `bootstrapReplicates` | integer | No | Block-bootstrap replicates (0 = none, at most 10000; block algorithm only) |
| `bootstrapBlockSize` | integer | No | Block length in SNPs |
| `snpPositions` | object[] | No | `{chromosome, position}` per SNP, used when no block size is given |
| `seed` | integer | No | Bootstrap seed (default 43) |
| `lambda` | number | No | Penalized estimation strength (ADMIXTURE `-l`, Alexander & Lange 2011): L - lambda * sum ln(1+q/epsilon)/ln(1+1/epsilon). Default 0 |
| `epsilon` | number | No | Penalty shape in (0, 1) (ADMIXTURE `-e`). Default 0.1 |
| `haploid` | string | No | Haploid genotypes (ADMIXTURE --haploid): "*" or "sex:chromosomes" with sex male, female or * and chromosomes * or a comma-separated list, e.g. "male:23,24". Haploid genotypes are coded 0 or 2 (1 is an error). Default: all diploid. |
| `sexes` | integer[] | No | Sex of every individual as in a PLINK .fam file (1 male, 2 female, other unknown); needed when haploid names male or female. |
| `snpChromosomes` | string[] | No | Chromosome of every SNP, needed when haploid lists chromosomes; default: taken from snpPositions. |

## Haploid data

`haploid` is ADMIXTURE's `--haploid` argument (manual 1.3, section 2.13). A haploid genotype is one allele: it is coded 0 or 2 and contributes half of the diploid log-likelihood term (same estimates and log-likelihood as ADMIXTURE 1.3.0). A sex of `*` covers individuals of unknown sex too, as the manual states ("All data is haploid"); the 1.3.0 binary leaves them diploid. A specification that matches no individual or SNP changes nothing. ADMIXTURE requires numeric chromosome names; here they are compared as text.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | One entry per valid individual |
| `items[].individualId` | string | Individual identifier |
| `items[].proportions` | object | Map of reference-population id → ancestry fraction (sums to 1) |
| `items[].standardErrors`, `items[].bias` | object | Bootstrap only |
| `blockSize` | integer | Bootstrap only |

## Errors

Empty individuals or empty reference panels return an empty result. An error is raised for a frequency outside [0,1], panels of different length, a duplicate `populationId`, an individual with no informative genotype (as ADMIXTURE rejects all-missing individuals), a negative `maxIterations`/`tolerance`, `lambda` < 0, `epsilon` outside (0, 1), a penalty with `em`, `maxIterations` above 100000 or `bootstrapReplicates` above 10000, or an unknown `algorithm`. Also: an invalid haploid specification, missing sexes or chromosomes it needs, or a heterozygous haploid genotype.

## Examples

### Example 1: One EM iteration on a symmetric panel

**User Prompt:**
> Run one iteration of ancestry estimation for genotype (2, 0) against panels A=(0.8,0.2), B=(0.2,0.8).

**Expected Tool Call:**
```json
{
  "tool": "estimate_ancestry",
  "arguments": {
    "individuals": [{ "individualId": "IND1", "genotypes": [2, 0] }],
    "referencePops": [
      { "populationId": "A", "alleleFrequencies": [0.8, 0.2] },
      { "populationId": "B", "alleleFrequencies": [0.2, 0.8] }
    ],
    "maxIterations": 1,
    "algorithm": "em"
  }
}
```

**Response:**
```json
{ "items": [{ "individualId": "IND1", "proportions": { "A": 0.8, "B": 0.2 } }] }
```

Each SNP mix = 0.5; Eq. 4 gives q_A = (1.6 + 1.6)/(2·2) = 0.8, q_B = 0.2.

### Example 2: Converged diagnostic individual

**User Prompt:**
> Estimate ancestry to convergence for the same input.

**Expected Tool Call:**
```json
{
  "tool": "estimate_ancestry",
  "arguments": {
    "individuals": [{ "individualId": "IND1", "genotypes": [2, 0] }],
    "referencePops": [
      { "populationId": "A", "alleleFrequencies": [0.8, 0.2] },
      { "populationId": "B", "alleleFrequencies": [0.2, 0.8] }
    ],
    "maxIterations": 1000
  }
}
```

**Response:**
```json
{ "items": [{ "individualId": "IND1", "proportions": { "A": 1.0, "B": 0.0 } }] }
```

The maximum of the likelihood is the simplex vertex: this genotype is fully population-A ancestry.

### Example 3: Block-bootstrap standard errors

**User Prompt:**
> Give standard errors for the ancestry of this individual.

**Expected Tool Call:**
```json
{"tool": "estimate_ancestry", "arguments": {"individuals": [{"individualId": "IND1", "genotypes": [1, 2, 0, 1, 1, 1]}], "referencePops": [{"populationId": "A", "alleleFrequencies": [0.9, 0.8, 0.1, 0.2, 0.5, 0.5]}, {"populationId": "B", "alleleFrequencies": [0.1, 0.2, 0.9, 0.8, 0.5, 0.5]}], "bootstrapReplicates": 100, "bootstrapBlockSize": 2}}
```

**Response:**
```json
{"items": [{"individualId": "IND1", "proportions": {"A": 0.845875, "B": 0.154125}, "standardErrors": {"A": 0.137582, "B": 0.137582}, "bias": {"A": 0.01231, "B": -0.01231}}], "blockSize": 2}
```

## Performance

- **Time Complexity:** O(individuals · iterations · (SNPs · K² + K³))
- **Space Complexity:** O(SNPs + K²) per individual

## References

- Alexander, D. H., Novembre, J., Lange, K. (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research* 19(9):1655–1664.

## See Also

- [f_statistics](f_statistics.md), [pairwise_fst](pairwise_fst.md)
