# estimate_ancestry_unsupervised

Joint maximum-likelihood estimation of ancestry proportions and ancestral allele frequencies (unsupervised or ADMIXTURE `--supervised`, optional penalty, cross-validation and bootstrap).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `estimate_ancestry_unsupervised` |
| **Method ID** | `PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

Also calls `EstimateAncestrySupervised` (with `populationLabels`) and `CrossValidateAncestry`.

## Description

Unsupervised ADMIXTURE (Alexander, Novembre & Lange 2009): random start, five FRAPPE EM steps, then block relaxation (one sequential-quadratic-programming update of every individual's q, then of every SNP's f) with quasi-Newton acceleration (Zhou, Alexander & Lange 2011), stopping when the log-likelihood changes by less than `tolerance`. q and f are kept in [1e-5, 1 − 1e-5] as ADMIXTURE 1.3.0 does. The result is a local maximum that depends on `seed` (run several seeds and keep the highest `logLikelihood`); the labels K1..Kk are arbitrary. Frequencies refer to the allele the genotypes count (ADMIXTURE's `.P` refers to the other allele of a `.bed` file). `bootstrapReplicates > 0` adds moving-block-bootstrap standard errors and bias of q (ADMIXTURE `-B`), 3 iterations per replicate.

With `populationLabels` this is ADMIXTURE `--supervised` (Alexander & Lange 2011): a label starting with a letter or digit marks a reference individual, whose q stays at 100 % of that population (1 − (K−1)·1e-5 as in the `.Q` file); null, blank or `-` marks an individual to estimate; F is estimated from all individuals. `lambda` > 0 maximizes L − λ Σ ln(1+q/ε)/ln(1+1/ε) (`-l`/`-e`). `crossValidationFolds` = v partitions the observed genotypes into v folds, masks each in turn, re-estimates from the full estimate with `crossValidationIterations` iterations and reports the mean deviance residual n ln(n/μ) + (2−n) ln((2−n)/(2−μ)) (`--cv`); compare K by this error (ADMIXTURE draws its folds with another random stream, so errors agree only statistically).

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.Ancestry.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.Ancestry.cs)
- Algorithm doc: [Ancestry_Estimation.md](../../../algorithms/Population_Genetics/Ancestry_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `individuals` | object[] | Yes | `individualId` and `genotypes` (0/1/2; other values missing), equal lengths |
| `populations` | integer | Yes | K, 1 to 100; with `populationLabels` the number of distinct labels |
| `seed` | integer | No | Random start and bootstrap (default 43) |
| `algorithm` | string | No | `block` (default) or `em` |
| `secantConditions` | integer | No | Quasi-Newton q (default 3; 0 = none) |
| `maxIterations` | integer | No | Default 1000 |
| `tolerance` | number | No | Default 1e-4 |
| `bootstrapReplicates` | integer | No | 0 = none |
| `bootstrapBlockSize` | integer | No | Block length in SNPs |
| `snpPositions` | object[] | No | `{chromosome, position}` per SNP, used when no block size is given |
| `populationLabels` | (string|null)[] | No | ADMIXTURE `--supervised`: `.pop` entry per individual; labelled individuals keep 100 % of their population, F is estimated from everyone |
| `lambda` | number | No | Penalized estimation strength (ADMIXTURE `-l`, Alexander & Lange 2011): L - lambda * sum ln(1+q/epsilon)/ln(1+1/epsilon). Default 0 |
| `epsilon` | number | No | Penalty shape in (0, 1) (ADMIXTURE `-e`). Default 0.1 |
| `crossValidationFolds` | integer | No | ADMIXTURE `--cv` folds (2-100; its default is 5). Default 0 = none |
| `crossValidationIterations` | integer | No | Iterations per fold (ADMIXTURE `-c`). Default 3, at most 1000 |
| `haploid` | string | No | Haploid genotypes (ADMIXTURE --haploid): "*" or "sex:chromosomes" with sex male, female or * and chromosomes * or a comma-separated list, e.g. "male:23,24". Haploid genotypes are coded 0 or 2 (1 is an error). Default: all diploid. |
| `sexes` | integer[] | No | Sex of every individual as in a PLINK .fam file (1 male, 2 female, other unknown); needed when haploid names male or female. |
| `snpChromosomes` | string[] | No | Chromosome of every SNP, needed when haploid lists chromosomes; default: taken from snpPositions. |

## Haploid data

`haploid` is ADMIXTURE's `--haploid` argument (manual 1.3, section 2.13). A haploid genotype is one allele: it is coded 0 or 2 and contributes half of the diploid log-likelihood term (same estimates and log-likelihood as ADMIXTURE 1.3.0). A sex of `*` covers individuals of unknown sex too, as the manual states ("All data is haploid"); the 1.3.0 binary leaves them diploid. A specification that matches no individual or SNP changes nothing. ADMIXTURE requires numeric chromosome names; here they are compared as text.
With `crossValidationFolds` the residual of a haploid genotype is the binomial deviance of its single allele (half of the diploid formula); the 1.3.0 binary reports 0 for haploid entries.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | object | `individualId`, `proportions` (K1..Kk), and with bootstrap `standardErrors`, `bias` |
| `populations[]` | object | `populationId`, `alleleFrequencies` (null for a SNP without genotypes) |
| `logLikelihood` | number | Eq. 2 without binomial coefficients (as ADMIXTURE prints it) |
| `iterations`, `converged` | integer, boolean | Main-algorithm iterations |
| `objective` | number | `logLikelihood` minus the penalty |
| `crossValidationError`, `crossValidationFoldErrors` | number, number[] | Cross-validation only |
| `blockSize` | integer | Bootstrap only |

## Errors

No individuals, unequal genotype lengths, an individual without any genotype, K below 1 or different from the number of labels, no labelled individual, negative options, `lambda` < 0 or `epsilon` outside (0, 1), a penalty with `em`, an unknown `algorithm`, a bootstrap without a usable block size, folds below 2 or above the number of genotypes, an invalid haploid specification, missing sexes or chromosomes it needs, or a heterozygous haploid genotype, or a limit exceeded (populations 100, secantConditions 20, maxIterations 100000, bootstrapReplicates 10000, crossValidationFolds 100, crossValidationIterations 1000).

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
{"items": [{"individualId": "a", "proportions": {"K1": 1e-05, "K2": 0.99999}}, {"individualId": "b", "proportions": {"K1": 1e-05, "K2": 0.99999}}, {"individualId": "c", "proportions": {"K1": 0.99999, "K2": 1e-05}}, {"individualId": "d", "proportions": {"K1": 0.99999, "K2": 1e-05}}], "populations": [{"populationId": "K1", "alleleFrequencies": [1e-05, 1e-05, 1e-05, 1e-05, 1e-05, 1e-05]}, {"populationId": "K2", "alleleFrequencies": [0.99999, 0.99999, 0.99999, 0.99999, 0.99999, 0.99999]}], "logLikelihood": -0.00096, "iterations": 2, "converged": true, "objective": -0.00096}
```

## Performance

- **Time Complexity:** O(iterations · individuals · SNPs · K²)
- **Space Complexity:** O((individuals + SNPs) · K) beyond the genotypes

## References

- Alexander, D. H., Novembre, J., Lange, K. (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research* 19(9):1655–1664.
- Alexander, D. H., Lange, K. (2011). Enhancements to the ADMIXTURE algorithm for individual ancestry estimation. *BMC Bioinformatics* 12:246.
- Zhou, H., Alexander, D., Lange, K. (2011). A quasi-Newton acceleration for high-dimensional optimization algorithms. *Statistics and Computing* 21:261–273.

## See Also

- [estimate_ancestry](estimate_ancestry.md)
