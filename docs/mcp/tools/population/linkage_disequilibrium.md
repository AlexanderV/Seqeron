# linkage_disequilibrium

Compute pairwise linkage disequilibrium (D' and r²) between two variants.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `linkage_disequilibrium` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateLD` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

From unphased per-individual genotype pairs (0/1/2 allele counts, negative = missing, deleted pairwise), computes:

- **d**, **dPrime** (|D'|, Lewontin 1964) and **haplotypeRSquared** from the maximum-likelihood two-locus haplotype frequencies (PLINK `--ld`).
- **rSquared**, the squared correlation of the allele counts, which needs no phasing (PLINK `--r2`).

A monomorphic variant or no jointly typed individual gives `null` statistics. Variant ids and distance are echoed unchanged.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs#L1158](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs#L1158)
- Algorithm doc: [Linkage_Disequilibrium.md](../../../algorithms/Population_Genetics/Linkage_Disequilibrium.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variant1Id` | string | Yes | Variant 1 identifier |
| `variant2Id` | string | Yes | Variant 2 identifier |
| `genotypes` | object[] | Yes | Per-individual `{geno1, geno2}` pairs (0/1/2, negative = missing) |
| `distance` | integer | Yes | Genomic distance between variants |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variant1` / `variant2` | string | Echoed variant ids |
| `dPrime` | number or null | |D'| in [0, 1] |
| `rSquared` | number or null | Squared allele-count correlation |
| `d` | number or null | Signed maximum-likelihood D |
| `haplotypeRSquared` | number or null | D^2 / (p1 q1 p2 q2) |
| `distance` | number | Echoed genomic distance |

## Errors

A genotype above 2 is rejected. Undefined statistics are `null`.

## Examples

### Example 1: Perfect LD

**User Prompt:**
> LD between two variants with identical genotype vectors.

**Expected Tool Call:**
```json
{
  "tool": "linkage_disequilibrium",
  "arguments": {
    "variant1Id": "V1", "variant2Id": "V2",
    "genotypes": [
      { "geno1": 0, "geno2": 0 }, { "geno1": 0, "geno2": 0 },
      { "geno1": 1, "geno2": 1 }, { "geno1": 1, "geno2": 1 },
      { "geno1": 2, "geno2": 2 }, { "geno1": 2, "geno2": 2 }
    ],
    "distance": 1000
  }
}
```

**Response:**
```json
{ "variant1": "V1", "variant2": "V2", "dPrime": 1.0, "rSquared": 1.0, "distance": 1000, "d": 0.25, "haplotypeRSquared": 1.0 }
```

### Example 2: No LD (balanced design)

**User Prompt:**
> LD for two variants where every genotype combination appears equally.

**Expected Tool Call:**
```json
{
  "tool": "linkage_disequilibrium",
  "arguments": {
    "variant1Id": "V1", "variant2Id": "V2",
    "genotypes": [
      { "geno1": 0, "geno2": 0 }, { "geno1": 0, "geno2": 1 }, { "geno1": 0, "geno2": 2 },
      { "geno1": 1, "geno2": 0 }, { "geno1": 1, "geno2": 1 }, { "geno1": 1, "geno2": 2 },
      { "geno1": 2, "geno2": 0 }, { "geno1": 2, "geno2": 1 }, { "geno1": 2, "geno2": 2 }
    ],
    "distance": 1000
  }
}
```

**Response:**
```json
{ "variant1": "V1", "variant2": "V2", "dPrime": 0.0, "rSquared": 0.0, "distance": 1000, "d": 0.0, "haplotypeRSquared": 0.0 }
```

## Performance

- **Time Complexity:** O(n) in the number of individuals
- **Space Complexity:** O(1)

## References

- Hill, W. G., Robertson, A. (1968). Linkage disequilibrium in finite populations. *Theor. Appl. Genet.* 38:226–231.
- Lewontin, R. C. (1964). The interaction of selection and linkage. *Genetics* 49:49–67.

## See Also

- [haplotype_blocks](haplotype_blocks.md)
