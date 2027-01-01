# analyze_karyotype

Analyze a karyotype from chromosome descriptors.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `analyze_karyotype` |
| **Method ID** | `ChromosomeAnalyzer.AnalyzeKaryotype` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Groups autosomes by base name (stripping a trailing `_N` numeric copy suffix, e.g. `chr1_1` and
`chr1_2` both group under `chr1`), counts copies per group, and flags any group whose copy count
differs from `expectedPloidyLevel` as an aneuploidy named by its absolute copy count
(Nullisomy/Monosomy/Disomy/Trisomy/Tetrasomy/Pentasomy/Polysomy). RefSeq accessions without version
(`NC_000001`) are kept whole. Sex chromosomes are listed separately and assessed by their total number:
45,X → `Monosomy chrX`, 47,XXX → `Trisomy chrX`, 47,XXY → `Trisomy sex chromosomes (chrX, chrX, chrY)`;
XX and XY are normal in a diploid. A Y without an X (46,YY) adds `Nullisomy chrX`, a W without a Z `Nullisomy chrZ`. Reports total counts, genome size, mean chromosome
length, and the list of abnormalities.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L189](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L189)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Chromosome descriptors `{ name, length, isSexChromosome }`. Empty list → empty karyotype. |
| `expectedPloidyLevel` | integer | No | Expected copies per autosome (default 2, must be > 0). |
| `expectedSexChromosomeCount` | integer | No | Expected total number of sex chromosomes (default: `expectedPloidyLevel`, assessed only when sex chromosomes are present). E.g. 1 for an X0 male. |
| `expectedAutosomes` | string[] | No | Autosome names that must be present; missing ones are reported as `Nullisomy`. Default: not checked. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `totalChromosomes` | integer | Number of input chromosomes. |
| `autosomeCount` | integer | Number of non-sex chromosomes. |
| `sexChromosomes` | string[] | Names of sex chromosomes. |
| `totalGenomeSize` | integer | Sum of all lengths (bp). |
| `meanChromosomeLength` | number | Mean length across all chromosomes. |
| `ploidyLevel` | integer | Echoes `expectedPloidyLevel`. |
| `hasAneuploidy` | boolean | True if `abnormalities` is not empty. |
| `abnormalities` | string[] | e.g. `"Trisomy chr21"`, `"Monosomy chr1"`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Chromosomes cannot be null |
| 1002 | Expected ploidy level must be positive |
| 1003 | Expected sex chromosome count cannot be negative |

## Examples

### Example 1: Normal diploid set (2 autosome pairs + XY)

**Tool Call:**
```json
{
  "tool": "analyze_karyotype",
  "arguments": {
    "chromosomes": [
      {"name": "chr1_1", "length": 248956422, "isSexChromosome": false},
      {"name": "chr1_2", "length": 248956422, "isSexChromosome": false},
      {"name": "chr2_1", "length": 242193529, "isSexChromosome": false},
      {"name": "chr2_2", "length": 242193529, "isSexChromosome": false},
      {"name": "chrX", "length": 156040895, "isSexChromosome": true},
      {"name": "chrY", "length": 57227415, "isSexChromosome": true}
    ]
  }
}
```

**Response:**
```json
{
  "totalChromosomes": 6,
  "autosomeCount": 4,
  "sexChromosomes": ["chrX", "chrY"],
  "totalGenomeSize": 1195568212,
  "meanChromosomeLength": 199261368.66666666,
  "ploidyLevel": 2,
  "hasAneuploidy": false,
  "abnormalities": []
}
```

### Example 2: Trisomy 21

**Tool Call:**
```json
{
  "tool": "analyze_karyotype",
  "arguments": {
    "chromosomes": [
      {"name": "chr21_1", "length": 46709983, "isSexChromosome": false},
      {"name": "chr21_2", "length": 46709983, "isSexChromosome": false},
      {"name": "chr21_3", "length": 46709983, "isSexChromosome": false}
    ]
  }
}
```

**Response:**
```json
{
  "totalChromosomes": 3,
  "autosomeCount": 3,
  "sexChromosomes": [],
  "totalGenomeSize": 140129949,
  "meanChromosomeLength": 46709983,
  "ploidyLevel": 2,
  "hasAneuploidy": true,
  "abnormalities": ["Trisomy chr21"]
}
```

## References

- [ChromosomeAnalyzer.AnalyzeKaryotype](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L189)
- Aneuploidy terms by copy count (Wikipedia: Aneuploidy); sex-chromosome aneuploidies: PMC10491423.
