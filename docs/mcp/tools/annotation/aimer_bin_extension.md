# aimer_bin_extension

AIMER bin_extension (imprinting-like allele-specific methylated regions, Luo et al. 2024).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `aimer_bin_extension` |
| **Method ID** | `EpigeneticsAnalyzer.ExtendAimerBins` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

AIMER bin_extension (Luo et al. 2024, Methods 2.4): valid bins (|m1-m2| > validDiffScore, minor fraction > validMinorFraction) are chained while the distance to the previous valid bin is <= maxGap; bins in between belong to the region. A region is kept when its mean diff score > minMeanDiffScore, its largest CpG count > minMaxCpGCount and its mean minor fraction > minMeanMinorFraction; the longest region per chromosome is returned unless longestPerChromosome is false.

The five get_amr regression coefficients are not published in the paper or its supplement; they are a required input of `aimer_get_amr`
(no built-in default). The sliding of the 300-bp window and the read-to-bin assignment of `get_bin` are not specified by the paper and are done by
the caller. See the EPIGEN-CHROM-001 Evidence for the exact limits and the comparison with the shipped AIMER 0.1.1 example.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.AlleleSpecificMethylation.cs#L305](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.AlleleSpecificMethylation.cs#L305)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `bins` | array | Yes | Bins of aimer_get_bin |
| `validDiffScore` | number | No (default 0.85) | Valid bin: diff score greater than this |
| `validMinorFraction` | number | No (default 0.3) | Valid bin: minor fraction greater than this |
| `maxGap` | integer | No (default 700) | Maximum distance (bp) between chained valid bins |
| `minMeanDiffScore` | number | No (default 0.9) | Region: mean diff score greater than this |
| `minMaxCpGCount` | integer | No (default 10) | Region: largest CpG count greater than this |
| `minMeanMinorFraction` | number | No (default 0.4) | Region: mean minor fraction greater than this |
| `longestPerChromosome` | boolean | No (default true) | Keep only the longest region of each chromosome |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `regions` | array | Extended regions (chromosome, start, end, score = mean diff score, maxCpG, ratio = mean minor fraction, binCount) |


## Errors

| Code | Message |
|------|---------|
| 1001 | bins is null |

## Examples

### Example 1: Two adjacent valid bins merge into one region

**Request:**
```json
{"bins": [{"chromosome": "chr1", "start": 1000, "end": 1300, "m1": 0.01, "m2": 0.98, "group1Reads": 20, "group2Reads": 20, "averageMethylation": 0.5, "cpGCount": 15, "alpha": 0.5}, {"chromosome": "chr1", "start": 1400, "end": 1700, "m1": 0.02, "m2": 0.97, "group1Reads": 19, "group2Reads": 21, "averageMethylation": 0.5, "cpGCount": 12, "alpha": 0.5}]}
```

**Response:**
```json
{"regions": [{"chromosome": "chr1", "start": 1000, "end": 1700, "score": 0.96, "maxCpG": 15, "ratio": 0.4875, "binCount": 2}]}
```

## Performance

- **Time Complexity:** O(iterations * reads) for `aimer_get_bin`; O(bins log bins) for `aimer_bin_extension`; O(regions * (genes + DMRs + tissue genes)) for `aimer_get_amr`

## See Also

- [aimer_get_bin](aimer_get_bin.md)
- [aimer_get_amr](aimer_get_amr.md)
