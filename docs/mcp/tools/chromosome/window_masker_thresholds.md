# window_masker_thresholds

NCBI WindowMasker thresholds T_low / T_extend / T_threshold / T_high from percentiles of the pooled unit-count distribution of the sequences (windowmasker -mk_counts; defaults -th 90,99,99.5,99.8; units counted on both strands, counts above 500 pooled): threshold j is the smallest count whose cumulative share of distinct units reaches percentile j. useMinCount = (T_low+1)/2 is the default score of a rare unit. These are the values find_repetitive_regions derives when given percentiles. With a discontiguous pattern the units are the pattern units and kmerSize is ignored.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `window_masker_thresholds` |
| **Method ID** | `GenomeAssemblyAnalyzer.ComputeWindowMaskerThresholds` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

NCBI WindowMasker thresholds T_low / T_extend / T_threshold / T_high from percentiles of the pooled unit-count distribution of the sequences (windowmasker -mk_counts; defaults -th 90,99,99.5,99.8; units counted on both strands, counts above 500 pooled): threshold j is the smallest count whose cumulative share of distinct units reaches percentile j. useMinCount = (T_low+1)/2 is the default score of a rare unit. These are the values find_repetitive_regions derives when given percentiles. With a discontiguous pattern the units are the pattern units and kmerSize is ignored. Sequences without any countable unit give all four thresholds 0, as windowmasker -mk_counts writes them.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.cs#L1654](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L1654)
- Algorithm: [Assembly Repeat Analysis](../../../algorithms/Assembly/Assembly_Repeat_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array<object> | Yes | Sequences (id, sequence). |
| `kmerSize` | integer | No | K-mer size (default 15; >= 1; ignored with a pattern). (default: 15) |
| `lowPercentile` | number | No | T_low percentile (0,100] (default 90). (default: 90.0) |
| `extendPercentile` | number | No | T_extend percentile (0,100] (default 99). (default: 99.0) |
| `thresholdPercentile` | number | No | T_threshold percentile (0,100] (default 99.5). (default: 99.5) |
| `highPercentile` | number | No | T_high percentile (0,100] (default 99.8). (default: 99.8) |
| `pattern` | string | No | Discontiguous unit mask, e.g. '1101' (default none = contiguous k-mers). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tLow` | integer | T_low. |
| `tExtend` | integer | T_extend. |
| `tThreshold` | integer | T_threshold. |
| `tHigh` | integer | T_high. |
| `useMinCount` | integer | Default score of a rare unit, (T_low + 1) / 2. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences cannot be null |
| 1002 | K-mer size must be positive |

## Examples

### Example 1: Percentiles 90/95/95/99.8, k = 4 (two sequences)

**Tool Call:**
```json
{
  "tool": "window_masker_thresholds",
  "arguments": {
    "sequences": [
      {
        "id": "s0",
        "sequence": "TCAAAACCGGCGATATAATCGGTANAACACCTCCTTCGCGCGCTRAATATGTATGGTACATAYCTGAAACCACATCTANAATGCTGT"
      },
      {
        "id": "s1",
        "sequence": "AGGCCCTACTAATCGTGNAGAGACAAGNGCACCATTGTCGAAAACAGGGGGATTTAGAAGTGCCCCGTGCCCCGTGCCCCGTGCCCCGTCCATGATTGAGCTGTCGGGTGTACTTTAAATTCC"
      }
    ],
    "kmerSize": 4,
    "lowPercentile": 90,
    "extendPercentile": 95,
    "thresholdPercentile": 95,
    "highPercentile": 99.8
  }
}
```

**Response:**
```json
{
  "tLow": 4,
  "tExtend": 4,
  "tThreshold": 4,
  "tHigh": 6,
  "useMinCount": 2
}
```

## References

- NCBI C++ Toolkit `win_mask_gen_counts.cpp` (`-mk_counts`, `-th 90,99,99.5,99.8`). Oracle: `tools/review/oracles/B10/repeat_windowmasker_pct_oracle.py`.
- [find_repetitive_regions](find_repetitive_regions.md)
