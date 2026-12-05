# bowtie_mapq2

Bowtie 2 mapping quality of an unpaired end-to-end alignment (BowtieMapq2, unique.h, the default --mapq-v 2) from its best score and the best score of any other alignment of the read, with the default minimum valid score L,-0.6,-0.6 (BowtieMinScore = (long)(-0.6 + -0.6 L), e.g. -30 for L = 50). Without a second-best alignment MAPQ is 42/40/24/23/8/3/0 by how close the best score is to perfect (0); with one, the gap between the two scores selects the row (an equal-best tie gives 1 or 0). This is the MAPQ calculate_coverage's minMapq filter uses.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bowtie_mapq2` |
| **Method ID** | `SequenceAssembler.BowtieMapq2` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bowtie 2 mapping quality of an unpaired end-to-end alignment (BowtieMapq2, unique.h, the default --mapq-v 2) from its best score and the best score of any other alignment of the read, with the default minimum valid score L,-0.6,-0.6 (BowtieMinScore = (long)(-0.6 + -0.6 L), e.g. -30 for L = 50). Without a second-best alignment MAPQ is 42/40/24/23/8/3/0 by how close the best score is to perfect (0); with one, the gap between the two scores selects the row (an equal-best tie gives 1 or 0). This is the MAPQ calculate_coverage's minMapq filter uses.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3299](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3299)
- Algorithm: [Coverage Calculation](../../../algorithms/Assembly/Coverage_Calculation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `bestScore` | integer | Yes | Score of the reported (best) alignment (<= 0 in end-to-end mode). |
| `secondBestScore` | integer | Yes | Score of the best other alignment of the read; omit when none was found. |
| `readLength` | integer | Yes | Read length (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mapq` | integer | Bowtie 2 mapping quality, 0..42. |
| `minScore` | integer | Minimum valid end-to-end score L,-0.6,-0.6 of the read length (BowtieMinScore). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Read length cannot be negative |

## Examples

### Example 1: Perfect unique 50-mer

**Tool Call:**
```json
{
  "tool": "bowtie_mapq2",
  "arguments": {
    "bestScore": 0,
    "readLength": 50
  }
}
```

**Response:**
```json
{
  "mapq": 42,
  "minScore": -30
}
```

### Example 2: Equal best and second best

**Tool Call:**
```json
{
  "tool": "bowtie_mapq2",
  "arguments": {
    "bestScore": -6,
    "secondBestScore": -6,
    "readLength": 50
  }
}
```

**Response:**
```json
{
  "mapq": 1,
  "minScore": -30
}
```

## References

- Bowtie 2 `unique.h` BowtieMapq2 (`--mapq-v 2`), `simple_func.h`/`scoring.h` (`--score-min L,-0.6,-0.6`). Oracle: verbatim C++ harness `tools/review/oracles/B10/bowtie2_mapq_ref.cpp`.
- [calculate_coverage](calculate_coverage.md)
