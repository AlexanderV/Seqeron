# merge_methylation_strands

Merge the two strands of symmetric methylation sites.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `merge_methylation_strands` |
| **Method ID** | `EpigeneticsAnalyzer.MergeStrands` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Pool the read counts of the two strands of every CpG (optionally CHG) site into one unit at the top-strand C (Schultz 2012; Bismark coverage2cytosine --merge_CpG; methylKit destrand). With maxStrandDiscordance, discordant pairs are not merged but returned separately.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.Bisulfite.cs#L205](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.Bisulfite.cs#L205)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sites` | object[] | Yes | Measured sites with reverseStrand set per strand |
| `mergeChg` | boolean | No | Also pair CHG sites (default false) |
| `maxStrandDiscordance` | number or null | No | Do not merge a pair whose strand levels differ by more than this fraction (Bismark --discordance / 100) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sites` | object[] | Merged units and unpaired sites |
| `discordantPairs` | object[] | Pairs held back by maxStrandDiscordance |

## Errors

| Code | Message |
|------|---------|
| 1001 | A site is invalid |
| 1001 | maxStrandDiscordance must lie in [0, 1] |

## Examples

### Example 1: One CpG dyad

**Request:**
```json
{"sites": [{"position": 10, "type": "CpG", "context": "CG", "methylationLevel": 0.75, "coverage": 4}, {"position": 11, "type": "CpG", "context": "CG", "methylationLevel": 0.25, "coverage": 4, "reverseStrand": true}]}
```

**Response:**
```json
{"sites": [{"position": 10, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 8, "reverseStrand": false}], "discordantPairs": []}
```

## Performance

- **Time Complexity:** O(n log n)

## See Also

- [methylation_from_bisulfite](methylation_from_bisulfite.md)
