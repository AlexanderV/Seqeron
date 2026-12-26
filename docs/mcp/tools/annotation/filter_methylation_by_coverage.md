# filter_methylation_by_coverage

Filter methylation sites by coverage.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `filter_methylation_by_coverage` |
| **Method ID** | `EpigeneticsAnalyzer.FilterByCoverage` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit filterByCoverage (Akalin 2012) for one sample: keeps sites with coverage >= loCount and < hiCount; loPerc / hiPerc (0..100, R quantile type 7 of the sample's coverage) override the count cut-offs. Use hiPerc (e.g. 99.9) to remove PCR-duplicate artefacts and loCount (e.g. 10) for better statistics. Sites of coverage 0 are dropped when any cut-off is given.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.DmrCoverage.cs#L37](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.DmrCoverage.cs#L37)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sites` | object[] | Yes | The sample's methylation sites |
| `loCount` | number | No | Lower coverage cut-off, inclusive (lo.count) |
| `loPerc` | number | No | Lower coverage percentile 0..100 (lo.perc; overrides loCount) |
| `hiCount` | number | No | Upper coverage cut-off, exclusive (hi.count) |
| `hiPerc` | number | No | Upper coverage percentile 0..100 (hi.perc; overrides hiCount) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sites` | object[] | Sites kept, in input order |

## Errors

| Code | Message |
|------|---------|
| 1001 | percentile outside [0, 100], non-finite cut-off, site level outside [0,1] or negative coverage |

## Examples

### Example 1: Keep coverage 3 to 49

**Request:**
```json
{"sites": [{"position": 1, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 2, "reverseStrand": false}, {"position": 2, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 4, "reverseStrand": false}, {"position": 3, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 100, "reverseStrand": false}], "loCount": 3, "hiCount": 50}
```

**Response:**
```json
{"sites": [{"position": 2, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 4, "reverseStrand": false}]}
```

## Performance

- **Time Complexity:** O(n log n)

## See Also

- [normalize_methylation_coverage](normalize_methylation_coverage.md)
- [find_dmrs](find_dmrs.md)
