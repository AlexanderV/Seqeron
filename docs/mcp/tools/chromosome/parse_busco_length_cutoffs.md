# parse_busco_length_cutoffs

Parses the text of a BUSCO odb10 lengths_cutoff file ('busco_id ? sd length' per line): column 3 is the standard deviation (0 becomes 1, BUSCO _load_length) and column 4 the mean length. Input of assess_profile_completeness (which takes the same text).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `parse_busco_length_cutoffs` |
| **Method ID** | `GenomeAssemblyAnalyzer.ParseBuscoLengthCutoffs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses the text of a BUSCO odb10 lengths_cutoff file ('busco_id ? sd length' per line): column 3 is the standard deviation (0 becomes 1, BUSCO _load_length) and column 4 the mean length. Input of assess_profile_completeness (which takes the same text).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L125](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L125)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `text` | string | Yes | File content. |
| `datasetVersion` | string | No | 'odb10' (default: columns id ? sd length) or 'odb12.2' (columns id median scaled_MAD; meanLength = median, sigma = scaled MAD, no 0 -> 1 replacement). (default: odb10) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | {id, meanLength, sigma} per BUSCO. |

## Errors

| Code | Message |
|------|---------|
| 4001 | text is null |
| 4002 | a line has fewer than 4 columns or a non-numeric value |

## Examples

### Example 1: Zero sigma becomes 1

**Tool Call:**
```json
{
  "tool": "parse_busco_length_cutoffs",
  "arguments": {"text": "10001at2\t0\t12.5\t312.0\n10002at2\t0\t0\t450\n"}
}
```

**Response:**
```json
{
  "items": [{"id": "10001at2", "meanLength": 312, "sigma": 12.5}, {"id": "10002at2", "meanLength": 450, "sigma": 1}]
}
```

## References

- BUSCO odb10 lengths_cutoff file format; BUSCO _load_length (sd 0 becomes 1).
- [assess_profile_completeness](assess_profile_completeness.md)
