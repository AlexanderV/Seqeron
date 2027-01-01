# parse_busco_score_cutoffs

Parses the text of a BUSCO scores_cutoff file (one 'busco_id score' pair per line, blank lines skipped; a later line for the same id wins). Input of assess_profile_completeness (which takes the same text).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `parse_busco_score_cutoffs` |
| **Method ID** | `GenomeAssemblyAnalyzer.ParseBuscoScoreCutoffs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses the text of a BUSCO scores_cutoff file (one 'busco_id score' pair per line, blank lines skipped; a later line for the same id wins). Input of assess_profile_completeness (which takes the same text).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L107](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L107)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `text` | string | Yes | File content. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | {id, score} per BUSCO. |

## Errors

| Code | Message |
|------|---------|
| 4001 | text is null |
| 4002 | a line has fewer than 2 columns or a non-numeric score |

## Examples

### Example 1: Two entries, later line wins

**Tool Call:**
```json
{"tool": "parse_busco_score_cutoffs", "arguments": {"text": "10001at2\t45.5\n\n10002at2 120\n10001at2 50\n"}}
```

**Response:**
```json
{"items": [{"id": "10001at2", "score": 50}, {"id": "10002at2", "score": 120}]}
```

## References

- BUSCO scores_cutoff file format (odb10).
- [assess_profile_completeness](assess_profile_completeness.md)
