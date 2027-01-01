# find_marker_hits

Lists the local alignments of one nucleotide marker gene to an assembly, on both strands (the hit table behind assess_completeness): every exact seed word of length min(seedWordSize, marker length) shared by the marker (or its reverse complement) and a sequence gives a diagonal; diagonal clusters are aligned with an affine-gap local alignment (BLAST blastn scoring +2/-3, gap 5 + 2k). Each hit has 0-based inclusive sequence and marker coordinates, identity, aligned fraction of the marker, BLAST bit score and Karlin-Altschul E-value (search space = marker length x total assembly length); maxEValue discards larger E-values. Reverse-strand hits keep forward-strand sequence coordinates.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_marker_hits` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindMarkerHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Lists the local alignments of one nucleotide marker gene to an assembly, on both strands (the hit table behind assess_completeness): every exact seed word of length min(seedWordSize, marker length) shared by the marker (or its reverse complement) and a sequence gives a diagonal; diagonal clusters are aligned with an affine-gap local alignment (BLAST blastn scoring +2/-3, gap 5 + 2k). Each hit has 0-based inclusive sequence and marker coordinates, identity, aligned fraction of the marker, BLAST bit score and Karlin-Altschul E-value (search space = marker length x total assembly length); maxEValue discards larger E-values. Reverse-strand hits keep forward-strand sequence coordinates.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.cs#L1065](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L1065)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `markerSequence` | string | Yes | Marker nucleotide sequence (non-empty). |
| `assembly` | array<object> | Yes | Assembled sequences (id, sequence). |
| `seedWordSize` | integer | No | Exact seed word length (default 28 = BLAST+ megablast; 11 = blastn task); at least 4. |
| `maxEValue` | number | No | Optional Karlin-Altschul E-value cut-off (> 0): hits with a larger E-value are dropped. Omit for no filter. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array<object> | Hits `{sequenceId, strand, start, end, markerStart, markerEnd, identity, coverage, bitScore, eValue}` ordered by strand (+ first), input sequence order, then start; coordinates 0-based inclusive. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Marker sequence cannot be null |
| 1002 | Assembly cannot be null |
| 1003 | Seed word size must be at least 4 |
| 1004 | E-value cut-off must be positive |

## Examples

### Example 1: Marker embedded at [3, 76] of a lower-case assembly

**Tool Call:**
```json
{
  "tool": "find_marker_hits",
  "arguments": {
    "markerSequence": "TGCCTGGTACATCCGCGAAATGCAGTCAAACCAGGCACTAGTCAATATTCAACATTTGAATGCCAAACTATACC",
    "assembly": [
      {
        "id": "scaf1",
        "sequence": "ccctgcctggtacatccgcgaaatgcagtcaaaccaggcactagtcaatattcaacatttgaatgccaaactataccggg"
      }
    ]
  }
}
```

**Response:**
```json
{
  "items": [
    {
      "sequenceId": "scaf1",
      "strand": "+",
      "start": 3,
      "end": 76,
      "markerStart": 0,
      "markerEnd": 73,
      "identity": 1,
      "coverage": 1,
      "bitScore": 134.73559546738576,
      "eValue": 1.3487825652134029e-37,
      "linkedHsps": 1
    }
  ]
}
```

## References

- compleasm v0.2.6 (Huang & Li 2023); NCBI BLAST+ blastn scoring and Karlin-Altschul statistics. Oracle: `tools/review/oracles/B10/blastn_evalue_oracle.py`, `completeness_oracle.py`.
- [assess_completeness](assess_completeness.md)
