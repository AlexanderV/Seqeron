# estimate_kmer_cutoff

Musket's default trusted k-mer cut-off (-minmulti -1): the multiplicity at the valley of the k-mer multiplicity histogram, always >= 3 (a histogram shorter than 3 yields 3). Give either the reads (histogram built as kmer_multiplicity_histogram with kmerSize / canonical) or a precomputed kmerHistogram, not both. This is the value error_correct_reads uses when minKmerFrequency is omitted.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_kmer_cutoff` |
| **Method ID** | `SequenceAssembler.EstimateKmerCutoff` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Musket's default trusted k-mer cut-off (-minmulti -1): the multiplicity at the valley of the k-mer multiplicity histogram, always >= 3 (a histogram shorter than 3 yields 3). Give either the reads (histogram built as kmer_multiplicity_histogram with kmerSize / canonical) or a precomputed kmerHistogram, not both. This is the value error_correct_reads uses when minKmerFrequency is omitted.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4007](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4007)
- Algorithm: [Error Correction](../../../algorithms/Assembly/Error_Correction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | No | Input reads (exclusive with kmerHistogram). |
| `kmerSize` | integer | No | k-mer length k with reads (>= 1; default 21). (default: 21) |
| `canonical` | boolean | No | Count each k-mer with its reverse complement with reads (default true). (default: true) |
| `kmerHistogram` | array<integer> | No | Precomputed multiplicity histogram (element m = number of k-mers occurring m times; exclusive with reads). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `cutoff` | integer | Trusted k-mer cut-off (>= 3). |

## Errors

| Code | Message |
|------|---------|
| 4001 | give exactly one of reads and kmerHistogram |
| 4002 | kmerSize < 1 |

## Examples

### Example 1: From reads (valley of the histogram above)

**Tool Call:**
```json
{
  "tool": "estimate_kmer_cutoff",
  "arguments": {
    "reads": [
      "ACGTACGTAC",
      "ACGTACGTAC",
      "ACGTACGTAC",
      "ACGTACGTAC",
      "TTTTTGGGGG",
      "TTTTTGGGGG"
    ],
    "kmerSize": 4
  }
}
```

**Response:**
```json
{
  "cutoff": 4
}
```

### Example 2: From a histogram

**Tool Call:**
```json
{
  "tool": "estimate_kmer_cutoff",
  "arguments": {
    "kmerHistogram": [
      0,
      0,
      5,
      4,
      3,
      2,
      6,
      1
    ]
  }
}
```

**Response:**
```json
{
  "cutoff": 6
}
```

## References

- Musket 1.1 `findWatershed` (default `-minmulti -1`). Oracle: `tools/review/oracles/B10/musket_cutoff_oracle.py`.
- [kmer_multiplicity_histogram](kmer_multiplicity_histogram.md)
- [error_correct_reads](error_correct_reads.md)
