# kmer_multiplicity_histogram

Musket's k-mer multiplicity histogram (main.cpp stage 4, excludeunique): element m (2 <= m < length) = number of distinct (canonical) k-mers occurring exactly m times (m >= 511 pooled into the last bin of a 512-bin table); singletons are not tabulated (elements 0 and 1 are 0) and the top multiplicity bin is dropped as in Musket; the length is min(maximum multiplicity, 512), 1 when no k-mer repeats. Non-ACGT symbols are read as A. The input of estimate_kmer_cutoff and the basis of the default cut-off of error_correct_reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `kmer_multiplicity_histogram` |
| **Method ID** | `SequenceAssembler.BuildKmerMultiplicityHistogram` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Musket's k-mer multiplicity histogram (main.cpp stage 4, excludeunique): element m (2 <= m < length) = number of distinct (canonical) k-mers occurring exactly m times (m >= 511 pooled into the last bin of a 512-bin table); singletons are not tabulated (elements 0 and 1 are 0) and the top multiplicity bin is dropped as in Musket; the length is min(maximum multiplicity, 512), 1 when no k-mer repeats. Non-ACGT symbols are read as A. The input of estimate_kmer_cutoff and the basis of the default cut-off of error_correct_reads.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4052](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4052)
- Algorithm: [Error Correction](../../../algorithms/Assembly/Error_Correction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads. |
| `kmerSize` | integer | No | k-mer length k (>= 1; default 21, Musket). (default: 21) |
| `canonical` | boolean | No | Count each k-mer with its reverse complement (Musket; default true); false = forward strand only. (default: true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `histogram` | array<integer> | Element m = number of distinct (canonical) k-mers occurring exactly m times; elements 0 and 1 are 0 (singletons not tabulated). |

## Errors

| Code | Message |
|------|---------|
| 4001 | reads is null |
| 4002 | kmerSize < 1 |

## Examples

### Example 1: Two read families, k = 4

**Tool Call:**
```json
{
  "tool": "kmer_multiplicity_histogram",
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
  "histogram": [
    0,
    0,
    3,
    0,
    2,
    0,
    0,
    0,
    2,
    0,
    0,
    0
  ]
}
```

## References

- Musket 1.1 `main.cpp` (stage 4, `excludeunique`); Liu, Schmidt & Maskell (2013) Bioinformatics 29:308. Oracle: `tools/review/oracles/B10/musket_cutoff_oracle.py`.
- [estimate_kmer_cutoff](estimate_kmer_cutoff.md)
- [error_correct_reads](error_correct_reads.md)
