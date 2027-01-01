# count_qmers

Quality-weighted q-mer counts of Quake (Kelley, Schatz & Salzberg 2010; github.com/davek44/Quake count-qmers.cpp CountMers): every k-mer occurrence adds the product over its k bases of max(0.25, 1 - 10^(-Q/10)) (a perfect-quality occurrence counts 1); occurrences containing a non-ACGT base or with weight <= 1e-4 are skipped; a k-mer and its reverse complement share the lexicographically smaller key; counts are rounded to six decimals (Quake %f output). Returns the canonical k-mers ordered by k-mer. integerCounts = Quake --int (count-kmers.cpp): every occurrence counts 1 and the qualities are ignored.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `count_qmers` |
| **Method ID** | `SequenceAssembler.CountQmers` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L137](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L137)
- Algorithm: [Error_Correction.md](../../../algorithms/Assembly/Error_Correction.md) section 5.3 (Quake q-mer counts)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads (ACGTN, any case). |
| `qualities` | array | Yes | FASTQ quality strings, one per read, same length as the read. |
| `kmerSize` | integer | Yes | q-mer length (>= 1). |
| `phredOffset` | integer | No | ASCII offset of the qualities: 33 or 64; any value in [33, 126]. (default: 33) |
| `integerCounts` | boolean | No | Quake `--int` (`count-kmers.cpp`): every occurrence counts 1, the qualities are ignored. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array<object> | Canonical k-mers `kmer` with weighted `count`, ordered by k-mer (ordinal). |
| `distinct` | integer | Number of distinct canonical q-mers. |

## Errors

| Code | Message |
|------|---------|
| 1004 | k-mer size must be at least 1 |
| 1014 | reads/qualities length mismatch, invalid base or quality character |

## Examples

### Example 1

**Tool Call:**
```json
{"tool": "count_qmers", "arguments": {"reads": ["ACGT"], "qualities": ["IIII"], "kmerSize": 2}}
```

**Response:**
```json
{"items": [{"kmer": "AC", "count": 1.9996}, {"kmer": "CG", "count": 0.9998}], "distinct": 2}
```

`AC` (from AC and GT, which is its reverse complement) counts 2 x 0.9999^2 = 1.9996 and `CG` 0.9998 (Q40 = 'I').

