# abyss_contiguity_stats

ABySS 2.3.7 abyss-fac assembly contiguity statistics: n, n:minLength, L50, min, N75, N50, N25, E-size, max, sum (and LG50 / NG50 with a genome size). Differs from assembly_stats (QUAST): lengths count only ACGT (either case) unless countAmbiguous, sequences shorter than minLength (default 500) are ignored, N50 is the smallest length whose ascending cumulative length reaches ceil(50 % of the sum) in single precision (so {10,5,5} gives N50 5, QUAST 10), L50 counts the sequences with length >= N50, FASTA comments of the form 1:Y:... (Illumina filtered) are dropped. Verified against the real binary (R16-WP7).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_contiguity_stats` |
| **Method ID** | `SequenceAssembler.CalculateAbyssContiguity` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ABySS 2.3.7 abyss-fac assembly contiguity statistics: n, n:minLength, L50, min, N75, N50, N25, E-size, max, sum (and LG50 / NG50 with a genome size). Differs from assembly_stats (QUAST): lengths count only ACGT (either case) unless countAmbiguous, sequences shorter than minLength (default 500) are ignored, N50 is the smallest length whose ascending cumulative length reaches ceil(50 % of the sum) in single precision (so {10,5,5} gives N50 5, QUAST 10), L50 counts the sequences with length >= N50, FASTA comments of the form 1:Y:... (Illumina filtered) are dropped. Verified against the real binary (R16-WP7).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFac.cs#L44](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFac.cs#L44)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array<string> | Yes | Sequences (FASTA records without headers). |
| `minLength` | integer | No | Ignore sequences shorter than this (-s, default 500). (default: 500) |
| `genomeSize` | integer | No | Expected genome size for NG50 / LG50 (-G, 0 = disabled). (default: 0) |
| `countAmbiguous` | boolean | No | Count every residue, not only ACGT (--count-ambig). (default: false) |
| `trimMasked` | boolean | No | Trim lower-case (masked) residues from both ends first (--trim-masked). (default: false) |
| `comments` | array<string> | No | FASTA header comments parallel to sequences (optional), used by the chastity filter. |
| `chastity` | boolean | No | Discard records whose comment is N:Y:... (--chastity, default true). (default: true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `count` | integer | n: sequences read. |
| `countAtLeastMin` | integer | n:minLength. |
| `l50` | integer | Sequences with length >= N50. |
| `min` | integer | Shortest counted sequence. |
| `n75` | integer | N75. |
| `n50` | integer | N50 (ascending rule). |
| `n25` | integer | N25. |
| `eSize` | integer | E-size. |
| `max` | integer | Longest sequence. |
| `sum` | integer | Total length. |
| `lG50` | integer | LG50 (genome size given). |
| `nG50` | integer | NG50 (genome size given). |
| `text` | string | The abyss-fac table (header and row). |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: sequences null, comments not parallel to sequences |
| — | ArgumentOutOfRangeException: minLength or genomeSize negative |

## Examples

### Example 1

**Tool Call:**
```json
{
  "tool": "abyss_contiguity_stats",
  "arguments": {
    "sequences": [
      "AAAAAAAAAA",
      "CCCCC",
      "GGGGG"
    ],
    "minLength": 1
  }
}
```

**Response:**
```json
{
  "count": 3,
  "countAtLeastMin": 3,
  "l50": 3,
  "min": 5,
  "n75": 5,
  "n50": 5,
  "n25": 10,
  "eSize": 7,
  "max": 10,
  "sum": 20,
  "text": "n\tn:1\tL50\tmin\tN75\tN50\tN25\tE-size\tmax\tsum\tname\n3\t3\t3\t5\t5\t5\t10\t7\t10\t20\t-\n"
}
```
