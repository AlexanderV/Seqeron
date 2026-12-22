# abyss_distance_est

ABySS 2.3.7 DistanceEst: distances (gaps) between contigs from fixmate'd paired-end alignments and the library fragment-size histogram, byte-for-byte equal to the real binary (`--mle` default, `--median`, `--mean`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_distance_est` |
| **Method ID** | `SequenceAssembler.EstimateAbyssDistances` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ABySS 2.3.7 DistanceEst: distances (gaps) between contigs from fixmate'd paired-end alignments and the library fragment-size histogram, byte-for-byte equal to the real binary (`--mle` default, `--median`, `--mean`).

The histogram (`abyss-fixmate -h`) is negated for a reverse-forward library (orientation detected from the sign, or forced with `orientation`), then negative sizes, noise (`h[x-1] = h[x+1] = 0`), outliers (outside Q1 - 20 IQR ... Q3 + 20 IQR) and the outer 0.01% are removed and turned into a probability mass function (count / n; floor 1 / n for absent sizes).

Alignments are kept when paired, both ends mapped, on different contigs, with `mapQ >= minMapQuality`. For every seed contig (length >= `seedLength`) and neighbour the provisional fragments (query starts extrapolated to the contig ends, contigs taken as adjacent; duplicates removed) give a distance by maximum likelihood (empirical PMF, window function of the two contig lengths, integer theta search, Hann-smoothed log-likelihood; `minAlign` l shortens the contigs by l - 1 and forward-reverse fragments by 2 (l - 1)) or by the difference of the population and sample mean / median. `pairs` is the number of samples that fit the distribution (at least `minPairs`), `stdDev` = sigma / sqrt(pairs).

This is the ABySS estimator, not the GapEst / BESST model of `estimate_gap_size`. The output `dist` text is the `.dist` file: `contig neighbour+/-,distance,pairs,sd ... ; ...` (forward-strand estimates, then after the semicolon the reverse-strand ones; a neighbour sign is relative to the seed strand). Verified against apt abyss 2.3.7 on 11 bwa / bowtie2 mapped libraries x 8 option sets (R16-WP7).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssDistanceEst.cs#L92](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssDistanceEst.cs#L92)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigLengths` | array<integer> | Yes | Contig lengths in the order of the contig indices used by the alignments. |
| `histogram` | array<object> | Yes | Fragment-size histogram bins `{size, count}` (abyss-fixmate -h output). |
| `alignments` | array<object> | Yes | Fixmate'd alignments `{contig, position (0-based), flag, mapQ, cigar, mateContig, insertSize}`; `insertSize` is the SAM TLEN abyss-fixmate writes (extrapolated mate query start minus this query start). |
| `kmer` | integer | Yes | k-mer size (-k); the default minimum distance is -(k-1). |
| `seedLength` | integer | Yes | Minimum seed contig length (-s). |
| `minPairs` | integer | Yes | Minimum number of pairs (-n). |
| `minMapQuality` | integer | No | Ignore alignments below this mapping quality (-q, default 10). |
| `minAlign` | integer | No | Minimal alignment size (-l, default 1). |
| `method` | string | No | `mle` (default), `median` or `mean`. |
| `orientation` | string | No | `auto` (default; from the histogram sign), `fr` or `rf` (forcing the opposite of the library leaves no estimates, as in the original). |
| `minDistance` | integer | No | Minimum distance between contigs (--mind); default -(k-1). |
| `maxDistance` | integer | No | Maximum distance (--maxd); default the largest cleaned fragment size. |
| `contigNames` | array<string> | No | Names for the `dist` text (default: indices). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `records` | array<object> | One entry per seed contig with a qualifying alignment: `contig`, `forwardStrand[]` and `reverseStrand[]` of `{contig, reverse, distance, pairs, stdDev}`. |
| `dist` | string | The `.dist` text exactly as `DistanceEst --dist` writes it. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: contigLengths / histogram / alignments null, empty histogram, unknown method or orientation, minDistance >= maxDistance, an alignment referencing a contig outside contigLengths |
| — | ArgumentOutOfRangeException: kmer, seedLength, minPairs or minAlign < 1 |

## Examples

### Example 1

**Tool Call:**
```json
{
  "tool": "abyss_distance_est",
  "arguments": {
    "contigLengths": [
      1000,
      1000
    ],
    "histogram": [
      {
        "size": 290,
        "count": 1
      },
      {
        "size": 291,
        "count": 2
      },
      {
        "size": 292,
        "count": 3
      },
      {
        "size": 293,
        "count": 5
      },
      {
        "size": 294,
        "count": 8
      },
      {
        "size": 295,
        "count": 12
      },
      {
        "size": 296,
        "count": 16
      },
      {
        "size": 297,
        "count": 20
      },
      {
        "size": 298,
        "count": 25
      },
      {
        "size": 299,
        "count": 28
      },
      {
        "size": 300,
        "count": 30
      },
      {
        "size": 301,
        "count": 28
      },
      {
        "size": 302,
        "count": 25
      },
      {
        "size": 303,
        "count": 20
      },
      {
        "size": 304,
        "count": 16
      },
      {
        "size": 305,
        "count": 12
      },
      {
        "size": 306,
        "count": 8
      },
      {
        "size": 307,
        "count": 5
      },
      {
        "size": 308,
        "count": 3
      },
      {
        "size": 309,
        "count": 2
      },
      {
        "size": 310,
        "count": 1
      }
    ],
    "alignments": [
      {
        "contig": 0,
        "position": 900,
        "flag": 97,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 1,
        "insertSize": -730
      },
      {
        "contig": 1,
        "position": 70,
        "flag": 145,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 0,
        "insertSize": 730
      },
      {
        "contig": 0,
        "position": 910,
        "flag": 97,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 1,
        "insertSize": -734
      },
      {
        "contig": 1,
        "position": 76,
        "flag": 145,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 0,
        "insertSize": 734
      },
      {
        "contig": 0,
        "position": 880,
        "flag": 97,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 1,
        "insertSize": -740
      },
      {
        "contig": 1,
        "position": 40,
        "flag": 145,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 0,
        "insertSize": 740
      },
      {
        "contig": 0,
        "position": 930,
        "flag": 97,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 1,
        "insertSize": -738
      },
      {
        "contig": 1,
        "position": 92,
        "flag": 145,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 0,
        "insertSize": 738
      },
      {
        "contig": 0,
        "position": 890,
        "flag": 97,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 1,
        "insertSize": -727
      },
      {
        "contig": 1,
        "position": 63,
        "flag": 145,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 0,
        "insertSize": 727
      },
      {
        "contig": 0,
        "position": 870,
        "flag": 97,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 1,
        "insertSize": -738
      },
      {
        "contig": 1,
        "position": 32,
        "flag": 145,
        "mapQ": 60,
        "cigar": "100M",
        "mateContig": 0,
        "insertSize": 738
      }
    ],
    "kmer": 21,
    "seedLength": 100,
    "minPairs": 3
  }
}
```

**Response:**
```json
{
  "records": [
    {
      "contig": 0,
      "forwardStrand": [
        {
          "contig": 1,
          "reverse": false,
          "distance": 35,
          "pairs": 6,
          "stdDev": 1.5
        }
      ],
      "reverseStrand": []
    },
    {
      "contig": 1,
      "forwardStrand": [],
      "reverseStrand": [
        {
          "contig": 0,
          "reverse": false,
          "distance": 35,
          "pairs": 6,
          "stdDev": 1.5
        }
      ]
    }
  ],
  "dist": "0 1+,35,6,1.5 ;\n1 ; 0+,35,6,1.5\n"
}
```
