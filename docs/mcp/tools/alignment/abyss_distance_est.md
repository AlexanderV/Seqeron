# abyss_distance_est

ABySS 2.3.7 DistanceEst: estimates the distance (gap) between contigs from fixmate'd paired-end alignments and the library fragment-size histogram (abyss-fixmate -h). The histogram is cleaned as DistanceEst does (negated for reverse-forward libraries, negative sizes / noise / outliers / outer 0.01% removed) and turned into a probability mass function; per seed contig (length >= seedLength) and neighbour the provisional fragments are de-duplicated and the distance is the maximum-likelihood theta (empirical PMF, triangle-with-flat-top window of the contig lengths, Hann-smoothed log-likelihood; method 'mle', default) or the population-minus-sample mean / median. Pairs = samples that fit the distribution; standard deviation = sigma/sqrt(pairs). Output reproduces the .dist lines byte for byte. Verified against the real binary (R16-WP7). Not GapEst/BESST: see estimate_gap_size for that model.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_distance_est` |
| **Method ID** | `SequenceAssembler.EstimateAbyssDistances` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ABySS 2.3.7 DistanceEst: estimates the distance (gap) between contigs from fixmate'd paired-end alignments and the library fragment-size histogram (abyss-fixmate -h). The histogram is cleaned as DistanceEst does (negated for reverse-forward libraries, negative sizes / noise / outliers / outer 0.01% removed) and turned into a probability mass function; per seed contig (length >= seedLength) and neighbour the provisional fragments are de-duplicated and the distance is the maximum-likelihood theta (empirical PMF, triangle-with-flat-top window of the contig lengths, Hann-smoothed log-likelihood; method 'mle', default) or the population-minus-sample mean / median. Pairs = samples that fit the distribution; standard deviation = sigma/sqrt(pairs). Output reproduces the .dist lines byte for byte. Verified against the real binary (R16-WP7). Not GapEst/BESST: see estimate_gap_size for that model.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssDistanceEst.cs#L92](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssDistanceEst.cs#L92)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigLengths` | array<integer> | Yes | Contig lengths in the order of the contig indices of the alignments. |
| `histogram` | array<object> | Yes | Fragment-size histogram bins {size, count} (abyss-fixmate -h output). |
| `alignments` | array<object> | Yes | Fixmate'd alignments {contig, position (0-based), flag, mapQ, cigar, mateContig, insertSize (TLEN)}. |
| `kmer` | integer | Yes | k-mer size (-k); default minimum distance is -(k-1). |
| `seedLength` | integer | Yes | Minimum seed contig length (-s). |
| `minPairs` | integer | Yes | Minimum number of pairs (-n). |
| `minMapQuality` | integer | No | Ignore alignments below this mapping quality (-q, default 10). (default: 10) |
| `minAlign` | integer | No | Minimal alignment size (-l, default 1). (default: 1) |
| `method` | string | No | Estimator: 'mle' (default), 'median' or 'mean'. |
| `orientation` | string | No | Orientation: 'auto' (default, from the histogram sign), 'fr' or 'rf'. |
| `minDistance` | integer | No | Minimum distance between contigs (--mind); default -(k-1). |
| `maxDistance` | integer | No | Maximum distance between contigs (--maxd); default the largest cleaned fragment size. |
| `contigNames` | array<string> | No | Contig names for the text output (default: indices). |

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
