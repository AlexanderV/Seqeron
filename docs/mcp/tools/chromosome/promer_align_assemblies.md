# promer_align_assemblies

MUMmer 4 promer alignment of assembly 2 (query) against assembly 1 (reference) in amino-acid space: both DNA inputs are translated in all six frames and masked (prepro), anchors come from the protein mummer match finder (-mumreference by default, -l 6 amino acids), clustered by mgaps (-l 20 -s 30 -f .11, fixed diagonal difference 5), then extended by postpro with a BLOSUM matrix (-x 1 BLOSUM45, 2 BLOSUM62, 3 BLOSUM80; gap open -10, extend -1; break length -b 60 amino acids). Returns the PROMER delta records and the delta file text. Coordinates are DNA, 1-based inclusive; start > end marks a reverse-strand frame of either sequence; delta values count amino acids (1 step = 3 nucleotides); referenceFrame/queryFrame are +1..+3 / -1..-3 as show-coords recovers them. Defaults of promer: -l 6, -c 20, -g 30, -d .11, -b 60, -x 2, -m 8, extension and optimisation on. maxMatch = --maxmatch, uniqueInBoth = --mum (they conflict).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `promer_align_assemblies` |
| **Method ID** | `GenomeAssemblyAnalyzer.PromerAlign` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MUMmer 4 promer alignment of assembly 2 (query) against assembly 1 (reference) in amino-acid space: both DNA inputs are translated in all six frames and masked (prepro), anchors come from the protein mummer match finder (-mumreference by default, -l 6 amino acids), clustered by mgaps (-l 20 -s 30 -f .11, fixed diagonal difference 5), then extended by postpro with a BLOSUM matrix (-x 1 BLOSUM45, 2 BLOSUM62, 3 BLOSUM80; gap open -10, extend -1; break length -b 60 amino acids). Returns the PROMER delta records and the delta file text. Coordinates are DNA, 1-based inclusive; start > end marks a reverse-strand frame of either sequence; delta values count amino acids (1 step = 3 nucleotides); referenceFrame/queryFrame are +1..+3 / -1..-3 as show-coords recovers them. Defaults of promer: -l 6, -c 20, -g 30, -d .11, -b 60, -x 2, -m 8, extension and optimisation on. maxMatch = --maxmatch, uniqueInBoth = --mum (they conflict).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L170](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L170)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.7

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly1` | array | Yes | Assembly 1 sequences (reference). |
| `assembly2` | array | Yes | Assembly 2 sequences (query). |
| `minMatch` | integer | No | Minimum length of a single match in amino acids (promer -l; default 6; at least 2). (default: 6) |
| `minCluster` | integer | No | Minimum cluster length in amino acids (promer -c; default 20). (default: 20) |
| `maxGap` | integer | No | Maximum gap between adjacent matches of a cluster in amino acids (promer -g; default 30). (default: 30) |
| `diagonalFactor` | number | No | Diagonal difference separation factor (promer -d; default 0.11). (default: 0.11) |
| `breakLength` | integer | No | Extension break length in amino acids (promer -b; 1..10000, default 60). (default: 60) |
| `matrix` | integer | No | Alignment matrix: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80 (promer -x; MUMmer's own BLOSUM80 table). (default: 2) |
| `maskLength` | integer | No | Maximum bookend masking length in amino acids (promer -m; default 8). (default: 8) |
| `uniqueInBoth` | boolean | No | Anchors unique in both the reference and the query frame (promer --mum) instead of the reference only (--mumreference, default). (default: false) |
| `maxMatch` | boolean | No | All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth. (default: false) |
| `extend` | boolean | No | Extend alignments off the clusters (false = promer --noextend). (default: true) |
| `optimize` | boolean | No | Optimise alignment ends (false = promer --nooptimize). (default: true) |
| `referencePath` | string | No | Reference path written on line 1 of the delta text (default reference.fa). (default: "reference.fa") |
| `queryPath` | string | No | Query path written on line 1 of the delta text (default query.fa). (default: "query.fa") |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta[], referenceFrame, queryFrame }`: DNA coordinates (start > end on a reverse frame), delta in amino acids. |
| `delta` | string | The PROMER `.delta` file text (`postpro` `flushAlignments`). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value, duplicate or empty record id, or an invalid option combination such as maxMatch with uniqueInBoth); the message names the parameter |

## References

- [GenomeAssemblyAnalyzer.PromerAlign](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L170)
- Sources: mummer4 `scripts/promer.pl`, `src/tigr/postpro.cc`, `src/tigr/mgaps_main.cc`, `include/mummer/sw_align.hh`, `include/mummer/sw_alignscore.hh`, `src/essaMEM/mummer.cpp`; oracle `tools/review/oracles/B10/promer_oracle.py` (160 cases).
- [nucmer_align_assemblies](nucmer_align_assemblies.md), [promer_prepro](promer_prepro.md)
