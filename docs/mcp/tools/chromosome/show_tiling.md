# show_tiling

MUMmer `show-tiling`: tiling path of the query contigs of a nucmer or promer delta file on the reference sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `show_tiling` |
| **Method ID** | `GenomeAssemblyAnalyzer.ShowTiling` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MUMmer show-tiling: predicts the tiling path of the query contigs of a delta file on the reference sequences. The alignments of a contig are clustered per reference and strand (longest consistent subset, -g maximum gap), the reference with the best clustered coverage and identity wins when it passes -v (minimum coverage: nucmer sum of the alignments, promer extent of the syntenic region), -V (coverage difference to the runner-up) and -i (identity), the whole contig is projected on the reference (start = S1 - (Q1 - 1); the tile may overhang the reference ends) and overlapping tiles are resolved into one path (-c circular reference allows tiles that span the origin). Output columns: start in ref, end in ref, gap to the next tile, contig length, coverage, identity, orientation, id; printAlignments (-a) lists the tiled alignment regions, xml (-x) the contig-link XML. Also returned: the TIGR contig list (-t), the unusable contigs' alignments (-u) and, when query sequences are given, the 60-column pseudo molecule (-p). Defaults (nucmer / promer): -g 1000 / -1, -i 90 / 55, -v 95 / 50, -V 10 / 30, -l 1. The implementation is a port of show-tiling.cc (v4.0.1 text) fitted to the MUMmer 3.23 binary on 9,620 real runs; -R places repeats with the glibc rand() seeded by randomSeed (the binary seeds with the time).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowTiling.cs#L394](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowTiling.cs#L394)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.9

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `deltaText` | string | Yes | Delta file text (NUCMER or PROMER): 'refPath queryPath', the data type, then '>ref query lenR lenQ' records. |
| `query` | array | No | Query contigs (id, DNA) for the pseudo molecule (-p); omitted = no pseudo molecule. |
| `printAlignments` | boolean | No | -a: print the alignment regions of the tiled contigs instead of the tiling path. (default: false) |
| `circular` | boolean | No | -c: the references are circular; tiled contigs may span the origin. (default: false) |
| `xml` | boolean | No | -x: print the XML contig-linking information (lower priority than printAlignments). (default: false) |
| `maxGap` | integer | No | -g: maximum gap between clustered alignments, -1 = infinity (nucmer default 1000, promer -1). |
| `minIdentity` | number | No | -i: minimum percent identity to tile, 0..100 (nucmer 90, promer 55). |
| `minContigLength` | integer | No | -l: minimum contig length to report (>= -1; default 1). (default: 1) |
| `minCoverage` | number | No | -v: minimum contig coverage to tile, 0..100 (nucmer 95, promer 50). |
| `minCoverageDifference` | number | No | -V: minimum coverage difference between clusters, 0..100 (nucmer 10, promer 30). |
| `randomSeed` | integer | No | -R: place repetitive contigs in a random copy location with the glibc rand() seeded by this value (implies -V 0); omitted = deterministic. |
| `xmlDate` | string | No | DATE of the -x output (ctime layout 'Mon Dec 21 15:43:06 2026'); default now. |
| `commandLine` | string | No | PARAMETERS of the -x output (the argv of the binary); default reconstructed from the options. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The stdout of show-tiling: the tiling path (`>ref N bases`, then start, end, gap, length, coverage, identity, orientation, id per contig), the `-a` alignment lines or the `-x` XML. |
| `tiles` | array | The placed contigs in output order (reference, reference length, query, start, end, gap, length, coverage, identity, orientation). |
| `contigList` | string | The `-t` file: `##REF N LEN bases, 00000000 checksum.` and `#ID(offset) [] LEN bases, 00000000 checksum. {1 LEN} <START END>` lines. |
| `unusable` | string | The `-u` file: the alignment lines of the contigs that were not tiled (identity below `-i`, coverage below `-v`, ambiguous repeats). |
| `pseudoMolecule` | string or null | The `-p` file: `>pseudo_used_REF` and the 60-column pseudo molecule; null when no query sequences were given. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (empty or malformed delta text, a percentage outside [0, 100], a size below -1, malformed xmlDate, a tiled contig missing from the query sequences) |

## Example

A delta of four contigs of a 1930-bp reference (real `nucmer` 3.23 output); `qchim` has two alignments (a chimeric contig) and is placed by its larger one:

```
>r0 1930 bases
1	865	-340	865	100.00	98.84	+	q0
526	1025	101	500	100.00	100.00	+	qchim
1127	1460	-90	334	100.00	98.51	+	q2
1371	1930	0	560	100.00	100.00	+	q3
```

Identical to the output of the MUMmer 3.23 `show-tiling` on the same delta (the frozen real runs are replayed by `GenomeAssemblyAnalyzer_PromerToolsReal_R19c_Tests`: 9620 + 15540 runs).

## References

- [GenomeAssemblyAnalyzer.ShowTiling](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ShowTiling.cs#L394)
- Sources: mummer4 v4.0.1 `src/tigr/show-tiling.cc`, `src/tigr/delta.cc` (text only, nothing built or run); behaviour verified against the apt MUMmer 3.23 `show-tiling`; oracles `tools/review/oracles/B10/mummer_r19c_real_oracle.py`, `mummer_r20b_random_oracle.py`.
