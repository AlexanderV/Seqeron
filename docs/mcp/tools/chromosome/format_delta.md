# format_delta

Writes nucmer alignment records (as returned by nucmer_align_assemblies / delta_filter_alignments) as a MUMmer delta file: line 1 'referencePath queryPath', line 2 'NUCMER', then per reference/query sequence pair a '>reference query referenceLength queryLength' header followed, per alignment, by 'sR eR sQ eQ errors similarityErrors nonAlphas' and the delta values (indel positions, one per line) closed by 0. Coordinates are 1-based inclusive; queryStart > queryEnd = reverse strand. The file layout of MUMmer 4 nucmer/delta-filter output (show-coords, show-snps and dnadiff read it).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `format_delta` |
| **Method ID** | `GenomeAssemblyAnalyzer.FormatDelta` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Writes nucmer alignment records (as returned by nucmer_align_assemblies / delta_filter_alignments) as a MUMmer delta file: line 1 'referencePath queryPath', line 2 'NUCMER', then per reference/query sequence pair a '>reference query referenceLength queryLength' header followed, per alignment, by 'sR eR sQ eQ errors similarityErrors nonAlphas' and the delta values (indel positions, one per line) closed by 0. Coordinates are 1-based inclusive; queryStart > queryEnd = reverse strand. The file layout of MUMmer 4 nucmer/delta-filter output (show-coords, show-snps and dnadiff read it).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Dnadiff.cs#L271](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Dnadiff.cs#L271)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `alignments` | array | Yes | Alignments {reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta}. |
| `referencePath` | string | No | Path written on line 1 for the reference (default reference.fa). (default: "reference.fa") |
| `queryPath` | string | No | Path written on line 1 for the query (default query.fa). (default: "query.fa") |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `delta` | string | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- MUMmer 4 delta file format (`delta.cc`, `postnuc.cc` `printDeltaAlignments`); round-trip oracle `tools/review/oracles/B10/dnadiff_oracle.py`.
