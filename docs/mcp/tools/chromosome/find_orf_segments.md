# find_orf_segments

Splits the six-frame translation of every assembly sequence at stop codons into ORF segments (the search space of assess_profile_completeness): per segment the sequence id, 1-based inclusive forward-strand nucleotide start/end, strand, translation frame (+1..+3, -1..-3), the amino-acid sequence (no '*') and the BUSCO genome-mode target name |contig:start-end|strand. minLength keeps segments of at least that many residues; geneticCode is an NCBI table number (default 1 = Standard).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_orf_segments` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindOrfSegments` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Splits the six-frame translation of every assembly sequence at stop codons into ORF segments (the search space of assess_profile_completeness): per segment the sequence id, 1-based inclusive forward-strand nucleotide start/end, strand, translation frame (+1..+3, -1..-3), the amino-acid sequence (no '*') and the BUSCO genome-mode target name |contig:start-end|strand. minLength keeps segments of at least that many residues; geneticCode is an NCBI table number (default 1 = Standard).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L231](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L231)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly` | array | Yes | Assembled nucleotide sequences (id, sequence). |
| `minLength` | integer | No | Shortest segment kept, in residues (>= 1, default 1). (default: 1) |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number, default 1 = Standard; unknown number = ArgumentOutOfRange. (default: 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- BUSCO genome-mode target naming; oracle `tools/review/oracles/B10/profile_hmm_completeness_oracle.py`.
