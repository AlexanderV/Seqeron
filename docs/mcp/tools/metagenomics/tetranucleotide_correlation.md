# tetranucleotide_correlation

Pearson correlation of the TETRA (Teeling 2004) tetranucleotide z-score signatures of two DNA sequences (the TETRA genome-relatedness measure).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `tetranucleotide_correlation` |
| **Method ID** | `MetagenomicsAnalyzer.TetranucleotideZScoreCorrelation` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Pearson correlation of the TETRA z-score signatures of two sequences.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L1218](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L1218)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequenceA` | string | Yes | First DNA sequence. |
| `sequenceB` | string | Yes | Second DNA sequence. |

## Output Schema

| Field | Type |
|-------|------|
| `correlation` | number |

## Errors

None.

## Example

**User Prompt:**
> How similar are the tetranucleotide signatures of these sequences?

**Expected Tool Call:**
```json
{"tool": "tetranucleotide_correlation", "arguments": {"sequenceA": "ATGGCGTACGCTTGAGGCTAAGCTTGCATGCCGGATCCGTAAACGT", "sequenceB": "TTGACCGGTAAGCCTTAGGCATCGATCGGATCCAAGCTTGCA"}}
```

**Response:**
```json
{"correlation": 0.275661075920206}
```

Same value as `tools/review/oracles/B17/tetra_oracle.py`.
