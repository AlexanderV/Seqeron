# dinucleotide_shuffle

Seeded dinucleotide-preserving shuffles (Altschul-Erickson 1985; uShuffle) - the negative-set convention of randfold, Triplet-SVM and microPred.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `dinucleotide_shuffle` |
| **Method ID** | `MiRnaAnalyzer.DinucleotideShuffle` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Each shuffle is a uniformly random sequence with the same first and last nucleotide and exactly the same dinucleotide counts: a random Eulerian trail of the doublet multigraph (Altschul & Erickson 1985, Mol Biol Evol 2:526) with the last-exit arborescence drawn by Wilson's loop-erased random walk as in uShuffle (Jiang, Anderson, Gillespie & Mayne 2008, BMC Bioinformatics 9:192; `ushuffle.c` `shuffle2`). Input case is normalised to upper, T read as U (output in RNA alphabet). `count` shuffles are drawn in order from ONE `System.Random(seed)`, so the same sequence + seed + count always return the same list. Sequences shorter than 3 nt are returned unchanged. `count` capped at 1000, sequence at 10000 nt.

## Core Documentation Reference

- Source: [MiRnaAnalyzer.cs#L3748](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs#L3748)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Nucleotide sequence (RNA or DNA; T read as U; max 10000 nt) |
| `seed` | integer | No | Seed of the System.Random driving the shuffles (default 42) |
| `count` | integer | No | Number of shuffles to return (1..1000) (default 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `shuffles` | array | The shuffled sequences, in draw order |
| `seed` | integer | Seed used |
| `count` | integer | Shuffles returned |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | sequence must be at most 10000 nt |
| 1001 | count must be in [1, 1000] |

## Examples

### Example 1: Shuffles preserve first/last nucleotide, length and doublet counts

**Request:**
```json
{"sequence": "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA", "seed": 1, "count": 2}
```

**Response (abridged):**
```json
{"seed": 1, "count": 2, "shuffles": "<2 sequences of 72 nt with the same doublet counts as the input>"}
```

## See Also

- [calculate_randfold_pvalue](calculate_randfold_pvalue.md)
- [classify_pre_mirna_mipred](classify_pre_mirna_mipred.md)
