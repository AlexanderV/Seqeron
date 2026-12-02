# compute_triplet_features

The 32 Triplet-SVM triplet-element features of a single stem-loop (Xue et al. 2005).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `compute_triplet_features` |
| **Method ID** | `MiRnaAnalyzer.ComputeTripletFeatures` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The 32 triplet-element features of a single stem-loop (Xue, Li, Zhang, Zhang & Wang 2005, BMC Bioinformatics 6:310; package step `3_step_triplet_coding_for_queries.pl`, reverse_flag = 0, method = 1): for every nucleotide of the 5' arm and of the 3' arm (loop and flanking unpaired ends excluded) the centre nucleotide (A=0, G=1, C=2, U=3) and the paired(1)/unpaired(0) state of its two arm neighbours give index = nucleotide*8 + bits; counts are normalised to sum 1. Pure counting, no folding. The structure must be `.()` notation of the same length as the sequence. `found` = false (`features` null) when the structure is not exactly one arm pair, the lengths differ, or the sequence has non-ACGU characters. Feed the result to [triplet_svm_decision_value](triplet_svm_decision_value.md).

## Core Documentation Reference

- Source: [MiRnaAnalyzer.TripletSvm.cs#L107](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.TripletSvm.cs#L107)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Stem-loop nucleotide sequence (RNA or DNA, A/C/G/T/U only) |
| `dotBracket` | string | Yes | Secondary structure in '.()' notation, same length as the sequence |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `found` | boolean | False when the structure is not a single arm pair, lengths differ, or non-ACGU characters |
| `features` | array | The 32 triplet-element frequencies (sum 1); null when not found |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | dotBracket cannot be null or empty |

## Examples

### Example 1: GGGGAAAACCCC / ((((....))))

**Request:**
```json
{"sequence": "GGGGAAAACCCC", "dotBracket": "((((....))))"}
```

**Response (abridged):**
```json
{"found": true, "features": "index 11 = 0.125, 15 = 0.25, 14 = 0.125 (G); 19 = 0.125, 23 = 0.25, 22 = 0.125 (C); all others 0"}
```

## See Also

- [triplet_svm_decision_value](triplet_svm_decision_value.md)
- [classify_pre_mirna_triplet_svm](classify_pre_mirna_triplet_svm.md)
- [compute_mipred_features](compute_mipred_features.md)
