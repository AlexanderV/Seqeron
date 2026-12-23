# classify_pre_mirna_micropred

Published microPred SVM pre-miRNA classifier (Batuwita & Palade 2009): 21 features, authors' trained model.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `classify_pre_mirna_micropred` |
| **Method ID** | `MiRnaAnalyzer.ClassifyPreMiRnaMicroPred` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Folds the candidate with the canonical Zuker-Stiegler MFE engine (Turner 2004; the microPred package used RNAfold 1.6.4 and UNAfold 3.6 with Turner 1999 parameters) or takes the supplied structure, computes the 21 SVM features of the package (%GC, MFEI1-4, dG, dQ, dF, zD, NEFE, Diff, dS, dS/L, Avg_BP_Stems, the three pair-type fractions per length and per stem, Diversity), scales them with the package's `svm-scale` range file and evaluates the authors' trained **libsvm RBF SVM** (908 support vectors; pre-miRNA when the decision value is > 0). The model and range file are the numbers of the package of Rukshan Batuwita and Vasile Palade (University of Oxford), reproduced unchanged; Seqeron claims no authorship of them (provenance, checksums, licence status and removal path: `docs/THIRD_PARTY_DATA.md`). Source: Batuwita R, Palade V (2009) *Bioinformatics* 25(8):989-995, doi:10.1093/bioinformatics/btp107. Differences from the package (documented in the library): Turner 2004 instead of Turner 1999 (structures agree for about 40 % of hairpins, dQ / Diversity shift by about 20 %; on the authors' own training sets Se 82 % / Sp 80 % against 93 % / 98 % for the authors' feature table), dF is a rule fitted to the package's output tables, zD is statistical (seeded shuffles, uShuffle-exact). `zeroDiversityLikePackage` reproduces the shipped pipeline's defect of feeding Diversity = 0. Does not replace [classify_pre_mirna](classify_pre_mirna.md), [classify_pre_mirna_triplet_svm](classify_pre_mirna_triplet_svm.md) or [classify_pre_mirna_mipred](classify_pre_mirna_mipred.md).

## Core Documentation Reference

- Source: [MiRnaAnalyzer.MicroPredClassifier.cs#L77](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.MicroPredClassifier.cs#L66)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Candidate hairpin (RNA or DNA, at most 250 nt; without `dotBracket` other characters than A/C/G/T/U are dropped; T read as U) |
| `dotBracket` | string | No | Structure in `.()` notation of the same length (default: canonical MFE structure) |
| `seed` | integer | No | Seed of the System.Random driving the zD shuffles (default 1); fixed seed = reproducible (default 1) |
| `shuffleCount` | integer | No | Dinucleotide shuffles of zD, 2..10000 (default 1000 = package value) (default 1000) |
| `minLoopSize` | integer | No | Minimum hairpin loop size of the folder (NNDB minimum 3) (default 3) |
| `zeroDiversityLikePackage` | boolean | No | Use 0 for the scaled Diversity like the shipped package pipeline (default false = all 21 features) (default false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `found` | boolean | False when nothing remains of the sequence or a feature is undefined |
| `sequence` | string | Cleaned sequence (upper case RNA) |
| `dotBracket` | string | Structure the features refer to |
| `freeEnergy` | number | dG of that structure at 37 C (kcal/mol, 0.01) |
| `features` | array | The 21 raw features in SVM order; null when not found |
| `scaledFeatures` | array | The features after the package's svm-scale range; null when not found |
| `decisionValue` | number | libsvm decision value (positive = pre-miRNA candidate) |
| `isPreMiRna` | boolean | decisionValue > 0 |
| `seed` | integer | Seed used |
| `shuffleCount` | integer | Shuffles used |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | sequence must be at most 250 nt |
| 1001 | shuffleCount must be in [2, 10000] |
| 1001 | minLoopSize must be >= 0 |

## Examples

### Example 1: hsa-mir-21 hairpin

**Request:**
```json
{"sequence": "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA"}
```

**Response (abridged):**
```json
{"found": true, "freeEnergy": -35.13, "decisionValue": 684.85, "isPreMiRna": true, "seed": 1, "shuffleCount": 1000}
```

## Performance

- **Cost:** one MFE fold plus `shuffleCount + 1` partition functions of a sequence of at most 250 nt, run in parallel (about 30 ms each for 80 nt; about 4 s for the default 1000 shuffles of the 71-nt hsa-mir-21 hairpin on 4 cores). Lower `shuffleCount` for quick checks (the model was trained with 1000 shuffles).

## See Also

- [classify_pre_mirna](classify_pre_mirna.md)
- [classify_pre_mirna_triplet_svm](classify_pre_mirna_triplet_svm.md)
- [classify_pre_mirna_mipred](classify_pre_mirna_mipred.md)
