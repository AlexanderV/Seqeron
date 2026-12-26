# bowtie_min_score

Bowtie 2 minimum valid alignment score of a read of the given length: the --score-min function evaluated at the read length and truncated toward zero as Bowtie 2's setupMinScores/scoreMin.f<TAlScore> does. Default end-to-end L,-0.6,-0.6 gives (long)(-0.6 + -0.6 * L), e.g. -30 for L = 50; scoreMin 'T[,constant[,coefficient]]' with T = C (constant), L (linear), S (sqrt) or G (natural log) selects another function, e.g. 'G,20,8' (the local default); as in Bowtie 2, parts not given keep the default of the mode (local = true: G,20,8).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bowtie_min_score` |
| **Method ID** | `SequenceAssembler.BowtieMinScore` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bowtie 2 minimum valid alignment score of a read of the given length: the --score-min function evaluated at the read length and truncated toward zero as Bowtie 2's setupMinScores/scoreMin.f<TAlScore> does. Default end-to-end L,-0.6,-0.6 gives (long)(-0.6 + -0.6 * L), e.g. -30 for L = 50; scoreMin 'T[,constant[,coefficient]]' with T = C (constant), L (linear), S (sqrt) or G (natural log) selects another function, e.g. 'G,20,8' (the local default); as in Bowtie 2, parts not given keep the default of the mode (local = true: G,20,8).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3436](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3436)
- Algorithm: [Coverage Calculation](../../../algorithms/Assembly/Coverage_Calculation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `readLength` | integer | Yes | Read length (>= 0). |
| `scoreMin` | string | No | --score-min function 'T[,constant[,coefficient]]' (T = C/L/S/G; omitted parts keep the mode default); omit for the mode default (L,-0.6,-0.6, local G,20,8). (default: null) |
| `local` | boolean | No | Take the --local defaults (default false = end-to-end). (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `minScore` | integer | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- Bowtie 2 `scoring.h` `SimpleFunc` (`--score-min`), `setupMinScores`; oracle `tools/review/oracles/B10/bowtie2_mapq_ref.cpp`.
