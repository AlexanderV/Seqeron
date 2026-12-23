# estimate_telomere_length_from_ts_ratio

Estimate telomere length in bp from a qPCR T/S ratio.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `estimate_telomere_length_from_ts_ratio` |
| **Method ID** | `ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The Telomere/Single-copy gene (T/S) ratio from qPCR is proportional to telomere length. This tool
scales the length of a reference DNA: `telomereLength = referenceLength * tsRatio / referenceRatio`. With `slope` and `intercept` it uses the
laboratory's own linear calibration instead: `intercept + slope * tsRatio` (e.g. NHANES 1999-2002:
3274 + 2413 · T/S; valid only for the same reference DNA and protocol).

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L649](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L649)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `tsRatio` | number | Yes | Sample T/S ratio (≥ 0). |
| `referenceRatio` | number | No | T/S ratio of the reference DNA (default 1.0, > 0). |
| `referenceLength` | number | No | Telomere length measured for the reference DNA in bp (> 0). Required without `slope` and `intercept`. |
| `slope` | number | No | Calibration slope in bp per T/S unit (> 0); requires `intercept`. |
| `intercept` | number | No | Calibration length in bp at T/S = 0; requires `slope`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `telomereLength` | number | Estimated telomere length in bp. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Reference ratio must be positive |
| 1002 | Reference length must be positive |
| 1003 | T/S ratio must be finite and non-negative |
| 1004 | Slope and intercept must be given together |
| 1005 | Give referenceLength, or slope and intercept |

## Example

`tsRatio = 2.0, referenceLength = 7000` → `7000 * 2 / 1 = 14000`. `tsRatio = 1, slope = 2413, intercept = 3274` → `5687`.

## References

- [ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L649)
