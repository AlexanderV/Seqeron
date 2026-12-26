# horvath_anti_transform

Horvath inverse age calibration.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `horvath_anti_transform` |
| **Method ID** | `EpigeneticsAnalyzer.HorvathAntiTransform` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Horvath 2013 inverse calibration anti.trafo (adult.age = 20): maps a clock's linear predictor to years, (1+20)·exp(x) − 1 for x < 0, else (1+20)·x + 20.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1702](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1702)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `transformedAge` | number | Yes | Linear predictor (transformed age) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `age` | number | Years |

## Errors

| Code | Message |
|------|---------|
| 1001 | transformedAge must be finite |

## Examples

### Example 1: Linear branch

**Request:**
```json
{"transformedAge": 1.0}
```

**Response:**
```json
{"age": 41}
```

### Example 2: Exponential branch

**Request:**
```json
{"transformedAge": -1.0}
```

**Response:**
```json
{"age": 6.7254682646002895}
```

## Performance

- **Time Complexity:** O(1)

## See Also

- [epigenetic_age](epigenetic_age.md)
