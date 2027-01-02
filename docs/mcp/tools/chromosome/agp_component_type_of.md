# agp_component_type_of

AGP v2.1 column-5 component type of a gap of the given length: 'U' (gap of unknown size) for exactly 100 (NCBI AGP specification, column 6b), 'N' (specified size) otherwise.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `agp_component_type_of` |
| **Method ID** | `GenomeAssemblyAnalyzer.AgpComponentTypeOf` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

AGP v2.1 column-5 component type of a gap of the given length: 'U' (gap of unknown size) for exactly 100 (NCBI AGP specification, column 6b), 'N' (specified size) otherwise.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L773](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L773)
- Algorithm: [Gap And Scaffold Analysis](../../../algorithms/Assembly/Gap_And_Scaffold_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `length` | integer | Yes | Gap length in bases. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `componentType` | string | "U" or "N". |
| `unknownSize` | boolean | True for exactly 100. |

## Errors

None: every input in range is valid; out-of-range input is reported through the result (see Description).

## Examples

### Example 1: Unknown-size gap

**Tool Call:**
```json
{"tool": "agp_component_type_of", "arguments": {"length": 100}}
```

**Response:**
```json
{"componentType": "U", "unknownSize": true}
```

### Example 2: Specified-size gap

**Tool Call:**
```json
{"tool": "agp_component_type_of", "arguments": {"length": 99}}
```

**Response:**
```json
{"componentType": "N", "unknownSize": false}
```

## References

- NCBI AGP specification v2.1, column 5 (component type) and column 6b (gap of unknown size = 100).
