# estimate_idba_insert_distance

idba_ud EstimateDistance: aligns mate pairs (read 2i, read 2i + 1) to the contigs with IDBA's HashAligner and reports the mean and standard deviation of the pair distance histogram after the 1 % trim, the number of pairs used and whether idba_ud would accept the library. mean / stdDev are null without a usable pair.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_idba_insert_distance` |
| **Method ID** | `SequenceAssembler.EstimateIdbaInsertDistance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

idba_ud EstimateDistance: aligns mate pairs (read 2i, read 2i + 1) to the contigs with IDBA's HashAligner and reports the mean and standard deviation of the pair distance histogram after the 1 % trim, the number of pairs used and whether idba_ud would accept the library. mean / stdDev are null without a usable pair.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.IdbaLocal.cs#L25](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.IdbaLocal.cs#L25)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `pairedReads` | array | Yes | Paired reads, mates adjacent; an odd last read is ignored. |
| `contigs` | array | Yes | Contigs the library is aligned to. |
| `minContigLength` | integer | No | IDBA --min_contig: shorter contigs are not indexed (default 200). (default: IdbaDefaultMinContigLength) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mean` | number | trimmed histogram mean (null without a usable pair) |
| `stdDev` | number | standard deviation (null without a usable pair) |
| `pairs` | integer | pairs entered into the histogram |
| `isValid` | boolean | idba_ud accepts the library |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- idba `assembly_utility.cpp` (`EstimateDistance`), `HashAligner`.
