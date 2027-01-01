# convert_windowmasker_counts

windowmasker -convert: reads a WindowMasker unit-counts file (ascii or oascii text, or any format as base64) and rewrites it in another -sformat (ascii, oascii with -smem, binary, obinary base64) with the same units, counts and t_low / t_extend / t_threshold / t_high; the note of the input is kept unless metadata is given and the ascii statistics comments are not carried over. Byte-identical to the BLAST+ 2.12.0 windowmasker -convert (the converter always writes the obinary cache bit array).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `convert_windowmasker_counts` |
| **Method ID** | `GenomeAssemblyAnalyzer.ConvertWindowMaskerCounts` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

windowmasker -convert: reads a WindowMasker unit-counts file (ascii or oascii text, or any format as base64) and rewrites it in another -sformat (ascii, oascii with -smem, binary, obinary base64) with the same units, counts and t_low / t_extend / t_threshold / t_high; the note of the input is kept unless metadata is given and the ascii statistics comments are not carried over. Byte-identical to the BLAST+ 2.12.0 windowmasker -convert (the converter always writes the obinary cache bit array).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.WindowMaskerCounts.cs#L937](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.WindowMaskerCounts.cs#L937)
- Algorithm: [Assembly Repeat Analysis](../../../algorithms/Assembly/Assembly_Repeat_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `countsText` | string | No | Counts file as text (ascii or oascii). |
| `countsBase64` | string | No | Counts file as base64 of its bytes (any format); exclusive with countsText. |
| `format` | string | No | Output format -sformat: ascii (default), oascii, binary, obinary. (default: ascii) |
| `smemMb` | integer | No | -smem for oascii/obinary (default 512). (default: 512) |
| `metadata` | string | No | -meta replacing the input's note. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `format` | string | Format written. |
| `unitSize` | integer | Unit size. |
| `tLow` | integer | t_low. |
| `tExtend` | integer | t_extend. |
| `tThreshold` | integer | t_threshold. |
| `tHigh` | integer | t_high. |
| `unitCount` | integer | Number of stored canonical units. |
| `text` | string | File text (ascii/oascii), else null. |
| `base64` | string | Base64 of the file bytes (binary/obinary), else null. |

## Errors

| Code | Message |
|------|---------|
| 1001 | countsText or countsBase64 is required. |
| 1002 | Give countsText or countsBase64, not both. |
| 1003 | Invalid WindowMasker counts file |

## Examples

### Example 1: ascii to oascii

**Tool Call:**
```json
{
  "tool": "convert_windowmasker_counts",
  "arguments": {
    "countsText": "##windowmasker-statistics-format-version:ascii 1.0.0\n##windowmasker-statistics-algorithm-version:1.0.0\n##parameters:unit=3 t_low=4 t_high=4\n3\n1 4\n6 4\n\n>t_low 4\n>t_extend 4\n>t_threshold 4\n>t_high 4\n",
    "format": "oascii"
  }
}
```

**Response:**
```json
{
  "format": "oascii",
  "unitSize": 3,
  "tLow": 4,
  "tExtend": 4,
  "tThreshold": 4,
  "tHigh": 4,
  "unitCount": 2,
  "text": "##windowmasker-statistics-format-version:oascii 1.0.0\n##windowmasker-statistics-algorithm-version:1.0.0\n##parameters:unit=3 t_low=4 t_high=4\nAAAA\n3\n0 5 0 1\n4\n4\n4\n4\n0\n9\n0\n0\n0\n0\n9\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\n"
}
```

## References

- NCBI C++ Toolkit `src/algo/winmask/win_mask_counts_converter.cpp`, `seq_masker_istat_factory.cpp`, `seq_masker_istat_*.cpp`. Oracle: `tools/review/oracles/B10/windowmasker_counts_parity.py` (BLAST+ 2.12.0 `windowmasker -convert`).
- [windowmasker_counts](windowmasker_counts.md)
