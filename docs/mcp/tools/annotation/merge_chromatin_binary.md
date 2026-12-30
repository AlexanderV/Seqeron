# merge_chromatin_binary

ChromHMM MergeBinary (v1.28).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `merge_chromatin_binary` |
| **Method ID** | `EpigeneticsAnalyzer.MergeBinary` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ChromHMM MergeBinary (v1.28): column-wise merge of binarized (or signal) files of different mark subsets held in several sub-directories; a set without the file contributes 0. Marks must be unique across sets. Optional row splitting writes all rows (the plain-text -splitrows mode of ChromHMM v1.28 keeps only the first row of each split).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Preprocessing.cs#L786](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Preprocessing.cs#L786)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md) (section 5.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sets` | array | Yes | Sub-directories: {name, files:[{name,text} or {name,base64} for .gz names]} |
| `fileType` | string | No | binary (default) or signal |
| `rowsPerFile` | integer | No | -splitrows -j; 0 = one file per cell and chromosome |
| `gzip` | boolean | No | -gzip: the merged files are named .gz and carry the gzip bytes as base64 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `files` | array | Merged files {name, text, base64 (gzip bytes, with gzip)} |

## Errors

- Mark in two sets, a set without a matching file, malformed header (FormatException); no sets (ArgumentException)

## Examples

### Example 1

**Request**:
```json
{"sets": [{"name": "a", "files": [{"name": "y_binary.txt", "text": "x\tc\nM1\n1\n1\n"}]}, {"name": "b", "files": [{"name": "y_binary.txt", "text": "x\tc\nM2\n0\n1\n"}]}]}
```

**Response**: one file `y_binary.txt` with columns `M1	M2`

## Performance

- **Time Complexity:** O(input size)
