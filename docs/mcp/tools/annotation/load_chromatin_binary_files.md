# load_chromatin_binary_files

Load the binarized files of a ChromHMM LearnModel input directory (gzip aware).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `load_chromatin_binary_files` |
| **Method ID** | `EpigeneticsAnalyzer.LoadChromHmmBinaryData` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Load the binarized files of a ChromHMM LearnModel input directory (loadDataFileStubs of v1.28): of the given files only those whose name contains _binary and does not start with a dot are used, sorted by name; a name ending in .gz is gzip (send its bytes as base64 in the file's base64 member, or the decompressed text). Each file is 'cell TAB chromosome', the mark header and one 0/1/2 value per mark per line (tab or space separated). Returns the file order, cells, chromosomes, marks and the sequences (files x bins x marks) that learn_chromatin_model takes; header-name mismatches are returned as the jar's warnings. Equal to the model ChromHMM.jar learns from a directory of .gz files with hidden and unrelated files (jar_layout_oracle.txt).

See also: [learn_chromatin_model](learn_chromatin_model.md) (takes the sequences), [binarize_chromatin_reads](binarize_chromatin_reads.md), [merge_chromatin_binary](merge_chromatin_binary.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Files.cs#L168](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Files.cs#L168)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md) (section 5.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `files` | array | Yes | Files {name, text} or, for a name ending in .gz, {name, base64} with the gzip bytes |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fileNames` | array | The files used, in ChromHMM's (ordinal) file order |
| `cells` | array | Cell type of each file (first header line) |
| `chromosomes` | array | Chromosome of each file |
| `marks` | array | Mark names (header of the first file) |
| `sequences` | array | files x bins x marks (0/1/2): the `sequences` of learn_chromatin_model |
| `warnings` | array | The jar's "headers do not match" warnings |

## Errors

- No file whose name contains _binary and does not start with a dot (ArgumentException); empty file, first line without exactly two entries, missing header, fewer values than marks, a value other than 0/1/2, header sizes that differ (FormatException); a .gz name that is not gzip (InvalidDataException)

## Examples

### Example 1

**Request**:
```json
{"files": [{"name": "b_binary.txt", "text": "c\tchr2\nM1\tM2\n0\t1\n"}, {"name": "a_binary.txt", "text": "c\tchr1\nM1\tM2\n1\t0\n1\t1\n"}, {"name": ".h_binary.txt", "text": "junk"}, {"name": "notes.txt", "text": "junk"}]}
```

**Response**: `{"fileNames": ["a_binary.txt", "b_binary.txt"], "cells": ["c", "c"], "chromosomes": ["chr1", "chr2"], "marks": ["M1", "M2"], "sequences": [[[1, 0], [1, 1]], [[0, 1]]], "warnings": []}`

## Performance

- **Time Complexity:** O(input size)
