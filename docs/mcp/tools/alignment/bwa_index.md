# bwa_index

Builds the index of `bwa index` 0.7.17 and writes PREFIX.amb, .ann, .bwt, .pac and .sa on the server, byte for byte as the program does (existing files are overwritten). The reference is referenceFasta or referenceNames / referenceSequences. The index is built in memory: intended for references up to a few hundred megabases at most.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bwa_index` |
| **Method ID** | `BwaMemIndex.Save` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Builds the index of `bwa index` 0.7.17 and writes PREFIX.amb, .ann, .bwt, .pac and .sa on the server, byte for byte as the program does (existing files are overwritten). The reference is referenceFasta or referenceNames / referenceSequences. The index is built in memory: intended for references up to a few hundred megabases at most.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BwaMemIndexFiles.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BwaMemIndexFiles.cs)
- Algorithm: [BWA-backtrack and bwa files](../../../algorithms/Alignment/BWA_ALN.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `prefix` | string | Yes | Index prefix to write (bwa index -p). |
| `referenceFasta` | string | No | FASTA file of the reference on the server (plain or gzip); omit with inline sequences. (default: null) |
| `referenceNames` | array | No | Reference names, one per sequence. (default: null) |
| `referenceSequences` | array | No | Reference sequences. (default: null) |
| `referenceComments` | array | No | FASTA header comment of each sequence (inline sequences only). (default: null) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `files` | array | The five files written: PREFIX.amb, .ann, .bwt, .pac, .sa. |
| `sequences` | integer | Number of sequences. |
| `length` | integer | Total forward length (l_pac). |

## Errors

| Code | Message |
|------|---------|
| 4001 | No reference, both inline sequences and referenceFasta, an empty sequence, a name with white space, or a path that cannot be read or written |

## Examples

### Index one sequence

**Input**

```json
{"prefix": "ref", "referenceNames": ["c1"], "referenceSequences": ["ACGTACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGACCAGTTAACGGATGCATGCCCGGGTTTAAACGATCGATCGTAGCTAGCTAGG"]}
```

**Output**

```json
{"files": ["ref.amb", "ref.ann", "ref.bwt", "ref.pac", "ref.sa"], "sequences": 1, "length": 93}
```
