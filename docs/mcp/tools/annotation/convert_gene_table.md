# convert_gene_table

ChromHMM ConvertGeneTable (v1.28).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `convert_gene_table` |
| **Method ID** | `EpigeneticsAnalyzer.ConvertGeneTable` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ChromHMM ConvertGeneTable (v1.28): converts a UCSC RefSeq-style gene table (or bigGenePred) to TSS, TES, Gene, Exon and promoter-window BED files and TSS/TES anchor files, under the names ChromHMM uses (prefix + TSS/TES/Gene/Exon/TSS<w>kb + . + assembly).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Preprocessing.cs#L934](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Preprocessing.cs#L934)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md) (section 5.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `geneTable` | string | Yes | Gene table text |
| `chromosomeLengths` | array | Yes | Chromosome-length table: {chromosome, length} |
| `prefix` | string | No | Output file prefix |
| `assembly` | string | No | Assembly name, default hg19 |
| `promoterWindow` | integer | No | -w, default 2000 |
| `noBin` | boolean | No | -nobin |
| `noHeader` | boolean | No | -noheader |
| `bigGenePred` | boolean | No | -biggenepred |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `files` | array | Output files {name, text} |

## Errors

- Unknown strand or chromosome, missing fields, incompatible options (FormatException / ArgumentException)

## Examples

### Example 1

**Request**:
```json
{"geneTable": "h\n0\tg1\tc\t+\t100\t900\t110\t890\t1\t100,\t900,\n", "chromosomeLengths": [{"chromosome": "c", "length": 1000}], "prefix": "p", "assembly": "hg", "promoterWindow": 150}
```

**Response**: file `pTSS150bp.hg.bed` contains `c	0	251`

## Performance

- **Time Complexity:** O(input size)
