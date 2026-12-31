# binarize_chromatin_reads

ChromHMM BinarizeBed / BinarizeBam (v1.28) on inline BED or SAM text or binary BAM files (base64).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `binarize_chromatin_reads` |
| **Method ID** | `EpigeneticsAnalyzer.BinarizeReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ChromHMM BinarizeBed / BinarizeBam (v1.28): bins aligned reads (BED, SAM text with format "sam", or binary BAM files with format "bam", each given as base64 and processed as the SAM text `samtools view -h` prints for it, `BamReader`; the jar scenarios of the 12 SAM runs give the same files from BAM input) and calls a mark present when the bin read count reaches the Poisson threshold (lambda = mean count, or the control-scaled local mean), byte-equal to ChromHMM.jar. Returns, per cell type and chromosome, the 0/1/2 matrix (2 = mark without data), read counts, control counts and the binarized files.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Preprocessing.cs#L213](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Preprocessing.cs#L213)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md) (section 5.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomeLengths` | array | Yes | Chromosome-length table: {chromosome, length} |
| `cellMarkTable` | string | Yes | Cell-mark-file table text: cell, mark, read file, optional control file (tab separated) |
| `files` | array | Yes | Named files: {name, text} or, for a name ending in .gz, {name, base64} with the gzip bytes (read as the jar reads a .gz file); with format `bam` every file is {name, base64} with the BAM bytes |
| `format` | string | No | bed (default), sam (SAM text) or bam (binary BAM files given as base64) |
| `binSize` | integer | No | -b, default 200 |
| `shift` | integer | No | -n, default 100 |
| `center` | boolean | No | -center |
| `offsetStart` | integer | No | -s |
| `offsetEnd` | integer | No | -e, default 1 |
| `poissonThreshold` | number | No | -p, default 0.0001 |
| `foldThreshold` | number | No | -f |
| `signalThreshold` | number | No | -g |
| `strictThreshold` | boolean | No | -strictthresh |
| `controlPseudocount` | integer | No | -u, default 1 |
| `controlFlankWidth` | integer | No | -w, default 5 |
| `peaks` | boolean | No | -peaks |
| `addChr` | boolean | No | -addchr |
| `stacked` | boolean | No | -stacked |
| `columnFields` | string | No | BED only: -colfields (0-based chrom,start,end[,strand]) |
| `paired` | boolean | No | SAM only: -paired |
| `mixed` | boolean | No | SAM only: -mixed |
| `splitColumnsIndex` | integer | No | -splitcols -k |
| `splitColumnsSize` | integer | No | -m, default 10 |
| `peaksRowSplitIndex` | integer | No | -peaks -i |
| `splitRowsBins` | integer | No | -j; 0 = one file per chromosome |
| `gzip` | boolean | No | -gzip: the returned binary files are named .gz and carry the gzip bytes as base64 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `chromosomes` | array | cell, chromosome, marks, binary[bin][mark] (0/1/2), signal, controlSignal, binaryFiles |

## Errors

- Malformed table, BED/SAM line, strand or option combination (FormatException / ArgumentException); duplicate or missing file names

## Examples

### Example 1

**Request**:
```json
{"chromosomeLengths": [{"chromosome": "c", "length": 1000}], "cellMarkTable": "x\tK\tr.bed\n", "files": [{"name": "r.bed", "text": "c\t10\t46\t+\nc\t10\t46\t+\n"}]}
```

**Response**: bins of 200 bp; counts per bin in `signal`, 0/1 calls in `binary`; `binaryFiles` hold the ChromHMM file text

## Performance

- **Time Complexity:** O(input size)
