# deduplicate_bisulfite_alignments

Bismark deduplicate_bismark: duplicate alignment removal.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `deduplicate_bisulfite_alignments` |
| **Method ID** | `EpigeneticsAnalyzer.DeduplicateBismark` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bismark deduplicate_bismark -s/-p: remove duplicate bisulfite alignments, keeping the first of every group. Single-end key = Bismark strand + chromosome + start (OT, CTOB) or end (CTOT, OB; start-1 plus the M, D and N lengths of the CIGAR); paired-end key = strand + chromosome + start of mate 1 / end of mate 2 (OT, CTOB) or end of mate 1 / start of mate 2 (CTOT, OB). barcode = true appends the :BARCODE at the end of the read name (--barcode). Give either reads (single-end) or pairs (paired-end), in SAM-file order, with 1-based SAM POS. Returns the kept flag per alignment, the counts and the script's report text.

See also: [align_bisulfite_reads](align_bisulfite_reads.md) (the alignments to deduplicate), [filter_non_converted_reads](filter_non_converted_reads.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkReports.cs#L170](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkReports.cs#L170)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | No | Single-end alignments (Strand = OT, OB, CTOT or CTOB; Position = SAM POS, 1-based) |
| `pairs` | array | No | Paired-end alignments (Position1 / Position2 = SAM POS of mate 1 / mate 2) |
| `barcode` | boolean | No (default false) | The last :word of the read name is a barcode (UMI) that joins the key (--barcode) |
| `inputName` | string | No (default alignments.sam) | Input file name printed in the report |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `kept[]` | boolean | True for the first alignment of every key, in input order |
| `analysed` | integer | Alignments read |
| `removed` | integer | Duplicates removed |
| `duplicatePositions` | integer | Number of distinct keys that had duplicates |
| `leftover` | integer | analysed - removed |
| `report` | string | The script's report text |

## Errors

| Code | Message |
|------|---------|
| 1003 | Give either reads (single-end) or pairs (paired-end) |
| 1003 | Unknown Bismark strand 'X': use OT, OB, CTOT or CTOB |
| 1003 | A CIGAR contains operations other than M, I, D, S, N (the script dies); barcode set and a name without :word suffix |

## Examples

### Single-end: three duplicates on the top strand, one reverse-strand duplicate that differs in start but not in end

```json
{
  "reads": [
    {
      "name": "r1",
      "chromosome": "chr1",
      "strand": "OT",
      "position": 100,
      "cigar": "50M"
    },
    {
      "name": "r2",
      "chromosome": "chr1",
      "strand": "OT",
      "position": 100,
      "cigar": "30M"
    },
    {
      "name": "r3",
      "chromosome": "chr1",
      "strand": "OB",
      "position": 100,
      "cigar": "50M"
    },
    {
      "name": "r4",
      "chromosome": "chr1",
      "strand": "OB",
      "position": 120,
      "cigar": "30M"
    },
    {
      "name": "r5",
      "chromosome": "chr1",
      "strand": "CTOB",
      "position": 100,
      "cigar": "50M"
    }
  ]
}
```

Output:

```json
{
  "kept": [
    true,
    false,
    true,
    false,
    true
  ],
  "analysed": 5,
  "removed": 2,
  "duplicatePositions": 2,
  "leftover": 3,
  "report": "\nTotal number of alignments analysed in alignments.sam:\t5\nTotal number duplicated alignments removed:\t2 (40.00%)\nDuplicated alignments were found at:\t2 different position(s)\n\nTotal count of deduplicated leftover sequences: 3 (60.00% of total)\n\n"
}
```
