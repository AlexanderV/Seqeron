# filter_non_converted_reads

Bismark filter_non_conversion: incompletely converted reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `filter_non_converted_reads` |
| **Method ID** | `EpigeneticsAnalyzer.FilterNonConversion` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bismark filter_non_conversion: flag reads (or pairs) with apparent non-bisulfite conversion from their XM:Z methylation-call strings. Default: remove a read with >= threshold (3) methylated non-CG calls (H or X) anywhere in the read; consecutive = true counts only uninterrupted runs (any z, h or x resets); percentageCutoff (1..100, mutually exclusive with consecutive) removes reads with at least minimumCount (5) non-CG calls whose methylated percentage, rounded to one decimal as the script does, reaches the cutoff. For pairs either mate failing removes the pair. Give either methylationCalls (single-end) or pairs (paired-end). Returns the removed flag per read, counts and the script's report text.

See also: [deduplicate_bisulfite_alignments](deduplicate_bisulfite_alignments.md), [align_bisulfite_reads](align_bisulfite_reads.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkReports.cs#L477](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkReports.cs#L477)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `methylationCalls` | array | No | XM:Z strings of single-end reads |
| `pairs` | array | No | XM:Z strings of paired-end reads (mate 1 and mate 2) |
| `threshold` | integer | No (default 3) | Minimum number of methylated non-CG calls (>= 1) |
| `consecutive` | boolean | No (default false) | Count only consecutive methylated non-CG calls |
| `percentageCutoff` | integer | No | Percentage cutoff 1..100 (percentage mode) |
| `minimumCount` | integer | No (default 5) | Minimum number of non-CG calls in percentage mode (>= 1) |
| `inputName` | string | No (default alignments.bam) | Input file name printed in the report |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `removed[]` | boolean | True when the read (pair) is removed, in input order |
| `analysed` | integer | Reads (pairs) analysed |
| `removedCount` | integer | Reads (pairs) removed |
| `report` | string | The script's report text |

## Errors

| Code | Message |
|------|---------|
| 1003 | Give either methylationCalls (single-end) or pairs (paired-end) |
| 1003 | threshold / minimumCount below 1, percentageCutoff outside 1..100, percentageCutoff together with consecutive, or an empty call string (the script dies) |

## Examples

### Default threshold of three methylated non-CG calls

```json
{
  "methylationCalls": [
    "HHH",
    "HHZZ",
    "HhH.X",
    "..Z.z.Z",
    "XxHhXx"
  ]
}
```

Output:

```json
{
  "removed": [
    true,
    false,
    true,
    false,
    true
  ],
  "analysed": 5,
  "removedCount": 3,
  "report": "Analysed sequences (single-end) in file >> alignments.bam << in total:\t5\nSequences removed because of apparent non-bisulfite conversion (at least 3 non-CG calls per read):\t3 (60.0%)\n\n"
}
```

### Consecutive mode: only uninterrupted runs count

```json
{
  "methylationCalls": [
    "HHhHH",
    "HHzH",
    "HHH",
    "HXxHX"
  ],
  "consecutive": true
}
```

Output:

```json
{
  "removed": [
    false,
    false,
    true,
    false
  ],
  "analysed": 4,
  "removedCount": 1,
  "report": "Analysed sequences (single-end) in file >> alignments.bam << in total:\t4\nSequences removed because of apparent non-bisulfite conversion (at least 3 consecutive non-CG calls per read):\t1 (25.0%)\n\n"
}
```
