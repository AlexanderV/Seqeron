# bismark_bedgraph

Bismark bismark2bedGraph: methylation extractor output to bedGraph and coverage.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_bedgraph` |
| **Method ID** | `EpigeneticsAnalyzer.ConvertBismarkToBedGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bismark bismark2bedGraph: aggregate the calls of bismark_methylation_extractor context files (read name, strand + / -, chromosome, 1-based position, call letter Z/z (CpG), X/x (CHG), H/h (CHH); a first 'Bismark methylation extractor version' line is skipped) per position and write the bedGraph (track line + chromosome, start, end, percent methylation), the .bismark.cov coverage (1-based, + methylated and unmethylated counts) and the zero-based coverage. Only positions with at least cutoff calls are kept. Without cxContext only files whose name starts with CpG are read; chromosomes are written in the script's order (the sorted names of its temporary files, so the order of the files matters). The aggregated files of bismark_methylation_extractor_files can be passed as callFiles (appended after files).

See also: [bismark_cytosine_report](bismark_cytosine_report.md) (consumes the coverage), [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkReports.cs#L627](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkReports.cs#L627)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `files` | array | Yes | Context files (name, text lines), in command-line order; may be empty when callFiles is given |
| `cutoff` | integer | No (default 1) | Minimum number of calls at a position (>= 1) |
| `cxContext` | boolean | No (default false) | Also use the CHG and CHH context files (--CX) |
| `callFiles` | array or null | No | Already aggregated context files (the files of bismark_methylation_extractor_files), appended after files in this order |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `bedGraph` | string | The .bedGraph text: track line, then chromosome, start (0-based), end, percent methylation (15 significant digits as Perl prints it) |
| `coverage` | string | The .bismark.cov text (1-based start, end, percent, methylated, unmethylated) |
| `zeroBasedCoverage` | string | The .zero.cov text (--zero_based) |
| `records[]` | object | The coverage records: `chromosome`, `start`, `end`, `percentage`, `methylated`, `unmethylated` |

## Errors

| Code | Message |
|------|---------|
| 1003 | No CpG context file (name starting with CpG) is given and cxContext is false; cutoff below 1; chromosome names that collide after the script replaces | and / by _ |

## Examples

### CpG calls of two reads at chr1 positions 7 and 30 and chr2 position 100

```json
{
  "files": [
    {
      "name": "CpG_context_sample.txt",
      "lines": [
        "Bismark methylation extractor version v0.24.2",
        "r1\t+\tchr2\t100\tZ",
        "r2\t-\tchr2\t100\tz",
        "r3\t+\tchr1\t7\tZ",
        "r4\t-\tchr1\t7\tz",
        "r5\t-\tchr1\t7\tz",
        "r6\t+\tchr1\t30\tZ"
      ]
    }
  ]
}
```

Output:

```json
{
  "bedGraph": "track type=bedGraph\nchr1\t6\t7\t33.3333333333333\nchr1\t29\t30\t100\nchr2\t99\t100\t50\n",
  "coverage": "chr1\t7\t7\t33.3333333333333\t1\t2\nchr1\t30\t30\t100\t1\t0\nchr2\t100\t100\t50\t1\t1\n",
  "zeroBasedCoverage": "chr1\t6\t7\t33.3333333333333\t1\t2\nchr1\t29\t30\t100\t1\t0\nchr2\t99\t100\t50\t1\t1\n",
  "records": [
    {
      "chromosome": "chr1",
      "start": 7,
      "end": 7,
      "percentage": 33.33333333333333,
      "methylated": 1,
      "unmethylated": 2
    },
    {
      "chromosome": "chr1",
      "start": 30,
      "end": 30,
      "percentage": 100,
      "methylated": 1,
      "unmethylated": 0
    },
    {
      "chromosome": "chr2",
      "start": 100,
      "end": 100,
      "percentage": 50,
      "methylated": 1,
      "unmethylated": 1
    }
  ]
}
```
