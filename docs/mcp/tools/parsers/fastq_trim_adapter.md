# fastq_trim_adapter

Trim adapter sequences from FASTQ reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `fastq_trim_adapter` |
| **Method ID** | `FastqParser.TrimAdapter` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Removes a regular 3' adapter and everything after it, with the semantics of cutadapt 5.2
`-a ADAPTER -e errorRate -O minOverlap`:

- error-tolerant alignment: mismatches and (unless `indels` is false) insertions/deletions, at most
  `errorRate` x aligned adapter length errors;
- IUPAC wildcards in the adapter (`N` matches any base and is not counted in the length);
- a full occurrence anywhere in the read, or an adapter prefix of at least `min(minOverlap, adapter length)` bases at the 3' end;
- case-insensitive matching; cutadapt's k-mer pre-filter is applied as the tool does.

For 5', linked or anchored adapters use `trim_adapters` (Alignment server).

## Core Documentation Reference

- Source: [FastqParser.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/FastqParser.cs)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `content` | string | Yes | - | FASTQ format content to trim |
| `adapter` | string | Yes | - | Adapter sequence (IUPAC) to remove |
| `minOverlap` | integer | No | `5` | Minimum overlap length to consider a match |
| `encoding` | string | No | `"auto"` | Quality encoding: `"phred33"`, `"phred64"`, `"solexa"` (Solexa+64; scores returned as Phred), or `"auto"` (never picks solexa) |
| `errorRate` | number | No | `0.1` | Maximum error rate (cutadapt `-e`); a value >= 1 is a number of errors (more than the adapter length counts as the adapter length); `0` = exact |
| `indels` | boolean | No | `true` | Allow insertions/deletions (`false` = cutadapt `--no-indels`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `entries` | array | List of trimmed FASTQ records |
| `count` | integer | Number of records |
| `readsWithAdapter` | integer | Number of reads with adapter found |
| `originalBases` | integer | Total bases before trimming |
| `trimmedBases` | integer | Total bases after trimming |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content cannot be null or empty |
| 1002 | Adapter cannot be null or empty |
| 1003 | Minimum overlap must be at least 1 |
| 1004 | Error rate must not be negative |
| - | Adapter is not an IUPAC sequence, or consists of `N` only |

## Examples

### Example 1: Trim Illumina adapter

**Expected Tool Call:**
```json
{
  "tool": "fastq_trim_adapter",
  "arguments": {
    "content": "@read1\nATGCATGCAAAAAAAA\n+\nIIIIIIIIIIIIIIII",
    "adapter": "AAAAAAAA"
  }
}
```

**Response:**
```json
{
  "entries": [
    {
      "id": "read1",
      "sequence": "ATGCATGC",
      "qualityString": "IIIIIIII",
      "length": 8
    }
  ],
  "count": 1,
  "readsWithAdapter": 1,
  "originalBases": 16,
  "trimmedBases": 8
}
```

### Example 2: No adapter found

**Expected Tool Call:**
```json
{
  "tool": "fastq_trim_adapter",
  "arguments": {
    "content": "@read1\nATGCATGC\n+\nIIIIIIII",
    "adapter": "GGGGGGGG"
  }
}
```

**Response:**
```json
{
  "entries": [
    {
      "id": "read1",
      "sequence": "ATGCATGC",
      "qualityString": "IIIIIIII",
      "length": 8
    }
  ],
  "count": 1,
  "readsWithAdapter": 0,
  "originalBases": 8,
  "trimmedBases": 8
}
```

### Example 3: One mismatch in the adapter (default errorRate 0.1)

**Expected Tool Call:**
```json
{
  "tool": "fastq_trim_adapter",
  "arguments": {
    "content": "@read1\nACGTACGTACGTAGATCGGTAGAGCAC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIII",
    "adapter": "AGATCGGAAGAGC"
  }
}
```

**Response:** the read is trimmed to `ACGTACGTACGT` (cutadapt 5.2 gives the same; with `errorRate: 0` it is left unchanged).

## Performance

- **Time Complexity:** O(n * m) where n is sequence length and m is adapter length
- **Space Complexity:** O(n) for output records

## See Also

- [fastq_trim_quality](fastq_trim_quality.md) - Trim by quality score
- [fastq_filter](fastq_filter.md) - Filter by average quality
