# filter_duplicate_reads

Remove duplicate reads (MACS3 filterdup).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `filter_duplicate_reads` |
| **Method ID** | `EpigeneticsAnalyzer.FilterDuplicateReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 filterdup` (`filterdup_cmd.py`, `FWTrack.filter_dup`, `PETrackI.filter_dup`): at most N reads per strand and 5' position (fragments with the same left and right end for paired-end input) are kept, N = `keepDuplicates`: `auto` (smallest x with P(Binomial(reads, 1/g) <= x) > 1 - p, the MACS3 default), `all` or an integer (single-end tags: the first tag of an array is always kept, so `0` keeps one tag per strand and chromosome; fragments: the first of every run). The kept reads are returned as MACS3 stores them (single-end 5' ends extended to the tag size; + strand then - strand; chromosomes in ordinal order) together with the BED text of `macs3 filterdup -o`. MACS3 3.1.0 calls `cal_max_dup_tags(gsize, t0)` without `-p`, so its `--keep-dup auto` ignores `-p`; this tool honours `pValue` (identical at 1e-5). Checked byte for byte against `macs3 filterdup` 3.1.0 on 20 single-end and paired-end inputs (keep 0/1/2/3/all/auto, genome sizes, tag size).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MacsCommands.cs#L76](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MacsCommands.cs#L76)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads (0-based half-open, with strand) or, with pairedEnd, fragments (parse_alignment_reads output) |
| `pairedEnd` | boolean | No (default false) | The intervals are sequenced fragments (-f BEDPE); default false |
| `keepDuplicates` | string | No (default "auto") | --keep-dup: 'auto', 'all' or a non-negative integer; default auto |
| `effectiveGenomeSize` | number | No (default 2913022398) | Effective genome size (-g) of the auto rule; default 2913022398 (hs) |
| `pValue` | number | No (default 1e-05) | p-value of the auto rule (-p); default 1e-5 |
| `tagSize` | integer/null | No (default null) | Tag size of the output (-s); default the mean length of the first 10 reads |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (object) | object | `reads` (kept intervals), `totalBefore`, `totalAfter`, `maxDuplicates` (null for `all`), `tagSize`, `pairedEnd`, `bed` (macs3 filterdup output text) |

## Errors

| Code | Message |
|------|---------|
| 1001 | reads is empty |
| 1003 | keepDuplicates is not auto, all or a non-negative integer; a read with end <= start; pValue outside (0, 1] or a non-positive genome size |

## Examples

### Example: Five reads: three + tags at 100 and two - tags ending at 236

```json
{"tool": "filter_duplicate_reads", "arguments": {"reads": [{"chromosome": "chr1", "start": 100, "end": 136, "reverseStrand": false}, {"chromosome": "chr1", "start": 100, "end": 136, "reverseStrand": false}, {"chromosome": "chr1", "start": 100, "end": 136, "reverseStrand": false}, {"chromosome": "chr1", "start": 200, "end": 236, "reverseStrand": true}, {"chromosome": "chr1", "start": 200, "end": 236, "reverseStrand": true}], "keepDuplicates": "1"}}
```

**Response:**
```json
{"reads": [{"chromosome": "chr1", "start": 100, "end": 136, "reverseStrand": false}, {"chromosome": "chr1", "start": 200, "end": 236, "reverseStrand": true}], "totalBefore": 5, "totalAfter": 2, "maxDuplicates": 1, "tagSize": 36, "pairedEnd": false, "bed": "chr1\t100\t136\t.\t.\t+\nchr1\t200\t236\t.\t.\t-\n"}
```
