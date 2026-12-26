# random_sample_reads

Randomly sample reads (MACS3 randsample).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `random_sample_reads` |
| **Method ID** | `EpigeneticsAnalyzer.RandomSampleReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 randsample` (`randsample_cmd.py`, `FWTrack.sample_percent` / `PETrackI.sample_percent`): each chromosome and strand is shuffled with numpy's legacy `RandomState` seeded by `seed` (single-end `np.random.seed`; paired-end `RandomState(MT19937(SeedSequence(seed)))`), cut to `int(round(n * fraction, 5))` and sorted again; `-n` is converted to a percentage of the total. The same seed gives the same reads as MACS3. MACS3 3.1.0 walks the single-end chromosomes in the order of a hash-randomised Python `set`, so with several chromosomes its result depends on `PYTHONHASHSEED`; this tool uses ordinal order, the order macs3 shows for the hash seeds that give one (the oracle selects them). Checked against `macs3 randsample` 3.1.0 on 11 seeded runs, single-end and paired-end.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MacsCommands.cs#L167](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MacsCommands.cs#L167)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads or, with pairedEnd, fragments |
| `percentage` | number/null | No (default null) | Percentage of the reads to keep (-p), in (0, 100]; exclusive with number |
| `number` | integer/null | No (default null) | Number of reads to keep (-n), at most the total; exclusive with percentage |
| `seed` | integer/null | No (default null) | Random seed (--seed), non-negative; omit for an unseeded run |
| `pairedEnd` | boolean | No (default false) | The intervals are sequenced fragments (-f BEDPE); default false |
| `tagSize` | integer/null | No (default null) | Tag size of the output; default the mean length of the first 10 reads |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (object) | object | `reads` (kept intervals), `tagSize`, `pairedEnd`, `count` |

## Errors

| Code | Message |
|------|---------|
| 1001 | reads is empty |
| 1003 | Neither or both of percentage and number given; percentage outside (0, 100]; number above the total |

## Examples

### Example: Half of ten alternating-strand reads, seed 1

```json
{"tool": "random_sample_reads", "arguments": {"reads": [{"chromosome": "chr1", "start": 0, "end": 36, "reverseStrand": false}, {"chromosome": "chr1", "start": 10, "end": 46, "reverseStrand": true}, {"chromosome": "chr1", "start": 20, "end": 56, "reverseStrand": false}, {"chromosome": "chr1", "start": 30, "end": 66, "reverseStrand": true}, {"chromosome": "chr1", "start": 40, "end": 76, "reverseStrand": false}, {"chromosome": "chr1", "start": 50, "end": 86, "reverseStrand": true}, {"chromosome": "chr1", "start": 60, "end": 96, "reverseStrand": false}, {"chromosome": "chr1", "start": 70, "end": 106, "reverseStrand": true}, {"chromosome": "chr1", "start": 80, "end": 116, "reverseStrand": false}, {"chromosome": "chr1", "start": 90, "end": 126, "reverseStrand": true}], "percentage": 50, "seed": 1}}
```

**Response:**
```json
{"reads": [{"chromosome": "chr1", "start": 20, "end": 56, "reverseStrand": false}, {"chromosome": "chr1", "start": 40, "end": 76, "reverseStrand": false}, {"chromosome": "chr1", "start": 10, "end": 46, "reverseStrand": true}, {"chromosome": "chr1", "start": 50, "end": 86, "reverseStrand": true}], "tagSize": 36, "pairedEnd": false, "count": 4}
```
