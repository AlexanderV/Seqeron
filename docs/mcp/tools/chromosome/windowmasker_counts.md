# windowmasker_counts

NCBI WindowMasker unit-counts database of a genome (windowmasker -mk_counts): counts every canonical unit (both strands pooled; windows with non-ACGT bases skipped), derives t_low / t_extend / t_threshold / t_high from the distribution percentiles (-th 90,99,99.5,99.8) and writes the file in -sformat ascii (text), oascii (text hash table, -smem), binary or obinary (base64 of the bytes). Output is byte-identical to the BLAST+ 2.12.0 windowmasker (14 corpora x 4 formats for units 4-11 plus units 13-16, -unit/-genome_size/-t_low/-t_high/-smem/-meta/-checkdup variants). Feed ascii/oascii text to find_repetitive_regions(countsText) (windowmasker -ustat) to mask other sequences with the genome's counts. -checkdup (log-only warnings in the toolkit) and -mem do not change the counts. The toolkit has no discontiguous-pattern counts (no -pattern option).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `windowmasker_counts` |
| **Method ID** | `GenomeAssemblyAnalyzer.GenerateWindowMaskerCounts` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

NCBI WindowMasker unit-counts database of a genome (windowmasker -mk_counts): counts every canonical unit (both strands pooled; windows with non-ACGT bases skipped), derives t_low / t_extend / t_threshold / t_high from the distribution percentiles (-th 90,99,99.5,99.8) and writes the file in -sformat ascii (text), oascii (text hash table, -smem), binary or obinary (base64 of the bytes). Output is byte-identical to the BLAST+ 2.12.0 windowmasker (14 corpora x 4 formats for units 4-11 plus units 13-16, -unit/-genome_size/-t_low/-t_high/-smem/-meta/-checkdup variants). Feed ascii/oascii text to find_repetitive_regions(countsText) (windowmasker -ustat) to mask other sequences with the genome's counts. -checkdup (log-only warnings in the toolkit) and -mem do not change the counts. The toolkit has no discontiguous-pattern counts (no -pattern option).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.WindowMaskerCounts.cs#L505](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.WindowMaskerCounts.cs#L505)
- Algorithm: [Assembly Repeat Analysis](../../../algorithms/Assembly/Assembly_Repeat_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array | Yes | The genome (id, sequence). |
| `unitSize` | integer | No | Unit size 1..16 (-unit). Default null/0 = from the genome size: the largest k <= 15 with genomeSize / 4^k >= 5, plus one. |
| `genomeSize` | integer | No | Genome size for the unit-size rule (-genome_size); default null = total length of the sequences. |
| `lowCount` | integer | No | -t_low: store only units counted at least this often (0/null = derive from the 90th percentile in a second pass). |
| `highCount` | integer | No | -t_high: cap of the stored counts (0/null = derive from the 99.8th percentile). With lowCount also given a single pass is made. |
| `format` | string | No | Output format -sformat: ascii (default), oascii, binary, obinary. (default: ascii) |
| `smemMb` | integer | No | -smem for oascii/obinary: target size in MB of the hash table (default 512). (default: 512) |
| `metadata` | string | No | -meta: note written as the ##note: header line. |
| `lowPercentile` | number | No | Percentile of t_low (default 90). (default: 90.0) |
| `extendPercentile` | number | No | Percentile of t_extend (default 99). (default: 99.0) |
| `thresholdPercentile` | number | No | Percentile of t_threshold (default 99.5). (default: 99.5) |
| `highPercentile` | number | No | Percentile of t_high (default 99.8). (default: 99.8) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `format` | string | Format written. |
| `unitSize` | integer | Unit size. |
| `tLow` | integer | t_low. |
| `tExtend` | integer | t_extend. |
| `tThreshold` | integer | t_threshold. |
| `tHigh` | integer | t_high. |
| `unitCount` | integer | Number of stored canonical units. |
| `text` | string | File text (ascii/oascii), else null. |
| `base64` | string | Base64 of the file bytes (binary/obinary), else null. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences cannot be null |
| 1002 | Unit size must be 1..16 / empty genome / no countable unit / format must be ascii, binary, oascii or obinary |

## Examples

### Example 1: Hand case AACGTTAACGTTGGCC, unit 3

**Tool Call:**
```json
{
  "tool": "windowmasker_counts",
  "arguments": {
    "sequences": [
      {
        "id": "a",
        "sequence": "AACGTTAACGTTGGCC"
      }
    ],
    "unitSize": 3
  }
}
```

**Response:**
```json
{
  "format": "ascii",
  "unitSize": 3,
  "tLow": 4,
  "tExtend": 4,
  "tThreshold": 4,
  "tHigh": 4,
  "unitCount": 2,
  "text": "##windowmasker-statistics-format-version:ascii 1.0.0\\n##windowmasker-statistics-algorithm-version:1.0.0\\n##parameters:unit=3 t_low=4 t_high=4\\n3\\n1 4\\n6 4\\n\\n# 12 ecodes\\n# 1\\t8\\t66.6667\\n\u2026 (500 distribution lines)\\n\\n# 90%% threshold at 4\\n\u2026\\n>t_low 4\\n>t_extend 4\\n>t_threshold 4\\n>t_high 4\\n\\n",
  "base64": null
}
```

## References

- NCBI C++ Toolkit `src/algo/winmask/win_mask_gen_counts.cpp`, `seq_masker_ostat*.cpp`, `seq_masker_ostat_opt*.cpp`, `seq_masker_util.hpp` (`hash_code`). Oracle: `tools/review/oracles/B10/windowmasker_counts_parity.py` (BLAST+ 2.12.0 `windowmasker -mk_counts`).
- [find_repetitive_regions](find_repetitive_regions.md), [convert_windowmasker_counts](convert_windowmasker_counts.md)
