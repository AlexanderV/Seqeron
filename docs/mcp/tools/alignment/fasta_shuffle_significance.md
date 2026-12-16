# fasta_shuffle_significance

PRSS shuffle statistics (ssearch36 / prss36): Z-score, bit score and E(1) of a protein pair.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `fasta_shuffle_significance` |
| **Method ID** | `FastaShuffleStatistics.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The PRSS procedure of the FASTA package as `ssearch36 -T 1 -q -k K -s MATRIX -f -OPEN -g -EXT query library` runs it for two sequences (prss36 is a link to ssearch36; EMBOSS 6.6.0 has no prss): the library protein is shuffled K + 1 times with the program's own Park-Miller generator seeded by the clock microsecond reading (usec % 65535, made odd), every shuffle is aligned to the query by Smith-Waterman (a gap of n residues costs open + n * extend), the K kept scores are fitted by maximum likelihood to an extreme-value distribution (Lambda, K) and the score of the unshuffled pair gets its Z-score (50 + 10 z), bit score and E(1). Returns the lines the program prints (`Statistics: (shuffled [K]) MLE statistics: Lambda= ..;  K=..` and ` s-w opt: .. Z-score: .. bits: .. E(1): ..`), exact for the 16 built-in matrices over 372 oracle rows. Refused (not approximated): fewer than 10 or more than 1000 shuffles, a library below 10 residues, shuffled scores spanning fewer than 10 points (the program then prints unscaled normal-distribution statistics).

## Core Documentation Reference

- Source: [FastaShuffleStatistics.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/FastaShuffleStatistics.cs)
- Algorithm: [Alignment_Significance_Statistics.md](../../../algorithms/Alignment/Alignment_Significance_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | Query protein sequence. |
| `library` | string | Yes | Library protein sequence (the one that is shuffled). |
| `matrix` | string | No | Built-in FASTA matrix: BL50 (default), BL62, BL80, P250, OPT5, VT200, VT160, P120, VT120, VT80, MD40, VT40, MD20, VT20, MD10, VT10. |
| `gapOpen` | integer | No | -f as a positive number: the gap open penalty (default 10; a gap of n residues costs open + n * extend). |
| `gapExtend` | integer | No | -g as a positive number: the gap extension penalty (default 2). |
| `shuffles` | integer | No | -k: the number of shuffles (10 - 1000, default 500). (default: 500) |
| `microseconds` | integer | No | The microsecond field (0 - 999999) of the clock reading that seeds the program's generators; the program reads the real clock, so its result varies from run to run, here the seed is given (default 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | integer | Smith-Waterman score of the unshuffled pair (s-w opt) |
| `queryLength` | integer | Query length |
| `libraryLength` | integer | Library length |
| `shuffles` | integer | Shuffles used (-k) |
| `lambda` | number | Fitted Lambda |
| `k` | number | Fitted K |
| `zScore` | number | Z-score (50 + 10 z) |
| `bitScore` | number | Bit score |
| `eValue` | number | E(1) |
| `matrix` | string | Matrix name |
| `gapOpen` | integer | -f |
| `gapExtend` | integer | -g |
| `seed` | integer | Seed of both generators |
| `statisticsLine` | string | The `Statistics: ...` line of the program |
| `scoreLine` | string | The ` s-w opt: ...` line of the program |

## Errors

| Code | Message |
|------|---------|
| 1001 | Query / library is required, a residue is not a symbol of the matrix |
| 1002 | Unknown matrix, shuffles outside 10-1000, library below 10 residues, shuffled scores spanning fewer than 10 points (refused: the program takes another branch) |

## Examples

### Example 1: A short pair, frozen clock at a whole second

**Input:** `{"query": "MKVLAAGIVGLLLAQPSHAEQ", "library": "MKVLAGGIVGLLLAEPSHSEQKLLTT"}`

**Response:** score 115, Lambda 0.2493, K 0.2892, Z-score 229.6, bits 43.2, E(1) 5.6e-11 (as `ssearch36 -T 1 -q` with the clock frozen at 2026-01-01 00:00:00).

## See Also

- [local_align_zscore](local_align_zscore.md)
- [blastp_significance](blastp_significance.md)
