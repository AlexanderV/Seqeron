# find_tandem_repeats

Find approximate tandem repeats with Tandem Repeats Finder (Benson 1999).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_tandem_repeats` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindTandemRepeats` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs the Tandem Repeats Finder model (`RepeatFinder.FindApproximateTandemRepeats`; TRF command line
`trf file Match Mismatch Delta PM PI Minscore MaxPeriod`, defaults here `2 7 7 80 10 50 <maxUnitLength=50>` (TRF's own
MaxPeriod default is 500); wraparound alignment, consensus, TRF statistics). Reported per repeat: `unit` =
TRF consensus pattern, `copies` = TRF copy number (aligned consensus columns / consensus size, so
fractional), `purity` = TRF "percent matches between adjacent copies" as a fraction. A repeat is kept when
its alignment score ≥ `minScore` (TRF Minscore, default 50), its period lies in
`minUnitLength`–`maxUnitLength` (TRF MaxPeriod ≤ 2000) and `copies` ≥ `minCopies`. **`minCopies` is a Seqeron
filter, not a TRF parameter**: TRF reports every alignment scoring ≥ Minscore (copy numbers down to about 1.9); the
default 3 drops shorter arrays, and `minCopies` 0 or 1 applies no extra filter (TRF's own output). Non-ACGT symbols never
match. `start`/`end` are 0-based inclusive.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.cs#L2370](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L2370)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array | Yes | Sequences `{ id, sequence }`. |
| `minUnitLength` | integer | No | Minimum unit length (default 2, > 0). |
| `maxUnitLength` | integer | No | TRF MaxPeriod: maximum unit length (default 50, ≥ min, ≤ 2000). |
| `minCopies` | integer | No | Seqeron filter on top of TRF (default 3, ≥ 0; 0 or 1 = TRF's own output). |
| `minScore` | integer | No | TRF Minscore (default 50, > 0). |
| `match` | integer | No | TRF Match weight (default 2, > 0). |
| `mismatch` | integer | No | TRF Mismatch penalty, positive (default 7). |
| `indel` | integer | No | TRF Delta indel penalty, positive (default 7). |
| `matchProbability` | integer | No | TRF PM, 80 or 75 (default 80). |
| `indelProbability` | integer | No | TRF PI, 1..100 (default 10). |
| `keepRedundant` | boolean | No | Report redundant/overlapping repeats too (TRF `-r`; default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ sequenceId, start, end, unit, copies, purity }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences cannot be null |
| 1002 | Minimum unit length must be positive |
| 1003 | Maximum unit length must be >= minimum unit length |
| 1004 | Minimum copies cannot be negative |
| 1005 | Minimum score must be positive |
| – | Match/mismatch/indel must be positive; matching probability 80 or 75; indel probability 1..100 (argument errors) |

## Example

`"CAG"` × 30 (90 bp) → `{ unit: "CAG", copies: 30, start: 0, end: 89, purity: 1.0 }`; `"ATG"`×7 · `ATC` · `"ATG"`×7 → `copies 15`, `purity 40/42` (score 81).

## References

- Benson G. (1999) Tandem repeats finder, Nucleic Acids Res 27:573–580; TRF 4.10.0 README.
- [GenomeAssemblyAnalyzer.FindTandemRepeats](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L2370)
