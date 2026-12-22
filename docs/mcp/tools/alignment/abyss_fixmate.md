# abyss_fixmate

ABySS 2.3.7 abyss-fixmate: pairs the SAM alignments of a read library by read name (names ending /1 /2 /3 are stripped and set the read-1 / read-2 flags), sets the mate fields (proper-pair, mate-unmapped, mate-reverse flags, mate contig and position, fragment size isize extrapolated through the CIGAR clipping), gives both reads of a pair on different contigs the smaller mapping quality, counts mateless / unaligned / singleton / FR / RF / FF / different-contig pairs and builds the fragment-size histogram (isize of the forward read of every same-contig opposite-strand pair) that abyss_distance_est reads. Output = stdout of the binary (header and different-contig pairs, or every pair plus the mateless alignments with all); same = the -s file (properly paired records); coverage = the -c wiggle file. Verified against the real binary on 240 runs of 60 generated SAM files (R19f). Sequence and quality are written as *. error is set where the binary exits with status 1 (all reads mateless; forward-forward majority).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_fixmate` |
| **Method ID** | `SequenceAssembler.AbyssFixMate` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Pairs the alignments by read name (a name ending `/1`, `/2` or `/3` is stripped and sets the read-1 / read-2 flag), sets the mate fields of both records as `SAMRecord::fixMate` does (proper-pair, mate-unmapped and mate-reverse flags, mate contig and position, the fragment size `isize` extrapolated from the query start through the CIGAR clipping; an unaligned mate takes the position of its mapped mate), gives both reads of a pair on different contigs the smaller mapping quality, counts mateless / unaligned / singleton / FR / RF / FF / different-contig pairs and records the `isize` of the forward read of every same-contig opposite-strand pair in the histogram that [abyss_distance_est](abyss_distance_est.md) consumes. Sequence and quality are written as `*`, the read name as `*` unless `keepQname`. With `printAll` the mateless alignments follow the pairs in the (unspecified) hash order of the binary. Errors of the binary (all reads mateless, forward-forward majority) are reported in `error`; a duplicate read id (two read 1 of one name) or an invalid CIGAR throws.

Verified against apt abyss 2.3.7 on 240 runs of 60 generated SAM files (stdout, `-s`, `-h`, `-c`, counters) (R19f).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFixMate.cs#L129](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFixMate.cs#L129)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.13)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samLines` | array<string> | Yes | SAM lines (header lines starting with @ are copied; columns 1-9 are read). |
| `minAlign` | integer | No | Minimal alignment size (-l, default 1): a shorter alignment counts as unmapped. (default: 1) |
| `keepQname` | boolean | No | Keep the read names (--qname); default writes *. (default: false) |
| `printAll` | boolean | No | Print every pair and the mateless alignments (--all); default prints only pairs on different contigs. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `output` | array<string> | Standard output of the binary: header lines, then the pairs on different contigs (every pair, then the mateless alignments with `printAll`). |
| `same` | array<string> | The `-s` file: header lines and the properly paired records. |
| `histogram` | array<object> | Fragment-size histogram bins `{size, count}` (the input of `abyss_distance_est`). |
| `histogramText` | string | The `-h` file text (`size TAB count` lines). |
| `coverage` | array<string> | The `-c` physical-coverage wiggle file. |
| `stats` | object | `mateless`, `unaligned`, `singleton`, `fr`, `rf`, `ff`, `different`, `total` (the binary's standard-error report). |
| `error` | string | Set where the binary exits with status 1 (all reads mateless; forward-forward majority). |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: samLines is null |
| — | FormatException: unparsable record or invalid CIGAR |
| — | InvalidOperationException: duplicate read ID (two alignments of one name are both read 1 or both read 2) |

## Examples

`q1/1  0 c1 100 30 50M` and `q1/2 16 c1 400 40 3S47M` on one 1000-bp contig give the histogram `347 1`, the records `* 99 c1 100 30 50M = 400 347` and `* 147 c1 400 40 3S47M = 100 -347` (test `AbyssFixMate_SoftClippedForwardReverse_PairGivesTheExtrapolatedFragmentSize`, the numbers of the real binary).
