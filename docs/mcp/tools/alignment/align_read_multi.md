# align_read_multi

Aligns one read with the Bowtie 2 heuristic search and returns every SAM record Bowtie 2 2.5.2 reports for it, in SAM order. reportLimit = -k N (up to N alignments, the search stops at the N-th and the -M score tightening is off) or reportAll = -a (all alignments found, effort limits removed); with neither the default -M mode returns the single primary record. The records are ordered by descending score with equal-score streaks shuffled by the read's random stream (selectByScore); the first record is primary (flag 0 / 16), the others carry flag +256 and MAPQ 255. Per record: alignment score (AS:i), the score of the second-ranked alignment of the read (XS:i, the same on every record), MAPQ (BowtieMapq2 for the primary; 255 under -k / -a when the read has a single alignment), XN:i (ambiguous reference characters under the alignment), XM / XO / XG / NM, MD:Z and the per-read random seed (ZS:i of --show-rand-seed). seedMismatches = -N 0 / 1. aligned = false (empty list) when the read has no valid alignment. Single-end only. Compared field by field with the real bowtie2 2.5.2 (-p 1) on the frozen corpus of the R19b oracle (k / a, -N 1, --dpad, --gbar, --no-exact-upfront / --no-1mm-upfront).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `align_read_multi` |
| **Method ID** | `SequenceAssembler.AlignReadMulti` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns one read with the Bowtie 2 heuristic search and returns every SAM record Bowtie 2 2.5.2 reports for it, in SAM order. reportLimit = -k N (up to N alignments, the search stops at the N-th and the -M score tightening is off) or reportAll = -a (all alignments found, effort limits removed); with neither the default -M mode returns the single primary record. The records are ordered by descending score with equal-score streaks shuffled by the read's random stream (selectByScore); the first record is primary (flag 0 / 16), the others carry flag +256 and MAPQ 255. Per record: alignment score (AS:i), the score of the second-ranked alignment of the read (XS:i, the same on every record), MAPQ (BowtieMapq2 for the primary; 255 under -k / -a when the read has a single alignment), XN:i (ambiguous reference characters under the alignment), XM / XO / XG / NM, MD:Z and the per-read random seed (ZS:i of --show-rand-seed). seedMismatches = -N 0 / 1. aligned = false (empty list) when the read has no valid alignment. Single-end only. Compared field by field with the real bowtie2 2.5.2 (-p 1) on the frozen corpus of the R19b oracle (k / a, -N 1, --dpad, --gbar, --no-exact-upfront / --no-1mm-upfront).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2Multi.cs#L63](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2Multi.cs#L63)
- Algorithm: [Coverage Calculation](../../../algorithms/Assembly/Coverage_Calculation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence (one record). |
| `read` | string | Yes | Read sequence. |
| `includeReverseComplement` | boolean | No | Also align the read's reverse complement (default true; false = --norc). |
| `quality` | string | No | Optional FASTQ quality string of the read (same length). |
| `phredOffset` | integer | No | ASCII offset of quality: 33 (default) or 64. |
| `readName` | string | No | Read name for the per-read random seed (part before '/'). |
| `reportLimit` | integer | No | -k: report up to this many alignments (>= 1). Omit for the default -M mode. |
| `reportAll` | boolean | No | -a: report all alignments (overrides reportLimit). (default: false) |
| `seedMismatches` | integer | No | -N seed mismatches, 0 (default) or 1. |
| `dpad` | integer | No | --dpad (omit for 15). |
| `placementMode` | string | No | Placement model: 'end-to-end' (default) or 'local' (--local). |
| `readGapOpen` | integer | No | --rdg open penalty (default 5). |
| `readGapExtend` | integer | No | --rdg extension (default 3). |
| `refGapOpen` | integer | No | --rfg open penalty (default 5). |
| `refGapExtend` | integer | No | --rfg extension (default 3). |
| `maxMismatchPenalty` | integer | No | --mp maximum mismatch penalty (default 6). |
| `minMismatchPenalty` | integer | No | --mp minimum mismatch penalty (default 2). |
| `nPenalty` | integer | No | --np (default 1). |
| `gapBarrier` | integer | No | --gbar (default 4). |
| `matchBonus` | integer | No | --ma (local only; default 2). |
| `scoreMin` | string | No | --score-min function 'T,constant,coefficient'; omit for the mode default. |
| `nCeil` | string | No | --n-ceil function (see align_read); omit for L,0,0.15. |
| `ignoreQuals` | boolean | No | --ignore-quals (default false). |
| `seedLength` | integer | No | -L seed length 1..32 (omit for the preset). |
| `failStreak` | integer | No | -D (omit for the preset). |
| `reseeds` | integer | No | -R (omit for the preset). |
| `globalSeed` | integer | No | --seed global random seed (default 0). |
| `preset` | string | No | Bowtie 2 preset ('very-fast' .. 'very-sensitive', optionally with the -local suffix). |
| `seedInterval` | string | No | -i as a function 'T,constant,coefficient'. |
| `noForward` | boolean | No | --nofw (default false). |
| `exactUpFront` | boolean | No | false = --no-exact-upfront (default true). |
| `oneMismatchUpFront` | boolean | No | false = --no-1mm-upfront (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aligned` | boolean | false (empty list) when the read has no valid alignment |
| `alignments` | array | one record per reported alignment, SAM order (first = primary) |
| `alignments[].position` | integer | 0-based reference position of the first aligned base (SAM POS - 1) |
| `alignments[].referenceEnd` | integer | exclusive reference end |
| `alignments[].reverse` | boolean | aligned as the reverse complement (flag 16) |
| `alignments[].cigar` | string | SAM CIGAR |
| `alignments[].score` | integer | AS:i of this record |
| `alignments[].secondBestScore` | integer | XS:i: score of the second-ranked alignment of the read (same on every record; absent when only one alignment exists) |
| `alignments[].mapq` | integer | BowtieMapq2 for the primary record (255 under -k / -a when the read has one alignment), 255 for secondary records |
| `alignments[].matches` | integer | matching columns |
| `alignments[].isPrimary` | boolean | first record |
| `alignments[].samFlag` | integer | 0, 16, 256 or 272 |
| `alignments[].mismatches` | integer | XM:i |
| `alignments[].referenceNs` | integer | XN:i (R20c): ambiguous reference characters under the alignment |
| `alignments[].gapOpens` | integer | XO:i |
| `alignments[].gapExtensions` | integer | XG:i |
| `alignments[].editDistance` | integer | NM:i |
| `alignments[].mdZ` | string | MD:Z |
| `alignments[].readSeed` | integer | ZS:i of --show-rand-seed (Bowtie2ReadSeed) |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |
