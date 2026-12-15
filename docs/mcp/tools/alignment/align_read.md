# align_read

Places one read on a reference with the gapped Bowtie 2 model of calculate_coverage (exhaustive DP within pigeonhole seed windows): the primary alignment with its 0-based reference position and exclusive end, strand, SAM CIGAR (S local mode, M, I = reference gap, D = read gap; reference orientation), Bowtie 2 alignment score, the score of the best alignment sharing no cell with it (secondBestScore, absent when none), the BowtieMapq2 mapping quality and the number of matching columns. aligned = false when no alignment reaches the minimum score. placementMode 'end-to-end' (default) or 'local' (soft clipping, --ma 2); the quality string sets the quality-aware mismatch penalty (--mp 6,2). With heuristic = true the read is placed by the Bowtie 2 heuristic search instead (seed extension with the deterministic per-read RandomSource; secondBestScore is then the next alignment found, equal scores included).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `align_read` |
| **Method ID** | `SequenceAssembler.AlignRead` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Places one read on a reference with the gapped Bowtie 2 model of calculate_coverage (exhaustive DP within pigeonhole seed windows): the primary alignment with its 0-based reference position and exclusive end, strand, SAM CIGAR (S local mode, M, I = reference gap, D = read gap; reference orientation), Bowtie 2 alignment score, the score of the best alignment sharing no cell with it (secondBestScore, absent when none), the BowtieMapq2 mapping quality and the number of matching columns. aligned = false when no alignment reaches the minimum score. placementMode 'end-to-end' (default) or 'local' (soft clipping, --ma 2); the quality string sets the quality-aware mismatch penalty (--mp 6,2). With heuristic = true the read is placed by the Bowtie 2 heuristic search instead (seed extension with the deterministic per-read RandomSource; secondBestScore is then the next alignment found, equal scores included).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedPlacement.cs#L273](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedPlacement.cs#L273)
- Algorithm: [Coverage Calculation](../../../algorithms/Assembly/Coverage_Calculation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `read` | string | Yes | Read sequence. |
| `includeReverseComplement` | boolean | No | Also align the read's reverse complement (default true; false = Bowtie 2 --norc). (default: true) |
| `quality` | string | No | Optional FASTQ quality string of the read (same length) setting the mismatch penalty. (default: null) |
| `phredOffset` | integer | No | ASCII offset of quality: 33 (default) or 64; any value in [33, 126]. (default: 33) |
| `placementMode` | string | No | Placement model: 'end-to-end' (default) or 'local' (Bowtie 2 --local). (default: "end-to-end") |
| `readGapOpen` | integer | No | --rdg constant, read gap (deletion) open penalty (default 5; a gap of n columns costs open + n*extend). (default: 5) |
| `readGapExtend` | integer | No | --rdg linear term per deleted reference base (default 3). (default: 3) |
| `refGapOpen` | integer | No | --rfg constant, reference gap (insertion) open penalty (default 5). (default: 5) |
| `refGapExtend` | integer | No | --rfg linear term per inserted read base (default 3). (default: 3) |
| `maxMismatchPenalty` | integer | No | --mp maximum mismatch penalty (default 6). (default: 6) |
| `minMismatchPenalty` | integer | No | --mp minimum mismatch penalty (default 2). (default: 2) |
| `nPenalty` | integer | No | --np penalty of a column with an N (default 1). (default: 1) |
| `gapBarrier` | integer | No | --gbar, no gap within this many read positions of either read end (default 4, >= 1). (default: 4) |
| `matchBonus` | integer | No | --ma match bonus (local only; default 2). Omit for the mode default. (default: null) |
| `scoreMin` | string | No | --score-min function 'T,constant,coefficient', e.g. 'L,-0.6,-0.6' (end-to-end default) or 'G,20,8' (local default); omit for the mode default. (default: null) |
| `nCeilFraction` | number | No | --n-ceil fraction of the read length (default 0.15). Omit for the default. (default: null) |
| `heuristic` | boolean | No | Use the Bowtie 2 heuristic search (exact/1-mismatch end-to-end hits, -L/-i seeds, -D/-R extension, deterministic RandomSource, AlnSetSumm second best) instead of the exhaustive placement (default false). Works for placementMode 'end-to-end' and 'local' (local: SSE local DP candidates with domination, soft trimming, -L 20 -i S,1,0.75, perfect = ma*length). (default: false) |
| `readName` | string | No | Read name for the per-read random seed (genRandSeed, the part before '/'); heuristic only (default empty). (default: null) |
| `seedLength` | integer | No | -L seed length 1..32 (heuristic; omit for the mode preset: 22 end-to-end, 20 local). (default: null) |
| `failStreak` | integer | No | -D consecutive failed extensions before giving up (heuristic; default 15). (default: 15) |
| `reseeds` | integer | No | -R re-seed rounds (heuristic; default 2). (default: 2) |
| `globalSeed` | integer | No | --seed global random seed (heuristic; default 0). (default: 0) |
| `seedIntervalCoefficient` | number | No | -i S,1,C coefficient of the seed interval (heuristic; omit for the mode preset: 1.15 end-to-end, 0.75 local). (default: null) |
| `nCeil` | string | No | --n-ceil function (Bowtie 2 forms): 'T,constant,coefficient' with T = C/L/S/G, or '0,0.15' / '3' (L is prepended when the first token is not a letter; unspecified parts default to constant 0, coefficient 0.15); the N ceiling of a read of length x is min(trunc(max(0, c + k*g(x))), x). Overrides nCeilFraction; omit for L,0,nCeilFraction. |
| `ignoreQuals` | boolean | No | --ignore-quals: every mismatch costs the maximum mismatch penalty whatever the base quality (default false). (default: false) |
| `checkpointMinLength` | integer | No | --cp-min (cminlen, heuristic; default 2000): reads of at least this many bases use the checkpointed fill and the mini-fill backtrace (aligner_bt.cpp) instead of the full-matrix backtrace; int.MaxValue disables it. (default: 2000) |
| `checkpointPow2` | integer | No | --cp-ival (cpow2, heuristic; default 4): a checkpoint every 2^n diagonals / rows / columns, 1..16. (default: 4) |
| `checkpointTriangles` | boolean | No | --tri (doTri, heuristic; default false): triangular instead of square mini-fills in the checkpointed backtrace. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aligned` | boolean | see the tool description |
| `position` | integer | see the tool description |
| `referenceEnd` | integer | see the tool description |
| `reverse` | boolean | see the tool description |
| `cigar` | string | see the tool description |
| `score` | integer | see the tool description |
| `secondBestScore` | integer | see the tool description |
| `mapq` | integer | see the tool description |
| `matches` | integer | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- Bowtie 2 `scoring.h`, `bt2_search.cpp`, `unique.h` (BowtieMapq2); oracle `tools/review/oracles/B10/cover_oracle.py`, `gapped_cover_oracle.py`.
