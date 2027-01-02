# align_read

Places one read on a reference with the gapped Bowtie 2 model of calculate_coverage (the Bowtie 2 heuristic search by default since R21b; heuristic = false or placementMode 'exhaustive' selects the exhaustive DP within pigeonhole seed windows): the primary alignment with its 0-based reference position and exclusive end, strand, SAM CIGAR (S local mode, M, I = reference gap, D = read gap; reference orientation), Bowtie 2 alignment score, the score of the best alignment sharing no cell with it (secondBestScore, absent when none), the BowtieMapq2 mapping quality and the number of matching columns. aligned = false when no alignment reaches the minimum score. placementMode 'end-to-end' (default) or 'local' (soft clipping, --ma 2); the quality string sets the quality-aware mismatch penalty (--mp 6,2). R19b (F1356-F1359): seedMismatches (-N 0/1, half-and-half one-mismatch seeds), dpad (--dpad), exactUpFront / oneMismatchUpFront (false = --no-exact-upfront / --no-1mm-upfront), reportLimit (-k) and reportAll (-a) select the primary of a multi-report run (use align_read_multi for every record); the heuristic search equals the real bowtie2 2.5.2 on 17,000 single-end rows and 768 pairs of the R19b corpus. With heuristic = true the read is placed by the Bowtie 2 heuristic search instead (seed extension with the deterministic per-read RandomSource; secondBestScore is then the next alignment found, equal scores included). Reads (or mates) of 2000 or more bases take the checkpointed backtrace of Bowtie 2 (cminlen 2000, cpow2 4; square mini-fills, --tri for triangles). The heuristic options follow the Bowtie 2 command line: preset (--very-fast ... --very-sensitive-local), seedLength (-L), seedInterval (-i with the C / L / S / G function types), failStreak (-D), reseeds (-R), ignoreQuals (--ignore-quals), nCeil (--n-ceil), noForward (--nofw) and includeReverseComplement = false (--norc); the result was compared with the real bowtie2 2.5.2 on 5,100 FASTQ rows over 52 option sets (0 differences).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `align_read` |
| **Method ID** | `SequenceAssembler.AlignRead` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Places one read on a reference with the gapped Bowtie 2 model of calculate_coverage (the Bowtie 2 heuristic search by default since R21b; heuristic = false or placementMode 'exhaustive' selects the exhaustive DP within pigeonhole seed windows): the primary alignment with its 0-based reference position and exclusive end, strand, SAM CIGAR (S local mode, M, I = reference gap, D = read gap; reference orientation), Bowtie 2 alignment score, the score of the best alignment sharing no cell with it (secondBestScore, absent when none), the BowtieMapq2 mapping quality and the number of matching columns. aligned = false when no alignment reaches the minimum score. placementMode 'end-to-end' (default) or 'local' (soft clipping, --ma 2); the quality string sets the quality-aware mismatch penalty (--mp 6,2). R19b (F1356-F1359): seedMismatches (-N 0/1, half-and-half one-mismatch seeds), dpad (--dpad), exactUpFront / oneMismatchUpFront (false = --no-exact-upfront / --no-1mm-upfront), reportLimit (-k) and reportAll (-a) select the primary of a multi-report run (use align_read_multi for every record); the heuristic search equals the real bowtie2 2.5.2 on 17,000 single-end rows and 768 pairs of the R19b corpus. With heuristic = true the read is placed by the Bowtie 2 heuristic search instead (seed extension with the deterministic per-read RandomSource; secondBestScore is then the next alignment found, equal scores included). Reads (or mates) of 2000 or more bases take the checkpointed backtrace of Bowtie 2 (cminlen 2000, cpow2 4; square mini-fills, --tri for triangles). The heuristic options follow the Bowtie 2 command line: preset (--very-fast ... --very-sensitive-local), seedLength (-L), seedInterval (-i with the C / L / S / G function types), failStreak (-D), reseeds (-R), ignoreQuals (--ignore-quals), nCeil (--n-ceil), noForward (--nofw) and includeReverseComplement = false (--norc); the result was compared with the real bowtie2 2.5.2 on 5,100 FASTQ rows over 52 option sets (0 differences).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedPlacement.cs#L357](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedPlacement.cs#L357)
- Algorithm: [Coverage Calculation](../../../algorithms/Assembly/Coverage_Calculation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `read` | string | Yes | Read sequence. |
| `includeReverseComplement` | boolean | No | Also align the read's reverse complement (default true; false = Bowtie 2 --norc). (default: true) |
| `quality` | string | No | Optional FASTQ quality string of the read (same length) setting the mismatch penalty. (default: null) |
| `phredOffset` | integer | No | ASCII offset of quality: 33 (default) or 64; any value in [33, 126]. (default: 33) |
| `placementMode` | string | No | Placement model: 'end-to-end' (default) or 'local' (Bowtie 2 --local); 'exhaustive' / 'exhaustive-local' = the exhaustive model. (default: "end-to-end") |
| `readGapOpen` | integer | No | --rdg constant, read gap (deletion) open penalty (default 5; a gap of n columns costs open + n*extend). (default: 5) |
| `readGapExtend` | integer | No | --rdg linear term per deleted reference base (default 3). (default: 3) |
| `refGapOpen` | integer | No | --rfg constant, reference gap (insertion) open penalty (default 5). (default: 5) |
| `refGapExtend` | integer | No | --rfg linear term per inserted read base (default 3). (default: 3) |
| `maxMismatchPenalty` | integer | No | --mp maximum mismatch penalty (default 6). (default: 6) |
| `minMismatchPenalty` | integer | No | --mp minimum mismatch penalty (default 2). (default: 2) |
| `nPenalty` | integer | No | --np penalty of a column with an N (default 1). (default: 1) |
| `gapBarrier` | integer | No | --gbar, no gap within this many read positions of either read end (default 4, >= 1). (default: 4) |
| `matchBonus` | integer | No | --ma match bonus (local only; default 2). Omit for the mode default. (default: null) |
| `scoreMin` | string | No | --score-min function 'T[,constant[,coefficient]]' (omitted parts keep the mode default), e.g. 'L,-0.6,-0.6' (end-to-end default) or 'G,20,8' (local default); omit for the mode default. (default: null) |
| `nCeilFraction` | number | No | --n-ceil fraction of the read length (default 0.15). Omit for the default. (default: null) |
| `heuristic` | boolean | No | Use the Bowtie 2 heuristic search (exact/1-mismatch end-to-end hits, -L/-i seeds, -D/-R extension, deterministic RandomSource, AlnSetSumm second best) (default true since R21b); false = the exhaustive placement (pigeonhole-window DP, no heuristic parameters apply). Works for placementMode 'end-to-end' and 'local' (local: SSE local DP candidates with domination, soft trimming, -L 20 -i S,1,0.75, perfect = ma*length). (default: true) |
| `readName` | string | No | Read name for the per-read random seed (genRandSeed, the part before '/'); heuristic only. Omit or empty = "0", the ordinal bowtie2 gives an unnamed first read. (default: null) |
| `seedLength` | integer | No | -L seed length 1..32 (heuristic; omit for the mode preset: 22 end-to-end, 20 local). (default: null) |
| `failStreak` | integer | No | -D consecutive failed extensions before giving up (heuristic; omit for the preset value, 15 for the default sensitive preset; 0 is accepted as by Bowtie 2 and means the built-in 15). (default: null) |
| `reseeds` | integer | No | -R re-seed rounds (heuristic; omit for the preset value, 2 for the default sensitive preset; 0 = no multiseed round, only the exact and 1-mismatch searches align). (default: null) |
| `globalSeed` | integer | No | --seed global random seed (heuristic; default 0). (default: 0) |
| `seedIntervalCoefficient` | number | No | -i S,1,C coefficient of the seed interval (heuristic; omit for the mode preset: 1.15 end-to-end, 0.75 local). (default: null) |
| `nCeil` | string | No | --n-ceil function as bt2_search.cpp reads it: three tokens 'T,constant,coefficient' with T = C/L/S/G; with one or two tokens 'L,' is always prepended ('3' = L,3,0.15; '0,0.15' = L,0,0.15; 'C,5' = L,C,5 = constant 0 because the token C is not a number, coefficient 5); unspecified parts default to constant 0, coefficient 0.15; the N ceiling of a read of length x is min(trunc(max(0, c + k*g(x))), x). Overrides nCeilFraction; omit for L,0,nCeilFraction. |
| `ignoreQuals` | boolean | No | --ignore-quals: every mismatch costs the maximum mismatch penalty whatever the base quality (default false). (default: false) |
| `checkpointMinLength` | integer | No | --cp-min (cminlen, heuristic; default 2000): reads of at least this many bases use the checkpointed fill and the mini-fill backtrace (aligner_bt.cpp) instead of the full-matrix backtrace; int.MaxValue disables it. (default: 2000) |
| `checkpointPow2` | integer | No | --cp-ival (cpow2, heuristic; default 4): a checkpoint every 2^n diagonals / rows / columns, 1..16. (default: 4) |
| `checkpointTriangles` | boolean | No | --tri (doTri, heuristic; default false): triangular instead of square mini-fills in the checkpointed backtrace. (default: false) |
| `preset` | string | No | Bowtie 2 preset (heuristic): 'very-fast', 'fast', 'sensitive' (default), 'very-sensitive', each also with the '-local' suffix (--very-fast-local ...); a preset without the suffix is mapped to its -local form when placementMode is 'local' (as --very-fast --local). Sets -D, -R, -L and -i; explicit seedLength / failStreak / reseeds / seedInterval override it. (default: null) |
| `seedInterval` | string | No | -i as a Bowtie 2 function 'T,constant,coefficient' (T = C/L/S/G; missing parts keep the preset's values), e.g. 'C,6', 'L,3,0.1', 'S,1,0.5' (heuristic). Overrides seedIntervalCoefficient. (default: null) |
| `noForward` | boolean | No | --nofw (heuristic): do not align the forward strand of the read (includeReverseComplement = false is --norc). (default: false) |
| `seedMismatches` | integer | No | -N seed mismatches 0 (default) or 1 (heuristic): half-and-half one-mismatch seeds (Seed::oneMmSeeds). (default: 0) |
| `dpad` | integer | No | --dpad maximum gaps either side of the seed diagonal in the DP rectangle (heuristic; omit for 15). (default: null) |
| `reportLimit` | integer | No | -k report up to this many alignments (heuristic; the result is the primary alignment: -k switches the -M score tightening off and returns MAPQ 255 when no second alignment exists; use align_read_multi for all records). Omit for the default -M mode. (default: null) |
| `reportAll` | boolean | No | -a report all alignments (heuristic; the result is the primary alignment; see align_read_multi). (default: false) |
| `exactUpFront` | boolean | No | false = --no-exact-upfront (heuristic): skip the exact end-to-end sweep (default true). (default: true) |
| `oneMismatchUpFront` | boolean | No | false = --no-1mm-upfront (heuristic): skip the one-mismatch end-to-end search (default true). (default: true) |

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

## Change History

- **R16-WP4 (F1350-F1353)**: compared with the real bowtie2 2.5.2 on FASTQ reads; options `preset`, `seedInterval`, `noForward`; `failStreak` / `reseeds` default to the preset; `nCeil` follows `ARG_N_CEIL` (one or two tokens always get type L).
