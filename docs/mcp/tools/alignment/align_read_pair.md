# align_read_pair

Aligns a read pair with the Bowtie 2 paired-end heuristic: both mates are searched as anchors (shared RandomSource seeded with the xor of the two read seeds, seed interval +20 %, -D halved, one seed round), each anchor alignment triggers mate rescue in the -I/-X window (PairedEndPolicy::otherMate; --fr/--rf/--ff, --dovetail, --no-contain, --no-overlap), concordant pairs are chosen by summed score (ties shuffled with the random source) and both mates get the pair MAPQ (BowtieMapq2 on the best / second-best concordant pair score, perfect and minimum scores summed). kind = concordant (SAM flag 0x2, TLEN from the extreme coordinates, sign by the upstream mate), discordant (one unique alignment per mate that is not concordant) or unpaired (each mate on its own, --no-mixed suppresses them); null mates are unaligned; aligned = false when nothing aligns. XS = best unchosen alignment of the mate. placementMode 'end-to-end' (default) or 'local' (soft-clipped mates: SSE local DP candidates, concordance on the aligned extents, TLEN over the soft-clipped coordinates, the local pair MAPQ table); the DP tie-breaking inside a rectangle is deterministic (Bowtie 2 uses its random source). When one mate fails the N / score / length filter (more Ns than --n-ceil, a --local mate too short for the minimum score, length 1) the pair is searched with the single-read parameters (no 1.2 interval boost, no -D / -R halving, random source seeded by mate 1 only), the filtered mate is the opposite mate of extendSeedsPaired (no mate rescue, the anchor is reported unpaired) and the result is kind = unpaired with the other mate null; when both mates are filtered aligned = false.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `align_read_pair` |
| **Method ID** | `SequenceAssembler.AlignReadPair` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns a read pair with the Bowtie 2 paired-end heuristic: both mates are searched as anchors (shared RandomSource seeded with the xor of the two read seeds, seed interval +20 %, -D halved, one seed round), each anchor alignment triggers mate rescue in the -I/-X window (PairedEndPolicy::otherMate; --fr/--rf/--ff, --dovetail, --no-contain, --no-overlap), concordant pairs are chosen by summed score (ties shuffled with the random source) and both mates get the pair MAPQ (BowtieMapq2 on the best / second-best concordant pair score, perfect and minimum scores summed). kind = concordant (SAM flag 0x2, TLEN from the extreme coordinates, sign by the upstream mate), discordant (one unique alignment per mate that is not concordant) or unpaired (each mate on its own, --no-mixed suppresses them); null mates are unaligned; aligned = false when nothing aligns. XS = best unchosen alignment of the mate. placementMode 'end-to-end' (default) or 'local' (soft-clipped mates: SSE local DP candidates, concordance on the aligned extents, TLEN over the soft-clipped coordinates, the local pair MAPQ table); the DP tie-breaking inside a rectangle is deterministic (Bowtie 2 uses its random source). When one mate fails the N / score / length filter (more Ns than --n-ceil, a --local mate too short for the minimum score, length 1) the pair is searched with the single-read parameters (no 1.2 interval boost, no -D / -R halving, random source seeded by mate 1 only), the filtered mate is the opposite mate of extendSeedsPaired (no mate rescue, the anchor is reported unpaired) and the result is kind = unpaired with the other mate null; when both mates are filtered aligned = false.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2Paired.cs#L482](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2Paired.cs#L482)
- Algorithm: [Coverage Calculation](../../../algorithms/Assembly/Coverage_Calculation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `read1` | string | Yes | Mate 1 as sequenced. |
| `read2` | string | Yes | Mate 2 as sequenced. |
| `name1` | string | No | Name of mate 1 (read seed; part before '/'). (default: "") |
| `name2` | string | No | Name of mate 2. (default: "") |
| `quality1` | string | No | Phred+33 qualities of mate 1 (same length) or omit. (default: null) |
| `quality2` | string | No | Phred+33 qualities of mate 2 or omit. (default: null) |
| `minFragment` | integer | No | -I minimum fragment length (default 0). (default: 0) |
| `maxFragment` | integer | No | -X maximum fragment length (default 500). (default: 500) |
| `orientation` | string | No | Mate orientation 'fr' (default), 'rf', 'ff' or 'rr'. (default: "fr") |
| `dovetail` | boolean | No | --dovetail (default false). (default: false) |
| `contain` | boolean | No | false = --no-contain (default true). (default: true) |
| `overlap` | boolean | No | false = --no-overlap (default true). (default: true) |
| `mixed` | boolean | No | false = --no-mixed: no unpaired mate alignments (default true). (default: true) |
| `discordant` | boolean | No | false = --no-discordant (default true). (default: true) |
| `seedLength` | integer | No | -L seed length 1..32 (omit for the mode preset: 22 end-to-end, 20 local). (default: null) |
| `failStreak` | integer | No | -D (default 15; halved for pairs). (default: 15) |
| `reseeds` | integer | No | -R re-seed rounds (default 2; halved, rounded up, for pairs). (default: 2) |
| `globalSeed` | integer | No | --seed global random seed (default 0). (default: 0) |
| `placementMode` | string | No | Placement model: 'end-to-end' (default) or 'local' (Bowtie 2 --local: soft-clipped mates, --ma 2, --score-min G,20,8, TLEN over the soft-clipped coordinates). (default: "end-to-end") |
| `seedIntervalCoefficient` | number | No | -i S,1,C coefficient of the seed interval (omit for the mode preset: 1.15 end-to-end, 0.75 local). (default: null) |
| `checkpointMinLength` | integer | No | --cp-min (cminlen, heuristic; default 2000): reads of at least this many bases use the checkpointed fill and the mini-fill backtrace (aligner_bt.cpp) instead of the full-matrix backtrace; int.MaxValue disables it. (default: 2000) |
| `checkpointPow2` | integer | No | --cp-ival (cpow2, heuristic; default 4): a checkpoint every 2^n diagonals / rows / columns, 1..16. (default: 4) |
| `checkpointTriangles` | boolean | No | --tri (doTri, heuristic; default false): triangular instead of square mini-fills in the checkpointed backtrace. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aligned` | boolean | false when neither a pair nor any mate aligns |
| `kind` | string | concordant, discordant or unpaired |
| `mate1`, `mate2` | object | position, referenceEnd, reverse, cigar, score, secondBestScore (XS), mapq, templateLength (TLEN), samFlag; null when the mate is unaligned |
| `pairScore` | integer | sum of the mate scores (concordant / discordant) |
| `secondBestPairScore` | integer | second-best concordant pair score (the MAPQ input) |

## Errors

| Error | Cause |
|-------|-------|
| `ArgumentException` | null sequence, unknown orientation, `-I` > `-X`, `-L` outside [1, 32], seed outside [0, 4294967295] |

## Change History

- **R4-WP10**: new tool (Bowtie 2 paired-end heuristic).
