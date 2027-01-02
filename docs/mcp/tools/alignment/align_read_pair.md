# align_read_pair

Aligns a read pair with the Bowtie 2 paired-end heuristic: both mates are searched as anchors (shared RandomSource seeded with the xor of the two read seeds, seed interval +20 %, -D halved, one seed round), each anchor alignment triggers mate rescue in the -I/-X window (PairedEndPolicy::otherMate; --fr/--rf/--ff, --dovetail, --no-contain, --no-overlap), concordant pairs are chosen by summed score (ties shuffled with the random source) and both mates get the pair MAPQ (BowtieMapq2 on the best / second-best concordant pair score, perfect and minimum scores summed). kind = concordant (SAM flag 0x2, TLEN from the extreme coordinates, sign by the upstream mate), discordant (one unique alignment per mate that is not concordant) or unpaired (each mate on its own, --no-mixed suppresses them); null mates are unaligned; aligned = false when nothing aligns. XS = best unchosen alignment of the mate for a concordant / discordant pair; a mate reported as unpaired inside a pair (YT:Z:UP) carries no XS (null) although its MAPQ uses the second-best score, and when both mates are reported unpaired each flag carries the mate-reverse bit 0x20 (SAM 97 / 145 / 81 / 161) as the real binary writes them. placementMode 'end-to-end' (default) or 'local' (soft-clipped mates: SSE local DP candidates, concordance on the aligned extents, TLEN over the soft-clipped coordinates, the local pair MAPQ table); the DP tie-breaking inside a rectangle is deterministic (Bowtie 2 uses its random source). When one mate fails the N / score / length filter (more Ns than --n-ceil, a --local mate too short for the minimum score, length 1) the pair is searched with the single-read parameters (no 1.2 interval boost, no -D / -R halving, random source seeded by mate 1 only), the filtered mate is the opposite mate of extendSeedsPaired (no mate rescue, the anchor is reported unpaired) and the result is kind = unpaired with the other mate null; when both mates are filtered aligned = false. Reads (or mates) of 2000 or more bases take the checkpointed backtrace of Bowtie 2 (cminlen 2000, cpow2 4; square mini-fills, --tri for triangles). Presets, -i function types, --ignore-quals, --mp, --np, --n-ceil, -I/-X, --fr/--rf/--ff, --no-mixed, --no-discordant, --dovetail, --no-contain, --no-overlap and --local were compared with the real bowtie2 2.5.2 on 2,112 FASTQ pairs over 22 option sets (0 differences). When the mate listed first has no seed hit in a round, the second mate gets no seeds in that round (bt2_search.cpp `done[mate] = true; break;`), exactly as the real binary. R20c: reportLimit (-k) / reportAll (-a) return every SAM record of the pair in records (concordant pairs ordered by summed score with ties shuffled, mate 1 then mate 2 per pair, 0x100 and MAPQ 255 on the non-primary ones; without a concordant pair the discordant pair or all unpaired records of mate 1 followed by those of mate 2); noForward / noReverse = --nofw / --norc applied per mate through its orientation; seedMismatches = -N. Compared field by field (FLAG, POS, MAPQ, CIGAR, PNEXT, TLEN, AS, XS, YS, XN, XM, XO, XG, NM, MD, ZS, YT) with real bowtie2 2.5.2 on the frozen R20c corpus.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `align_read_pair` |
| **Method ID** | `SequenceAssembler.AlignReadPair` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns a read pair with the Bowtie 2 paired-end heuristic: both mates are searched as anchors (shared RandomSource seeded with the xor of the two read seeds, seed interval +20 %, -D halved, one seed round), each anchor alignment triggers mate rescue in the -I/-X window (PairedEndPolicy::otherMate; --fr/--rf/--ff, --dovetail, --no-contain, --no-overlap), concordant pairs are chosen by summed score (ties shuffled with the random source) and both mates get the pair MAPQ (BowtieMapq2 on the best / second-best concordant pair score, perfect and minimum scores summed). kind = concordant (SAM flag 0x2, TLEN from the extreme coordinates, sign by the upstream mate), discordant (one unique alignment per mate that is not concordant) or unpaired (each mate on its own, --no-mixed suppresses them); null mates are unaligned; aligned = false when nothing aligns. XS = best unchosen alignment of the mate for a concordant / discordant pair; a mate reported as unpaired inside a pair (YT:Z:UP) carries no XS (null) although its MAPQ uses the second-best score, and when both mates are reported unpaired each flag carries the mate-reverse bit 0x20 (SAM 97 / 145 / 81 / 161) as the real binary writes them. placementMode 'end-to-end' (default) or 'local' (soft-clipped mates: SSE local DP candidates, concordance on the aligned extents, TLEN over the soft-clipped coordinates, the local pair MAPQ table); the DP tie-breaking inside a rectangle is deterministic (Bowtie 2 uses its random source). When one mate fails the N / score / length filter (more Ns than --n-ceil, a --local mate too short for the minimum score, length 1) the pair is searched with the single-read parameters (no 1.2 interval boost, no -D / -R halving, random source seeded by mate 1 only), the filtered mate is the opposite mate of extendSeedsPaired (no mate rescue, the anchor is reported unpaired) and the result is kind = unpaired with the other mate null; when both mates are filtered aligned = false. Reads (or mates) of 2000 or more bases take the checkpointed backtrace of Bowtie 2 (cminlen 2000, cpow2 4; square mini-fills, --tri for triangles). Presets, -i function types, --ignore-quals, --mp, --np, --n-ceil, -I/-X, --fr/--rf/--ff, --no-mixed, --no-discordant, --dovetail, --no-contain, --no-overlap and --local were compared with the real bowtie2 2.5.2 on 2,112 FASTQ pairs over 22 option sets (0 differences). When the mate listed first has no seed hit in a round, the second mate gets no seeds in that round (bt2_search.cpp `done[mate] = true; break;`), exactly as the real binary. R20c: reportLimit (-k) / reportAll (-a) return every SAM record of the pair in records (concordant pairs ordered by summed score with ties shuffled, mate 1 then mate 2 per pair, 0x100 and MAPQ 255 on the non-primary ones; without a concordant pair the discordant pair or all unpaired records of mate 1 followed by those of mate 2); noForward / noReverse = --nofw / --norc applied per mate through its orientation; seedMismatches = -N. Compared field by field (FLAG, POS, MAPQ, CIGAR, PNEXT, TLEN, AS, XS, YS, XN, XM, XO, XG, NM, MD, ZS, YT) with real bowtie2 2.5.2 on the frozen R20c corpus.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2Paired.cs#L496](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2Paired.cs#L496)
- Algorithm: [Coverage Calculation](../../../algorithms/Assembly/Coverage_Calculation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `read1` | string | Yes | Mate 1 as sequenced. |
| `read2` | string | Yes | Mate 2 as sequenced. |
| `name1` | string | No | Name of mate 1 (read seed; part before '/'); empty = "0", as bowtie2 names the mates of an unnamed first pair. (default: "") |
| `name2` | string | No | Name of mate 2; empty = "0". (default: "") |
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
| `failStreak` | integer | No | -D (omit for the preset value, 15 for the default sensitive preset; 0 = the built-in 15, as Bowtie 2; halved for pairs). (default: null) |
| `reseeds` | integer | No | -R re-seed rounds (omit for the preset value, 2 for the default; halved, rounded up, for pairs; 0 = no multiseed round). (default: null) |
| `globalSeed` | integer | No | --seed global random seed (default 0). (default: 0) |
| `placementMode` | string | No | Placement model: 'end-to-end' (default) or 'local' (Bowtie 2 --local: soft-clipped mates, --ma 2, --score-min G,20,8, TLEN over the soft-clipped coordinates). (default: "end-to-end") |
| `seedIntervalCoefficient` | number | No | -i S,1,C coefficient of the seed interval (omit for the mode preset: 1.15 end-to-end, 0.75 local). (default: null) |
| `checkpointMinLength` | integer | No | --cp-min (cminlen, heuristic; default 2000): reads of at least this many bases use the checkpointed fill and the mini-fill backtrace (aligner_bt.cpp) instead of the full-matrix backtrace; int.MaxValue disables it. (default: 2000) |
| `checkpointPow2` | integer | No | --cp-ival (cpow2, heuristic; default 4): a checkpoint every 2^n diagonals / rows / columns, 1..16. (default: 4) |
| `checkpointTriangles` | boolean | No | --tri (doTri, heuristic; default false): triangular instead of square mini-fills in the checkpointed backtrace. (default: false) |
| `preset` | string | No | Bowtie 2 preset: 'very-fast', 'fast', 'sensitive' (default), 'very-sensitive', each also with the '-local' suffix; without the suffix it follows placementMode. Sets -D, -R, -L, -i; explicit seedLength / failStreak / reseeds / seedInterval override it. (default: null) |
| `seedInterval` | string | No | -i as a Bowtie 2 function 'T,constant,coefficient' (T = C/L/S/G; missing parts keep the preset's values), e.g. 'C,6' or 'S,1,0.5'. Overrides seedIntervalCoefficient. (default: null) |
| `ignoreQuals` | boolean | No | --ignore-quals: every mismatch costs the maximum mismatch penalty whatever the base quality (default false). (default: false) |
| `maxMismatchPenalty` | integer | No | --mp maximum mismatch penalty (default 6). (default: 6) |
| `minMismatchPenalty` | integer | No | --mp minimum mismatch penalty (default 2). (default: 2) |
| `nPenalty` | integer | No | --np penalty of a column with an N (default 1). (default: 1) |
| `nCeil` | string | No | --n-ceil function (Bowtie 2 forms, see align_read); omit for L,0,0.15. (default: null) |
| `reportLimit` | integer | No | -k: report up to this many alignments per pair (>= 1): concordant pairs (or, without one, each mate's alignments) as records. Omit for the default -M mode. (default: null) |
| `reportAll` | boolean | No | -a: report all alignments (overrides reportLimit). (default: false) |
| `noForward` | boolean | No | --nofw: do not align the forward version of the reads; for a pair it is applied to each mate through its orientation (mate 1 forward in --fr: --nofw skips mate 1's forward strand and mate 2's reverse strand). (default: false) |
| `noReverse` | boolean | No | --norc: do not align the reverse-complement version of the reads (applied to each mate through its orientation). (default: false) |
| `seedMismatches` | integer | No | -N seed mismatches, 0 (default) or 1. (default: 0) |
| `readGapOpen` | integer | No | --rdg constant, read gap (deletion) open penalty (default 5). |
| `readGapExtend` | integer | No | --rdg linear term per deleted reference base (default 3). |
| `refGapOpen` | integer | No | --rfg constant, reference gap (insertion) open penalty (default 5). |
| `refGapExtend` | integer | No | --rfg linear term per inserted read base (default 3). |
| `matchBonus` | integer | No | --ma match bonus (local only; default 2). Omit for the mode default. |
| `scoreMin` | string | No | --score-min function (see align_read); omit for the mode default. |
| `gapBarrier` | integer | No | --gbar: gap-free columns at each read end (default 4, >= 1). |
| `dpad` | integer | No | --dpad: extra reference columns of the DP rectangle (omit for the default 15). |
| `exactUpFront` | boolean | No | false = --no-exact-upfront (default true). |
| `oneMismatchUpFront` | boolean | No | false = --no-1mm-upfront (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aligned` | boolean | false when neither a pair nor any mate aligns |
| `kind` | string | concordant, discordant or unpaired |
| `mate1`, `mate2` | object | position, referenceEnd, reverse, cigar, score, secondBestScore (XS; null for a mate reported unpaired inside a pair), mapq, templateLength (TLEN), samFlag; null when the mate is unaligned |
| `pairScore` | integer | sum of the mate scores (concordant / discordant) |
| `secondBestPairScore` | integer | second-best concordant pair score (the MAPQ input) |
| `records[]` | object | with reportLimit / reportAll: every SAM record in output order: mate, position, referenceEnd, reverse, cigar, score (AS), secondBestScore (XS), mateScore (YS), mapq (255 on non-primary records and on a primary without second best), templateLength, samFlag (+256 non-primary), matePosition (PNEXT - 1), kind (concordant / discordant / unpaired = CP / DP / UP), isPrimary, mismatches, gapOpens, gapExtensions, editDistance, mdZ, referenceNs (XN), readSeed (ZS); mate1 / mate2 are the primary records |

## Errors

| Error | Cause |
|-------|-------|
| `ArgumentException` | null sequence, unknown orientation, `-I` > `-X`, `-L` outside [1, 32], seed outside [0, 4294967295] |

## Change History

- **R4-WP10**: new tool (Bowtie 2 paired-end heuristic).
- **R16-WP4 (F1350-F1353)**: compared with the real bowtie2 2.5.2 on FASTQ pairs; options `preset`, `seedInterval`, `ignoreQuals`, `maxMismatchPenalty`, `minMismatchPenalty`, `nPenalty`, `nCeil`; `failStreak` / `reseeds` default to the preset; unpaired mates carry no XS and the mate-reverse flag bit when both mates are reported; no seeds for the second mate of a round when the first mate has no seed hit.
- **R20c (F1900-F1939)**: `reportLimit` / `reportAll` (paired -k / -a, `records`), `noForward` / `noReverse` (--nofw / --norc per mate), `seedMismatches` (-N); XN:i; compared with the real bowtie2 2.5.2 on pairs over repeat families (>= 200 pair rows per feature).
