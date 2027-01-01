# sga_preprocess

sga preprocess (SGA 0.10.15): upper-cases reads, cuts an adapter (-r/-c), permutes or discards ambiguous bases, converts Phred+64, then optionally hard clips, quality trims (-q, needs qualities), quality filters, dust filters and GC filters, runs the primer check (on by default), drops reads shorter than minLength, samples (-s) and appends a suffix. peMode 0 = single reads; 1 = reads paired with mateReads; 2 = reads interleaved. In the paired modes a pair is returned (interleaved) when both halves pass, otherwise the passing half is in the orphan lists (--pe-orphans). Survivors are in input order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_preprocess` |
| **Method ID** | `SequenceAssembler.SgaPreprocess` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga preprocess (SGA 0.10.15): upper-cases reads, cuts an adapter (-r/-c), permutes or discards ambiguous bases, converts Phred+64, then optionally hard clips, quality trims (-q, needs qualities), quality filters, dust filters and GC filters, runs the primer check (on by default), drops reads shorter than minLength, samples (-s) and appends a suffix. peMode 0 = single reads; 1 = reads paired with mateReads; 2 = reads interleaved. In the paired modes a pair is returned (interleaved) when both halves pass, otherwise the passing half is in the orphan lists (--pe-orphans). Survivors are in input order.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaOverlap.cs#L100](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaOverlap.cs#L100)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Input sequence reads (first reads of the pairs for peMode 1; interleaved pairs for peMode 2). |
| `qualities` | array | No | Quality strings, one per read (needed by qualityTrim / qualityFilter); Phred+33, or Phred+64 with phred64; default none. |
| `readIds` | array | No | Read identifiers, one per read; default r0, r1, ... (equal mate identifiers get /1 and /2). |
| `minLength` | integer | No | -m/--min-length (default 40). (default: 40) |
| `primerCheck` | boolean | No | Primer check (default true); false = --no-primer-check. (default: true) |
| `dustFilter` | boolean | No | --dust (default off). (default: false) |
| `dustThreshold` | number | No | --dust-threshold (default none = 4.0 when dustFilter): a dust score at or above it drops the read. As in sga, giving it switches the dust filter on, with or without dustFilter. |
| `qualityTrim` | integer | No | -q/--quality-trim (default 0 = off). (default: 0) |
| `qualityFilter` | integer | No | -f/--quality-filter: drop a read with more bases of Phred <= 3 than this (default -1 = off). (default: -1) |
| `hardClip` | integer | No | -h/--hard-clip (default 0 = off). (default: 0) |
| `peMode` | integer | No | -p/--pe-mode: 0 (default), 1 (reads + mateReads) or 2 (interleaved). (default: 0) |
| `mateReads` | array | No | Second reads of the pairs (peMode 1 only). |
| `mateQualities` | array | No | Quality strings of mateReads. |
| `mateReadIds` | array | No | Identifiers of mateReads; default r0, r1, ... |
| `phred64` | boolean | No | --phred64: input qualities are Phred+64 and are converted to Phred+33. (default: false) |
| `discardQuality` | boolean | No | --discard-quality: no qualities in the output. (default: false) |
| `permuteAmbiguous` | boolean | No | --permute-ambiguous: replace ambiguity codes by a random base (glibc rand) instead of dropping the read. (default: false) |
| `adapterForward` | string | No | -r/--remove-adapter-fwd: first exact occurrence is cut out (needs adapterReverse). |
| `adapterReverse` | string | No | -c/--remove-adapter-rev: searched when adapterForward is absent. |
| `minGc` | number | No | --min-gc: minimum G+C fraction (default none). |
| `maxGc` | number | No | --max-gc: maximum G+C fraction (default none). |
| `sampleFraction` | number | No | -s/--sample: keep a passing read or pair with this probability (default 1 = all). (default: 1.0) |
| `seed` | integer | No | --seed of the C rand() for permuteAmbiguous / sampleFraction; 0 (default) = current time, as SGA. (default: 0) |
| `suffix` | string | No | --suffix appended to read identifiers (paired modes: only to pairs with equal identifiers). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `readIds` | array | identifiers of the surviving reads, input order (pairs interleaved in the paired modes) |
| `reads` | array | their sequences (upper case, clipped / trimmed) |
| `qualities` | array | their quality strings, Phred+33 (null without qualities or with discardQuality) |
| `discarded` | integer | number of reads in neither output |
| `orphanIds` | array | paired modes: identifiers of the reads whose mate failed |
| `orphans` | array | paired modes: their sequences |
| `orphanQualities` | array | paired modes: their quality strings |
| `mismatchedPairReads` | integer | paired modes: reads in pairs whose identifiers are not /1,/2, A,B or f,r |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- SGA `preprocess.cpp`, `PrimerScreen.cpp`, `Util.cpp`, `SeqReader.cpp`; oracles `tools/review/oracles/B10/sga_preprocess_real_oracle.py`, `sga_preprocess_options_real_oracle.py` (apt sga 0.10.15).
