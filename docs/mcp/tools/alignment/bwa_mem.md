# bwa_mem

Aligns reads to reference sequences as `bwa mem` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, NM, MD, AS, XS, SA, XA, supplementary and secondary records; give reads2 for paired-end mode (insert-size estimate mem_pestat, mate rescue mem_matesw, pairing mem_pair, pair MAPQ and flags, MC, TLEN). readType selects the -x presets pacbio, ont2d or intractg. Every record line was compared unchanged with the real binary on the frozen corpora (11,000 single reads, 300 long reads, 3,600 pairs; several option sets). No ALT contigs, no -p smart pairing. The index is built in memory on every call: intended for references up to a few megabases.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bwa_mem` |
| **Method ID** | `BwaMemIndex.AlignSingleEnd` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns reads to reference sequences as `bwa mem` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, NM, MD, AS, XS, SA, XA, supplementary and secondary records; give reads2 for paired-end mode (insert-size estimate mem_pestat, mate rescue mem_matesw, pairing mem_pair, pair MAPQ and flags, MC, TLEN). readType selects the -x presets pacbio, ont2d or intractg. Every record line was compared unchanged with the real binary on the frozen corpora (11,000 single reads, 300 long reads, 3,600 pairs; several option sets). No ALT contigs, no -p smart pairing. The index is built in memory on every call: intended for references up to a few megabases.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BwaMemSam.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BwaMemSam.cs)
- Algorithm: [BWA-MEM](../../../algorithms/Alignment/BWA_MEM.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceNames` | array | Yes | Reference names (SN), one per sequence. |
| `referenceSequences` | array | Yes | Reference sequences. |
| `reads` | array | Yes | Reads (mate 1 when reads2 is given). |
| `reads2` | array | No | Mate 2 of each read (paired-end mode); omit for single-end. |
| `readNames` | array | No | Read names (a trailing /digit is removed); default read1, read2, ... |
| `qualities` | array | No | Phred+33 qualities of the reads; omit for FASTA input (QUAL *). |
| `qualities2` | array | No | Phred+33 qualities of reads2. |
| `readType` | string | No | -x read type: omit, 'pacbio', 'ont2d' or 'intractg'. |
| `matchScore` | integer | No | -A match score; scales -B -T -O -E -d -L -U (ignored with readType). Default 1. (default: 1) |
| `allAlignments` | boolean | No | -a: also output secondary alignments as records. (default: false) |
| `softClipSupplementary` | boolean | No | -Y: soft clipping for supplementary alignments (default hard clipping). |
| `markSplitAsSecondary` | boolean | No | -M: mark shorter split hits as secondary. (default: false) |
| `primaryIsLeftmost` | boolean | No | -5: the split alignment with the smallest read coordinate is primary. (default: false) |
| `noRescue` | boolean | No | -S: skip mate rescue. (default: false) |
| `noPairing` | boolean | No | -P: skip pairing. (default: false) |
| `minScore` | integer | No | -T minimum score to output (omit for 30 times the match score). |
| `insertMean` | number | No | -I mean insert size (FR); omit to estimate it from the reads. |
| `insertStandardDeviation` | number | No | -I standard deviation (10 % of the mean if omitted). |
| `batchBases` | integer | No | -K bases per batch for the insert-size estimate (default 10000000). |
| `readGroupLine` | string | No | -R read group header line, e.g. '@RG\tID:x'. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `header` | array | `@SQ` lines (`AH:*` for ALT contigs), the `headerLines` and the `@RG` line; no `@PG`. |
| `records` | array | One object per SAM record in bwa order: readIndex, mate (0 single end or a single read with smartPairing, 1 / 2), flag, referenceName, position, mapq, cigar, mateReferenceName, matePosition, templateLength, sequence, quality, editDistance, mismatchString, alignmentScore, suboptimalScore, sam (the whole line). |
| `insertSizes` | array or null | Paired end: per batch the four orientations with failed, low, high, mean, standardDeviation. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Read names of a pair differ, quality length differs from the sequence, empty read, per-read arrays of a different length, unknown readType, indexPrefix together with in-memory reference arguments, smartPairing with reads2 or without readNames, or unreadable / inconsistent index files |

## Examples

### Unaligned read

**Input**

```json
{"referenceNames": ["r"], "referenceSequences": ["ACGTTGCAGGATCCAGTACGATTTACGCAGGACTAGCATCAG"], "reads": ["ACGTACGTNN"]}
```

**Output**

```json
{"header": ["@SQ\tSN:r\tLN:42"], "records": [{"readIndex": 0, "mate": 0, "flag": 4, "referenceName": "*", "position": 0, "mapq": 0, "cigar": "*", "mateReferenceName": "*", "matePosition": 0, "templateLength": 0, "sequence": "ACGTACGTNN", "quality": "*", "alignmentScore": 0, "suboptimalScore": 0, "sam": "read1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTNN\t*\tAS:i:0\tXS:i:0"}]}
```
