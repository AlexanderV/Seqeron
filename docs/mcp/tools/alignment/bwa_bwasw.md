# bwa_bwasw

Aligns long reads or contigs to reference sequences as `bwa bwasw` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, AS, XS, XF, XE, NM, XN, XT, split (chimeric) hits; give reads2 for paired-end mode (insert-size estimate, Smith-Waterman mate rescue). Every record line was compared unchanged with the real binary. Reference and reads can be given inline or as files (referenceFasta, readsFile, reads2File: FASTA or FASTQ, plain or gzip). The header has no @PG line, as bwa bwasw writes none. Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bwa_bwasw` |
| **Method ID** | `BwaMemIndex.AlignBwaSw` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns long reads or contigs to reference sequences as `bwa bwasw` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, AS, XS, XF, XE, NM, XN, XT, split (chimeric) hits; give reads2 for paired-end mode (insert-size estimate, Smith-Waterman mate rescue). Every record line was compared unchanged with the real binary. Reference and reads can be given inline or as files (referenceFasta, readsFile, reads2File: FASTA or FASTQ, plain or gzip). The header has no @PG line, as bwa bwasw writes none. Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BwaSw.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BwaSw.cs)
- Algorithm: [BWA-SW](../../../algorithms/Alignment/BWA_SW.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceNames` | array | Yes | Reference names (SN), one per sequence; [] with indexPrefix. |
| `referenceSequences` | array | Yes | Reference sequences; [] with indexPrefix. |
| `reads` | array | No | Reads (mate 1 when reads2 is given); omit with readsFile. (default: null) |
| `reads2` | array | No | Mate 2 of each read (paired-end mode); omit for single-end. (default: null) |
| `readNames` | array | No | Read names (a trailing /digit is removed); default read1, read2, ... (default: null) |
| `qualities` | array | No | Phred+33 qualities of the reads; omit for FASTA input (QUAL *). (default: null) |
| `qualities2` | array | No | Phred+33 qualities of reads2. (default: null) |
| `indexPrefix` | string | No | Prefix of an index written by `bwa index` (reads PREFIX.bwt .sa .pac .ann .amb on the server); replaces referenceNames / referenceSequences. (default: null) |
| `matchScore` | integer | No | -a score of a match. (default: 1) |
| `mismatchPenalty` | integer | No | -b mismatch penalty. (default: 3) |
| `gapOpen` | integer | No | -q gap open penalty. (default: 5) |
| `gapExtension` | integer | No | -r gap extension penalty. (default: 2) |
| `minScore` | integer | No | -T score threshold divided by the match score. (default: 30) |
| `bandWidth` | integer | No | -w band width. (default: 50) |
| `maskLevel` | number | No | -m mask level of overlapping hits on the read. (default: 0.5) |
| `coefficient` | number | No | -c coefficient of the length-dependent threshold c * ln(read length). (default: 5.5) |
| `zBest` | integer | No | -z Z-best. (default: 1) |
| `maxSeedInterval` | integer | No | -s maximum seeding interval size. (default: 3) |
| `seedsToSkipReverse` | integer | No | -N number of seeds that skips the reverse alignment (twice this is the chaining threshold). (default: 5) |
| `maxChainGap` | integer | No | -G maximum gap during chaining. (default: 10000) |
| `maxInsert` | integer | No | -I pairs with an insert of this size or more are not used to infer the insert-size distribution. (default: 20000) |
| `markSecondary` | boolean | No | -M: flag 0x100 on every hit of a read after the first. (default: false) |
| `hardClip` | boolean | No | -H: hard clipping instead of soft clipping. (default: false) |
| `skipMateRescue` | boolean | No | -S: no Smith-Waterman mate rescue (paired-end). (default: false) |
| `appendComment` | boolean | No | -C: append a read comment of the form XX:t:value to the record. (default: false) |
| `comments` | array | No | Read comments (text after the read name), for appendComment. (default: null) |
| `comments2` | array | No | Comments of reads2. (default: null) |
| `referenceFasta` | string | No | FASTA file of the reference on the server (plain or gzip); replaces referenceNames / referenceSequences. (default: null) |
| `readsFile` | string | No | FASTA or FASTQ file of the reads on the server (plain or gzip); replaces reads, readNames, qualities and comments. (default: null) |
| `reads2File` | string | No | FASTA or FASTQ file of mate 2; replaces reads2, qualities2 and comments2. (default: null) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `header` | array | One @SQ line per reference sequence (bwa bwasw writes no @PG). |
| `records` | array | One object per SAM record in bwa order: readIndex, mate (0 single end, 1 / 2 paired), flag, referenceName, position, mapq, cigar, mateReferenceName, matePosition, templateLength, sequence, quality, editDistance, alignmentScore, suboptimalScore, sam (the whole line). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Quality length differs from the sequence, empty read, per-read arrays of a different length, invalid penalties (matchScore, gapExtension and zBest must be positive), indexPrefix together with in-memory reference arguments, or unreadable / inconsistent index files |

## Examples

### Single read

**Input**

```json
{"referenceNames": ["r"], "referenceSequences": ["ACGTTGCAGGATCCAGTACGATTTACGCAGGACTAGCATCAGGTTCAACGGATTACAGGCATGAGCCACCG"], "reads": ["GCAGGATCCAGTACGATTTACGCAGGACTAGCATCAGGTTCAACGGATTA"]}
```

**Output**

```json
{"header": ["@SQ\tSN:r\tLN:71"], "records": [{"readIndex": 0, "mate": 0, "flag": 0, "referenceName": "r", "position": 6, "mapq": 20, "cigar": "50M", "mateReferenceName": "*", "matePosition": 0, "templateLength": 0, "sequence": "GCAGGATCCAGTACGATTTACGCAGGACTAGCATCAGGTTCAACGGATTA", "quality": "*", "editDistance": 0, "mismatchString": null, "alignmentScore": 50, "suboptimalScore": 0, "sam": "read1\t0\tr\t6\t20\t50M\t*\t0\t0\tGCAGGATCCAGTACGATTTACGCAGGACTAGCATCAGGTTCAACGGATTA\t*\tAS:i:50\tXS:i:0\tXF:i:3\tXE:i:1\tNM:i:0"}]}
```
