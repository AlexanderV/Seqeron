# bwa_aln

Aligns short reads as `bwa aln` followed by `bwa samse` (single end) or `bwa sampe` (give reads2 or reads2File) of bwa 0.7.17 does, and returns SAM records with the fields XT NM XN SM AM X0 X1 XM XO XG MD XA (and RG BC XC), the @SQ / @RG / @PG header and, paired-end, the insert-size estimate. Every line was compared unchanged with the real binary. Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bwa_aln` |
| **Method ID** | `BwaMemIndex.Samse` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns short reads as `bwa aln` followed by `bwa samse` (single end) or `bwa sampe` (give reads2 or reads2File) of bwa 0.7.17 does, and returns SAM records with the fields XT NM XN SM AM X0 X1 XM XO XG MD XA (and RG BC XC), the @SQ / @RG / @PG header and, paired-end, the insert-size estimate. Every line was compared unchanged with the real binary. Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BwaSamsePe.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BwaSamsePe.cs)
- Algorithm: [BWA-backtrack and bwa files](../../../algorithms/Alignment/BWA_ALN.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceNames` | array | Yes | Reference names (SN), one per sequence; [] with indexPrefix or referenceFasta. |
| `referenceSequences` | array | Yes | Reference sequences; [] with indexPrefix or referenceFasta. |
| `reads` | array | No | Reads (mate 1 when reads2 is given); omit with readsFile or bamFile. (default: null) |
| `reads2` | array | No | Mate 2 of each read (runs sampe); omit for single-end. (default: null) |
| `readNames` | array | No | Read names (a trailing /1 or /2 is removed); default read1, read2, ... (default: null) |
| `qualities` | array | No | Phred+33 qualities of the reads; omit for FASTA input (QUAL *). (default: null) |
| `qualities2` | array | No | Phred+33 qualities of reads2. (default: null) |
| `indexPrefix` | string | No | Prefix of an index written by `bwa index` / bwa_index; replaces the reference. (default: null) |
| `referenceFasta` | string | No | FASTA file of the reference on the server (plain or gzip). (default: null) |
| `readsFile` | string | No | FASTA or FASTQ file of the reads (plain or gzip). (default: null) |
| `reads2File` | string | No | FASTA or FASTQ file of mate 2. (default: null) |
| `bamFile` | string | No | -b: BAM file of the reads. (default: null) |
| `bamPaired` | boolean | No | -b -1 -2: take the first and second reads of the pairs of bamFile and run sampe (default: all reads, single-end). (default: false) |
| `maxDifferences` | integer | No | aln -n INT: maximum differences; omit to derive it from the read length and missingProbability. (default: null) |
| `missingProbability` | number | No | aln -n FLOAT: missing probability under a 0.02 error rate. (default: 0.04) |
| `maxGapOpens` | integer | No | aln -o: maximum gap opens. (default: 1) |
| `maxGapExtensions` | integer | No | aln -e: maximum gap extensions (-1 = k-difference mode). (default: -1) |
| `indelEndSkip` | integer | No | aln -i: no indel within this many bases of the ends. (default: 5) |
| `maxDeletionOccurrences` | integer | No | aln -d: maximum occurrences for extending a long deletion. (default: 10) |
| `seedLength` | integer | No | aln -l: seed length. (default: 32) |
| `maxSeedDifferences` | integer | No | aln -k: maximum differences in the seed. (default: 2) |
| `maxEntries` | integer | No | aln -m: maximum queue entries. (default: 2000000) |
| `mismatchPenalty` | integer | No | aln -M: mismatch penalty. (default: 3) |
| `gapOpenPenalty` | integer | No | aln -O: gap open penalty. (default: 11) |
| `gapExtensionPenalty` | integer | No | aln -E: gap extension penalty. (default: 4) |
| `maxTop2` | integer | No | aln -R: stop when there are more equally best hits than this (default 30). (default: null) |
| `trimQuality` | integer | No | aln -q: quality threshold for read trimming. (default: 0) |
| `logGapPenalty` | boolean | No | aln -L: log-scaled gap penalty for long deletions. (default: false) |
| `nonIterative` | boolean | No | aln -N: non-iterative mode. (default: false) |
| `illumina13Qualities` | boolean | No | aln -I: Illumina 1.3+ (Phred+64) qualities. (default: false) |
| `casavaFilter` | boolean | No | aln -Y: skip Casava-filtered reads (needs a read file). (default: false) |
| `barcodeLength` | integer | No | aln -B: barcode length. (default: 0) |
| `maxHits` | integer | No | samse / sampe -n: maximum further hits listed in XA (default 3). (default: 3) |
| `maxHitsDiscordant` | integer | No | sampe -N: maximum XA hits for discordant pairs. (default: 10) |
| `maxInsertSize` | integer | No | sampe -a: maximum insert size when it cannot be estimated. (default: 500) |
| `maxOccurrences` | integer | No | sampe -o: maximum occurrences of one end for pairing. (default: 100000) |
| `chimericPrior` | number | No | sampe -c: prior of the chimeric rate. (default: 1e-05) |
| `noSmithWaterman` | boolean | No | sampe -s: no Smith-Waterman for the unmapped mate. (default: false) |
| `noInsertSizeEstimate` | boolean | No | sampe -A: no insert-size estimate. (default: false) |
| `readGroupLine` | string | No | samse / sampe -r: read group header line, e.g. '@RG\tID:x'. (default: null) |
| `commandLine` | string | No | The CL field of the @PG header line; omit for no CL field. (default: null) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `header` | array | @SQ lines, the -r @RG line and @PG (CL only with commandLine). |
| `records` | array | One object per SAM record (two per pair): readIndex, mate (0 single end, 1 / 2 paired), the SAM columns, editDistance (NM), mismatchString (MD) and sam (the whole line with XT NM XN SM AM X0 X1 XM XO XG MD XA RG BC XC). |
| `insertSizes` | array or null | Paired end only: batch, failed, low, high, highBayesian, mean, standardDeviation, chimericPrior. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Empty read, quality length or per-read array length that differs, paired read names or counts that differ, invalid options (seedLength, penalties, barcodeLength, maxDifferences, missingProbability), a bad @RG line, both inline and file inputs for one argument, or unreadable / inconsistent files |

## Examples

### Single read (aln + samse)

**Input**

```json
{"referenceNames": ["c1"], "referenceSequences": ["ACGTACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGACCAGTTAACGGATGCATGCCCGGGTTTAAACGATCGATCGTAGCTAGCTAGG"], "reads": ["ACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGA"], "readNames": ["r1"]}
```

**Output**

```json
{"header": ["@SQ\tSN:c1\tLN:93", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188"], "records": [{"readIndex": 0, "mate": 0, "flag": 0, "referenceName": "c1", "position": 5, "mapq": 37, "cigar": "37M", "mateReferenceName": "*", "matePosition": 0, "templateLength": 0, "sequence": "ACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGA", "quality": "*", "editDistance": 0, "mismatchString": "37", "sam": "r1\t0\tc1\t5\t37\t37M\t*\t0\t0\tACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGA\t*\tXT:A:U\tNM:i:0\tX0:i:1\tX1:i:0\tXM:i:0\tXO:i:0\tXG:i:0\tMD:Z:37"}]}
```
