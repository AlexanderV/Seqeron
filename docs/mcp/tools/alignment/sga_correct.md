# sga_correct

sga correct of SGA 0.10.15 on the FM-index of the read set. algorithm kmer (default): a base covered by no k-mer seen often enough (-x, one more below Phred 20; no quality = Phred 15) is changed when exactly one other base gives a k-mer seen at least countOffset times more, up to kmerRounds rounds; a read that stays unsolid is returned unchanged. overlap: the consensus of the reads that share a k-mer with the read and overlap it (minOverlap, errorRate), after dropping reads of the other allele of conflicted columns (conflictCutoff). hybrid: kmer, then overlap for the reads that failed. output (FASTA, or FASTQ with qualities), discardOutput (with discard) and metrics are the program's files byte for byte. learn (--learn) chooses -x from 10000 random reads; the program seeds it with the time, here learnSeed fixes it. Reads are A/C/G/T only.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_correct` |
| **Method ID** | `SequenceAssembler.SgaCorrect` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga correct of SGA 0.10.15 on the FM-index of the read set. algorithm kmer (default): a base covered by no k-mer seen often enough (-x, one more below Phred 20; no quality = Phred 15) is changed when exactly one other base gives a k-mer seen at least countOffset times more, up to kmerRounds rounds; a read that stays unsolid is returned unchanged. overlap: the consensus of the reads that share a k-mer with the read and overlap it (minOverlap, errorRate), after dropping reads of the other allele of conflicted columns (conflictCutoff). hybrid: kmer, then overlap for the reads that failed. output (FASTA, or FASTQ with qualities), discardOutput (with discard) and metrics are the program's files byte for byte. learn (--learn) chooses -x from 10000 random reads; the program seeds it with the time, here learnSeed fixes it. Reads are A/C/G/T only.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaCorrect.cs#L105](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaCorrect.cs#L105)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads in file order (A, C, G, T). |
| `readIds` | array | No | Read ids (default r0, r1, ...). |
| `qualities` | array | No | Phred+33 qualities, one string per read (omit for FASTA). |
| `algorithm` | string | No | -a: kmer (default), hybrid or overlap. |
| `kmerLength` | integer | No | -k k-mer length (default 31). |
| `kmerThreshold` | integer | No | -x k-mer support threshold (default 3). |
| `kmerRounds` | integer | No | -i k-mer correction rounds (default 10). |
| `countOffset` | integer | No | -O count offset (default 1). |
| `discard` | boolean | No | --discard: reads failing QC go to discardOutput instead of output (default false). |
| `errorRate` | number | No | -e overlap error rate (default 0.04). |
| `minOverlap` | integer | No | -m minimum overlap of the overlap corrector (default 45). |
| `minCountMaxBase` | integer | No | -M minimum count of the most frequent base (default 4). |
| `baseThreshold` | integer | No | -X only bases seen fewer times than this are changed (default 2). |
| `conflictCutoff` | integer | No | -c conflict cutoff (default 5). |
| `overlapRounds` | integer | No | -r rounds of the overlap corrector (default 1). |
| `learn` | boolean | No | --learn: learn the k-mer threshold (default false). |
| `learnSeed` | integer | No | srand seed for learn (0 = current time, as the program). |
| `metrics` | boolean | No | --metrics: also return the metrics text (default false). |
| `indexReads` | array | No | Reads to build the index from when they differ from the corrected reads (-p). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `readIds` | array | Read ids. |
| `reads` | array | Read sequences. |
| `kmerPassed` | array | Read passed the k-mer check. |
| `overlapPassed` | array | Read passed the overlap check. |
| `kmerPassedCount` | integer | Reads passing the k-mer check. |
| `overlapPassedCount` | integer | Reads passing the overlap check. |
| `failedCount` | integer | Reads failing both checks. |
| `kmerThreshold` | integer | The -x used (learned with learn). |
| `output` | string | The corrected-reads file. |
| `discardOutput` | string | The discard file (empty without discard). |
| `metrics` | string | The metrics file, or null. |
