# sga_filter_bam

sga filterBAM of SGA 0.10.15: removes mate-pair alignments before scaffolding. Consecutive primary records form a pair; dropped are pairs with an unmapped read, mapping quality below minQuality, forward-reverse orientation on one contig, or a read within 500 bases of a contig end when on two contigs; optionally a too-deep 31-mer (indexReads with maxKmerDepth). With asqg only pairs joined by a fragment shorter than maxDistance are kept (as the program does, although its help says discarded). maxErrorRate works only on BAM NM tags of signed types, never on samtools BAM. Give samLines or bamFile; returns the kept records as SAM and the counters (totalPairs is the pair count plus 1, as printed).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_filter_bam` |
| **Method ID** | `SequenceAssembler.SgaFilterBam` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga filterBAM of SGA 0.10.15: removes mate-pair alignments before scaffolding. Consecutive primary records form a pair; dropped are pairs with an unmapped read, mapping quality below minQuality, forward-reverse orientation on one contig, or a read within 500 bases of a contig end when on two contigs; optionally a too-deep 31-mer (indexReads with maxKmerDepth). With asqg only pairs joined by a fragment shorter than maxDistance are kept (as the program does, although its help says discarded). maxErrorRate works only on BAM NM tags of signed types, never on samtools BAM. Give samLines or bamFile; returns the kept records as SAM and the counters (totalPairs is the pair count plus 1, as printed).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaFilterBam.cs#L74](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaFilterBam.cs#L74)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samLines` | array | No | SAM lines (header and records, mates adjacent); converted to BAM as samtools view -b does. |
| `bamFile` | string | No | BAM file on the server (instead of samLines). |
| `asqg` | string | No | -a: text of the ASQG contig graph. |
| `maxDistance` | integer | No | -d: longest short fragment (default 700). |
| `maxErrorRate` | number | No | -e: largest NM / read length (default 1). |
| `minQuality` | integer | No | -q: smallest mapping quality (default 10). |
| `indexReads` | array | No | -p: reads of the FM-index for the depth filter. |
| `maxKmerDepth` | integer | No | -x: largest 31-mer depth (default -1 = off). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `samLines` | array | Header and kept records as SAM. |
| `totalPairs` | integer | Total pairs (pairs + 1, as printed). |
| `pairsWritten` | integer | Total pairs output. |
| `unmapped` | integer | Filtered because one pair is unmapped. |
| `byDistance` | integer | Filtered by distance (with a graph, every mapped pair). |
| `byErrorRate` | integer | Filtered by error rate. |
| `byQuality` | integer | Filtered by quality. |
| `byDepth` | integer | Filtered by depth. |
| `byOrientation` | integer | Filtered by FR orientation. |
| `closeToEnd` | integer | Filtered by alignment too close to contig end. |
