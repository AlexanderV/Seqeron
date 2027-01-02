# bwa_mem

Aligns reads to reference sequences as `bwa mem` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, NM, MD, AS, XS, SA, XA, pa, XR, supplementary and secondary records; give reads2 for paired-end mode (insert-size estimate mem_pestat, mate rescue mem_matesw, pairing mem_pair, pair MAPQ and flags, MC, TLEN), or smartPairing (-p) for one interleaved read list. ALT contigs (altContigs or altFile, -j), header lines (-H, -R), reference comments (-V) and the files written by `bwa index` (indexPrefix) are supported. readType selects the -x presets pacbio, ont2d or intractg. Every record line was compared unchanged with the real binary on the frozen corpora. Reference and reads can be given inline or as files (referenceFasta, readsFile, reads2File: FASTA or FASTQ, plain or gzip). The header ends with the @PG line of bwa (CL only when commandLine is given). Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bwa_mem` |
| **Method ID** | `BwaMemIndex.AlignSingleEnd` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns reads to reference sequences as `bwa mem` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, NM, MD, AS, XS, SA, XA, pa, XR, supplementary and secondary records; give reads2 for paired-end mode (insert-size estimate mem_pestat, mate rescue mem_matesw, pairing mem_pair, pair MAPQ and flags, MC, TLEN), or smartPairing (-p) for one interleaved read list. ALT contigs (altContigs or altFile, -j), header lines (-H, -R), reference comments (-V) and the files written by `bwa index` (indexPrefix) are supported. readType selects the -x presets pacbio, ont2d or intractg. Every record line was compared unchanged with the real binary on the frozen corpora. Reference and reads can be given inline or as files (referenceFasta, readsFile, reads2File: FASTA or FASTQ, plain or gzip). The header ends with the @PG line of bwa (CL only when commandLine is given). Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BwaMemSam.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BwaMemSam.cs)
- Algorithm: [BWA-MEM](../../../algorithms/Alignment/BWA_MEM.md)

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
| `readType` | string | No | -x read type: omit, 'pacbio', 'ont2d' or 'intractg'. (default: null) |
| `matchScore` | integer | No | -A match score (1-127). Without readType it also scales every one of -B -T -O -E -d -L -U that is not given; with readType the preset values stay. Default 1. (default: 1) |
| `allAlignments` | boolean | No | -a: also output secondary alignments as records. (default: false) |
| `softClipSupplementary` | boolean | No | -Y: soft clipping for supplementary alignments (default hard clipping). (default: false) |
| `markSplitAsSecondary` | boolean | No | -M: mark shorter split hits as secondary. (default: false) |
| `primaryIsLeftmost` | boolean | No | -5: the split alignment with the smallest read coordinate is primary. (default: false) |
| `noRescue` | boolean | No | -S: skip mate rescue. (default: false) |
| `noPairing` | boolean | No | -P: skip pairing. (default: false) |
| `minScore` | integer | No | -T minimum score to output (omit for 30 times the match score; 30 with readType). (default: null) |
| `insertMean` | number | No | -I mean insert size (FR); omit to estimate it from the reads. (default: null) |
| `insertStandardDeviation` | number | No | -I standard deviation (10 % of the mean if omitted). (default: null) |
| `batchBases` | integer | No | -K bases per batch for the insert-size estimate (default 10000000). (default: 10000000) |
| `readGroupLine` | string | No | -R read group header line, e.g. '@RG\tID:x'. (default: null) |
| `indexPrefix` | string | No | Prefix of an index written by `bwa index` (reads PREFIX.bwt .sa .pac .ann .amb .alt on the server); replaces referenceNames / referenceSequences. (default: null) |
| `altContigs` | array | No | Names of the ALT contigs (in-memory index only). (default: null) |
| `altFile` | string | No | Content of a bwa .alt file (SAM of the ALT contigs; in-memory index only). (default: null) |
| `ignoreAlt` | boolean | No | -j: treat ALT contigs as part of the primary assembly (ignore .alt / altContigs). (default: false) |
| `smartPairing` | boolean | No | -p smart pairing: adjacent reads with the same name in `reads` are pairs, the others single-end; needs readNames. (default: false) |
| `headerLines` | array | No | -H header lines to insert, each starting with '@'; @SQ lines here replace the @SQ lines of the index. (default: null) |
| `referenceCommentTag` | boolean | No | -V: the reference FASTA header comment in the XR tag. (default: false) |
| `referenceComments` | array | No | FASTA header comment of each reference sequence (in-memory index only; an index on disk has its own). (default: null) |
| `appendComment` | boolean | No | -C: append the read comment to every record. (default: false) |
| `comments` | array | No | Read comments (text after the read name), for appendComment. (default: null) |
| `comments2` | array | No | Comments of reads2. (default: null) |
| `maxXaHits` | integer | No | -h INT: output all near-best hits in XA when there are at most this many (default 5). (default: null) |
| `maxXaHitsAlt` | integer | No | -h INT,INT second value: the limit when the hits include an ALT contig (default 200; maxXaHits if that is given). (default: null) |
| `referenceFasta` | string | No | FASTA file of the reference on the server (plain or gzip); replaces referenceNames / referenceSequences / referenceComments. (default: null) |
| `readsFile` | string | No | FASTA or FASTQ file of the reads on the server (plain or gzip); replaces reads, readNames, qualities and comments. (default: null) |
| `reads2File` | string | No | FASTA or FASTQ file of mate 2; replaces reads2, qualities2 and comments2. (default: null) |
| `commandLine` | string | No | The CL field of the @PG header line, e.g. 'bwa mem ref.fa reads.fq'; omit for no CL field. (default: null) |
| `minSeedLength` | integer | No | -k minimum seed length (default 19; presets 17 / 14). (default: null) |
| `bandWidth` | integer | No | -w band width (default 100). (default: null) |
| `zDropoff` | integer | No | -d off-diagonal X-dropoff (default 100). (default: null) |
| `reseedFactor` | number | No | -r re-seed inside seeds longer than minSeedLength * reseedFactor (default 1.5; pacbio / ont2d 10). (default: null) |
| `maxMemIntv` | integer | No | -y seed occurrence limit of the third seeding round (default 20; 0 disables it). (default: null) |
| `maxSeedOccurrences` | integer | No | -c skip seeds with more occurrences than this (default 500). (default: null) |
| `maxChainGap` | integer | No | -G maximal gap between chained seeds (default 10000). (default: null) |
| `chainDropRatio` | number | No | -D drop chains shorter than this fraction of the longest overlapping chain (default 0.5). (default: null) |
| `minChainWeight` | integer | No | -W discard a chain with fewer seeded bases than this (default 0; pacbio 40, ont2d 20). (default: null) |
| `maxMateRescues` | integer | No | -m at most this many rounds of mate rescue per read (default 50; paired-end only). (default: null) |
| `mismatchPenalty` | integer | No | -B mismatch penalty, 0-127 (default 4 times matchScore). (default: null) |
| `gapOpen` | integer | No | -O gap open penalty of deletions and, unless gapOpenInsertion is given, insertions (default 6 times matchScore). (default: null) |
| `gapOpenInsertion` | integer | No | -O second value: gap open penalty of insertions (default gapOpen). (default: null) |
| `gapExtension` | integer | No | -E gap extension penalty (at least 1) of deletions and, unless gapExtensionInsertion is given, insertions (default 1 times matchScore). (default: null) |
| `gapExtensionInsertion` | integer | No | -E second value: gap extension penalty of insertions (default gapExtension). (default: null) |
| `clipPenalty` | integer | No | -L clipping penalty of the 5' end and, unless clipPenalty3 is given, the 3' end (default 5 times matchScore). (default: null) |
| `clipPenalty3` | integer | No | -L second value: clipping penalty of the 3' end (default clipPenalty). (default: null) |
| `unpairedPenalty` | integer | No | -U penalty for an unpaired read pair (default 17 times matchScore; paired-end only). (default: null) |
| `keepSupplementaryMapq` | boolean | No | -q: keep the mapQ of supplementary alignments (default: capped at the primary's). (default: false) |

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
{"header": ["@SQ\tSN:r\tLN:42", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188"], "records": [{"readIndex": 0, "mate": 0, "flag": 4, "referenceName": "*", "position": 0, "mapq": 0, "cigar": "*", "mateReferenceName": "*", "matePosition": 0, "templateLength": 0, "sequence": "ACGTACGTNN", "quality": "*", "alignmentScore": 0, "suboptimalScore": 0, "sam": "read1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTNN\t*\tAS:i:0\tXS:i:0"}]}
```
