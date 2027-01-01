# sga_filter_reads

sga filter (Simpson & Durbin 2012 "Read filtering"; jts/sga master filter.cpp, QCProcess.cpp / QCProcess.h): the reads are indexed (FM-index of the read set, as sga index) and every read, in input order, goes through QCProcess::process. (1) Duplicate check (checkDuplicates): the read and its reverse complement are located in the index; a read with a base to the left or right of any occurrence (a proper substring of another read, either strand) is removed; of the remaining full-length copies (identical or reverse-complement-identical) only the first is kept; substringOnly keeps every full-length copy. (2) K-mer check (checkKmer, only for reads that passed (1)): every k-mer of the read must occur MORE than kmerThreshold times in the read set (the source tests count <= threshold, although the help text says at least N), counting forward and reverse-complement occurrences (sum, or the minimum with kmerBothStrand); a read shorter than k fails. (3) checkHomopolymer (default off): a longest homopolymer run of 6-24 bases is looked up in its 51-mer context (at least 5 bases on both sides) with the run length changed by -2..+2 (counts of both strands); the read is removed when the dominant length differs, the observed length is seen fewer than 10 times and under (double)0.1f of the dominant count. (4) checkLowComplexity (default off): a read with more than 90 % of one base is removed. A discarded read is reported with the first failing check in the order duplicate, k-mer, homopolymer, low complexity; passFasta is the kept reads (sga's READSFILE.filter.pass.fa), each in its own format: ">id\nSEQ\n", or FASTQ "@id\nSEQ\n+\nQUAL\n" for a read given with a quality, discardFasta the removed ones, in the same formats, with ",seqrank=N" (0-based input position) appended to the id (READSFILE.discard.fa). Reads are A/C/G/T only (sga preprocess has removed or permuted ambiguous bases); the index is built over all input reads, discarded ones included, as sga filter does (it rebuilds the index afterwards).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_filter_reads` |
| **Method ID** | `SequenceAssembler.SgaFilterReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga filter (Simpson & Durbin 2012 "Read filtering"; jts/sga master filter.cpp, QCProcess.cpp / QCProcess.h): the reads are indexed (FM-index of the read set, as sga index) and every read, in input order, goes through QCProcess::process. (1) Duplicate check (checkDuplicates): the read and its reverse complement are located in the index; a read with a base to the left or right of any occurrence (a proper substring of another read, either strand) is removed; of the remaining full-length copies (identical or reverse-complement-identical) only the first is kept; substringOnly keeps every full-length copy. (2) K-mer check (checkKmer, only for reads that passed (1)): every k-mer of the read must occur MORE than kmerThreshold times in the read set (the source tests count <= threshold, although the help text says at least N), counting forward and reverse-complement occurrences (sum, or the minimum with kmerBothStrand); a read shorter than k fails. (3) checkHomopolymer (default off): a longest homopolymer run of 6-24 bases is looked up in its 51-mer context (at least 5 bases on both sides) with the run length changed by -2..+2 (counts of both strands); the read is removed when the dominant length differs, the observed length is seen fewer than 10 times and under (double)0.1f of the dominant count. (4) checkLowComplexity (default off): a read with more than 90 % of one base is removed. A discarded read is reported with the first failing check in the order duplicate, k-mer, homopolymer, low complexity; passFasta is the kept reads (sga's READSFILE.filter.pass.fa), each in its own format: ">id\nSEQ\n", or FASTQ "@id\nSEQ\n+\nQUAL\n" for a read given with a quality, discardFasta the removed ones, in the same formats, with ",seqrank=N" (0-based input position) appended to the id (READSFILE.discard.fa). Reads are A/C/G/T only (sga preprocess has removed or permuted ambiguous bases); the index is built over all input reads, discarded ones included, as sga filter does (it rebuilds the index afterwards).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaFilter.cs#L68](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaFilter.cs#L68)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads {id, sequence, quality?} in input order (A, C, G, T; either case); quality = the FASTQ quality line (optional, copied unchanged to the output). |
| `kmerLength` | integer | No | -k k-mer length of the k-mer check (default 27). |
| `kmerThreshold` | integer | No | -x k-mer threshold: every k-mer must occur more than this many times (default 3). |
| `checkKmer` | boolean | No | false = --no-kmer-check (default true). |
| `kmerBothStrand` | boolean | No | --kmer-both-strand: minimum of the forward and reverse-complement counts instead of their sum (default false). |
| `checkDuplicates` | boolean | No | false = --no-duplicate-check (default true). |
| `substringOnly` | boolean | No | --substring-only: remove only substring reads, keep full-length duplicates (default false). |
| `checkHomopolymer` | boolean | No | --homopolymer-check (default false). |
| `checkLowComplexity` | boolean | No | --low-complexity-check (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads` | array | Per read {id, rank, passed, failure} in input order; failure is none, kmer, duplicate, homopolymer or lowComplexity. |
| `kept` | integer | Reads written to the pass file. |
| `discarded` | integer | Reads written to the discard file. |
| `failedKmer` | integer | Reads failing the k-mer check. |
| `failedDuplicate` | integer | Reads failing the duplicate / substring check. |
| `failedHomopolymer` | integer | Reads failing the homopolymer check. |
| `failedLowComplexity` | integer | Reads failing the low-complexity check. |
| `passFasta` | string | Kept reads as sga filter writes READSFILE.filter.pass.fa: FASTA, or FASTQ for reads given with a quality. |
| `discardFasta` | string | Discarded reads in the same formats, ids with ,seqrank=N (0-based input position), as READSFILE.discard.fa. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null reads, an empty read, a base other than A/C/G/T, k or the threshold not positive); the message names the parameter |

## References

- [SequenceAssembler.SgaFilterReads](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaFilter.cs#L68)
- Sources: jts/sga master `src/SGA/filter.cpp`, `src/Algorithm/QCProcess.cpp`, `src/Algorithm/QCProcess.h`, `src/SuffixTools/BWTAlgorithms.cpp`, `src/Util/Util.h` (identical in tag v0.10.15); Simpson & Durbin 2012 (PMC3290790, "Read filtering"); oracle `tools/review/oracles/B10/sga_filter_oracle.py` (60 read sets, 4257 reads).
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
