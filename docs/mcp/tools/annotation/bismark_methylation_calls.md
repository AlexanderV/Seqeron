# bismark_methylation_calls

Bismark XM:Z methylation call strings.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_methylation_calls` |
| **Method ID** | `EpigeneticsAnalyzer.BismarkMethylationCalls` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The XM:Z methylation call string Bismark writes into the SAM line of an aligned read: one character per read base in forward-reference orientation, Z/z (CpG), X/x (CHG), H/h (CHH) for a methylated / unmethylated cytosine and '.' for every other base (and for a cytosine position that carries another base than C/T). Give exactly one input: reads (unaligned single-end reads, aligned like align_bisulfite_reads), pairs (unaligned pairs, aligned like align_bisulfite_read_pairs; returns the strings of both mates) or placedReads (reads that are already aligned: chromosome, 0-based start on the forward strand, strand, optional CIGAR). Reads that do not align uniquely get a null string and their status. The strings feed filter_non_converted_reads.  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

On the 256-read single-end and 201-pair corpora (directional and non-directional libraries) the strings equal the `XM:Z` tags of the SAM files written by the Bismark v0.24.2 aligner (`bismark_postalign_xm_oracle.tsv`); the alignment options other than library, local, phred64 and score_min keep the Bismark defaults (use align_bisulfite_reads to change them and pass the result as placedReads).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkReports.cs#L224](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkReports.cs#L224)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `reads` | array or null | No | Unaligned single-end reads (name, sequence, optional Phred+33 qualities) |
| `pairs` | array or null | No | Unaligned read pairs (name, mate 1 and mate 2 sequences, optional qualities) |
| `placedReads` | array or null | No | Reads that are already aligned (chromosome, read with 0-based StartPosition on the forward strand, ReverseStrand, ComplementaryStrand, optional CIGAR) |
| `library` | string | No (default Directional) | Library of the alignment (reads / pairs): Directional (default), NonDirectional or Pbat |
| `local` | boolean | No (default false) | Bismark --local (reads / pairs) |
| `phred64` | boolean | No (default false) | Bismark --phred64-quals (reads / pairs) |
| `scoreMinIntercept` | number or null | No | Bismark --score_min intercept; default 0 end-to-end, 20 local (reads / pairs) |
| `scoreMinSlope` | number or null | No | Bismark --score_min slope; default -0.2 end-to-end, 8 local (reads / pairs) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads` | array or null | Single-end reads: name, alignment status (Unique, Unaligned, Ambiguous, ContextUnavailable) and the XM:Z string (null unless Unique) |
| `pairs` | array or null | Pairs: name, status and the XM:Z strings of mate 1 and mate 2 (null unless Unique) |

## Errors

| Code | Message |
|------|---------|
| 1003 | Give exactly one of reads, pairs or placedReads |
| 1003 | Give at least one reference chromosome |
| 1003 | Unknown chromosome in placedReads |
| 1003 | Unknown library: use Directional, NonDirectional or Pbat |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### Example 1: Placed read: CpG kept, CHH kept, CHG and CHH converted

**Request:**
```json
{"chromosomes": [{"name": "c", "sequence": "AACGTCCCGATCAAGTTT"}], "placedReads": [{"chromosome": "c", "read": {"readSequence": "AACGTCTCGATT", "startPosition": 0}}]}
```

**Response:**
```json
{"reads": [{"name": "read1", "status": "Unique", "methylationCall": "..Z..HxZ...h"}]}
```

## Performance

- **Time Complexity:** O(L) per read after the alignment (the cytosine contexts of a chromosome are computed once per call)

## See Also

- [filter_non_converted_reads](filter_non_converted_reads.md)
- [align_bisulfite_reads](align_bisulfite_reads.md)
- [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md)
