# align_bisulfite_reads

Bismark-style alignment of single-end bisulfite reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `align_bisulfite_reads` |
| **Method ID** | `EpigeneticsAnalyzer.AlignBisulfiteReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Align single-end bisulfite reads like bismark --bowtie2 (Krueger & Andrews 2011): reads and the reference are converted C->T / G->A in silico, aligned with the library's Bowtie 2 port to the four strands (OT, OB; with library NonDirectional also CTOT, CTOB; Pbat = CTOT/CTOB only) and the unique best hit is kept (Bismark check_results_single_end; defaults --score_min L,0,-0.2, gaps 5+3n, mismatch 6, --ignore-quals; local=true is --local with --score_min G,20,8 and Bismark's local MAPQ table). Returns per read status (Unique / Unaligned / Ambiguous / ContextUnavailable), chromosome, 0-based position, strand, CIGAR, alignment score, second-best score, Bismark MAPQ and the --non_bs_mm count, optionally the --ambig_bam record of ambiguous reads, plus the mapping-report counts and the --un / --ambiguous read routing. Bowtie 2 parameters -L -N -D -R, --rdg and --rfg and --phred64-quals are exposed. The two converted genomes are indexed once and shared by every read (the index is not rebuilt per read).  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

See also: [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md) (alignment followed by the methylation call).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BisulfiteAlignment.cs#L363](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteAlignment.cs#L363)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `reads` | array | Yes | Single-end reads (name, sequence, optional Phred+33 qualities; Phred+64 with phred64) |
| `library` | string | No (default Directional) | Library: Directional (default), NonDirectional or Pbat |
| `scoreMinIntercept` | number | No | Bismark --score_min intercept (L,intercept,slope end-to-end; G,intercept,slope local); default 0 end-to-end, 20 local |
| `scoreMinSlope` | number | No | Bismark --score_min slope; default -0.2 end-to-end (minimum score -0.2 x read length), 8 local (20 + 8 ln length) |
| `local` | boolean | No (default false) | Bismark --local: soft-clipped local alignment |
| `phred64` | boolean | No (default false) | Bismark --phred64-quals: the qualities are Phred+64 |
| `seedLength` | integer | No | Bismark -L: seed length 1..32; default 22 (end-to-end) / 20 (local) |
| `seedMismatches` | integer | No (default 0) | Bismark -N: seed mismatches 0 or 1; default 0 |
| `maxDpFailures` | integer | No (default 15) | Bismark -D: consecutive seed extension failures; default 15 |
| `reseeds` | integer | No (default 2) | Bismark -R: re-seeding rounds; default 2 |
| `readGapOpen` | integer | No (default 5) | Bismark --rdg open: read gap open penalty; default 5 |
| `readGapExtend` | integer | No (default 3) | Bismark --rdg extend; default 3 |
| `referenceGapOpen` | integer | No (default 5) | Bismark --rfg open: reference gap open penalty; default 5 |
| `referenceGapExtend` | integer | No (default 3) | Bismark --rfg extend; default 3 |
| `includeAmbiguousRecords` | boolean | No (default false) | Return the --ambig_bam record (Bowtie 2 line) of reads ambiguous within one instance |
| `writeUnmapped` | boolean | No (default false) | Bismark --un: route unaligned (and, without writeAmbiguous, ambiguous) reads to the unmapped list |
| `writeAmbiguous` | boolean | No (default false) | Bismark --ambiguous: route ambiguous reads to the ambiguous list |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignments[]` | object | `readName`, `status` (Unique / Unaligned / Ambiguous / ContextUnavailable), `chromosome`, `position` (0-based), `referenceEnd` (exclusive), `strand` (OT / OB / CTOT / CTOB), `cigar`, `score` (AS), `secondBestScore` (XS), `mapq`, `nonBisulfiteMismatches` (--non_bs_mm XA; null in local mode or with a soft clip), `ambiguousRecord` (--ambig_bam record, only with `includeAmbiguousRecords`); the alignment fields are null unless the read is unique |
| `routing` | object | `unmapped` and `ambiguous` read names (--un / --ambiguous, input order) |
| `report` | object | Bismark mapping-report counts: `sequences`, `uniqueBest`, `unaligned`, `ambiguous`, `contextUnavailable` and the unique reads per strand (`originalTop`, `originalBottom`, `complementaryToOriginalTop`, `complementaryToOriginalBottom`) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give at least one reference chromosome |
| 1003 | library must be one of: 'Directional', 'NonDirectional', 'Pbat' |
| 1003 | Invalid chromosome name / sequence, read name / sequence / qualities or score_min |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### Example 1: Two unique reads (top and bottom strand) and one unaligned read

```json
{"tool": "align_bisulfite_reads", "arguments": {"chromosomes": [{"name": "chrT", "sequence": "TTGACTCAGTTAGGCATCGATCCAGTACGTTAACGGATCAGTCATGACCTTAGGCAATCGACTAGCTTAGGATACGCATTCGAACTGATCAGGTCATTCGGACTAACGTAGCATGGTCCAATGCAGATTCGTACCAGTAGGCTTACAAGCTATGGCCATAGTCAGTTCAGGATCGTACAG"}], "reads": [{"name": "top", "sequence": "TTTAGTACGTTAATGGATCAGTTATGATTTTAGGTAATTGATTAGTTTAG"}, {"name": "bottom", "sequence": "GTTTGTAAGTTTATTGGTATGAATTTGTATTGGATTATGTTATGTTAGTT"}, {"name": "junk", "sequence": "ACGTACGTTTGCAGCATCGACGGGATTACACATACG"}]}}
```

**Response:**
```json
{"alignments": [{"readName": "top", "status": "Unique", "chromosome": "chrT", "position": 20, "referenceEnd": 70, "strand": "OT", "cigar": "50M", "score": 0, "secondBestScore": null, "mapq": 42}, {"readName": "bottom", "status": "Unique", "chromosome": "chrT", "position": 100, "referenceEnd": 150, "strand": "OB", "cigar": "50M", "score": 0, "secondBestScore": null, "mapq": 42}, {"readName": "junk", "status": "Unaligned", "chromosome": null, "position": null, "referenceEnd": null, "strand": null, "cigar": null, "score": null, "secondBestScore": null, "mapq": null}], "report": {"sequences": 3, "uniqueBest": 2, "unaligned": 1, "ambiguous": 0, "contextUnavailable": 0, "originalTop": 1, "originalBottom": 1, "complementaryToOriginalTop": 0, "complementaryToOriginalBottom": 0}}
```
