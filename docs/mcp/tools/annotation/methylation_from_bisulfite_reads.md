# methylation_from_bisulfite_reads

Align bisulfite reads (Bismark) and call per-cytosine methylation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `methylation_from_bisulfite_reads` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The Bismark chain for single-end reads: [align_bisulfite_reads](align_bisulfite_reads.md), then the `methylation_call` and methylation-extractor stages of [methylation_from_bisulfite](methylation_from_bisulfite.md) on the uniquely aligned reads, per chromosome (top and bottom strand, `contexts` default CpG, `ignoreFivePrime` / `ignoreThreePrime` end trimming, `minBaseQuality`). Gapped alignments are called on Bismark's read-aligned context (deleted reference bases omitted, inserted and soft-clipped read bases shown as `X`), so a cytosine whose gapped reads see a different context is reported once per context, as Bismark's context files do. The calls of the chain (5,565 cytosines / 6,623 calls non-directional, 3,942 / 4,400 directional, 2,101 / 2,241 PBAT, over the 714 simulated reads) are identical to `bismark` + `bismark_methylation_extractor` v0.24.2. Scope as for align_bisulfite_reads (single-end, small references).  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

See also: [align_bisulfite_reads](align_bisulfite_reads.md), [methylation_from_bisulfite](methylation_from_bisulfite.md), [bisulfite_mbias](bisulfite_mbias.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BisulfiteAlignment.cs#L792](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteAlignment.cs#L792)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `reads` | array | Yes | Single-end reads (name, sequence, optional Phred+33 qualities; Phred+64 with phred64) |
| `library` | string | No (default Directional) | Library: Directional (default), NonDirectional or Pbat |
| `contexts` | array | No | Contexts to report: any of CpG, CHG, CHH (case-insensitive); default ["CpG"] |
| `scoreMinIntercept` | number | No | Bismark --score_min intercept; default 0 end-to-end, 20 local |
| `scoreMinSlope` | number | No | Bismark --score_min slope; default -0.2 end-to-end, 8 local |
| `ignoreFivePrime` | integer | No (default 0) | Bases ignored at the 5' end of every read (Bismark --ignore); default 0 |
| `ignoreThreePrime` | integer | No (default 0) | Bases ignored at the 3' end of every read (Bismark --ignore_3prime); default 0 |
| `minBaseQuality` | integer | No (default 0) | Skip calls of bases with Phred quality below this value (needs qualities on every read); default 0 = off |
| `local` | boolean | No (default false) | Bismark --local |
| `phred64` | boolean | No (default false) | Bismark --phred64-quals |
| `seedLength` | integer | No | Bismark -L; default 22 / 20 local |
| `seedMismatches` | integer | No (default 0) | Bismark -N; default 0 |
| `maxDpFailures` | integer | No (default 15) | Bismark -D; default 15 |
| `reseeds` | integer | No (default 2) | Bismark -R; default 2 |
| `readGapOpen` | integer | No (default 5) | Bismark --rdg open; default 5 |
| `readGapExtend` | integer | No (default 3) | Bismark --rdg extend; default 3 |
| `referenceGapOpen` | integer | No (default 5) | Bismark --rfg open; default 5 |
| `referenceGapExtend` | integer | No (default 3) | Bismark --rfg extend; default 3 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `chromosomes[]` | object | `chromosome` and its `sites[]` (`position`, `type`, `context`, `methylationLevel`, `coverage`, `reverseStrand`), ordered by position |
| `report` | object | Alignment counts as in align_bisulfite_reads |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give at least one reference chromosome |
| 1003 | library must be one of: 'Directional', 'NonDirectional', 'Pbat' |
| 1003 | Invalid chromosome name / sequence, read name / sequence / qualities or score_min |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### Example 1: Chain on the same reads (CpG calls of the top- and bottom-strand read)

```json
{"tool": "methylation_from_bisulfite_reads", "arguments": {"chromosomes": [{"name": "chrT", "sequence": "TTGACTCAGTTAGGCATCGATCCAGTACGTTAACGGATCAGTCATGACCTTAGGCAATCGACTAGCTTAGGATACGCATTCGAACTGATCAGGTCATTCGGACTAACGTAGCATGGTCCAATGCAGATTCGTACCAGTAGGCTTACAAGCTATGGCCATAGTCAGTTCAGGATCGTACAG"}], "reads": [{"name": "top", "sequence": "TTTAGTACGTTAATGGATCAGTTATGATTTTAGGTAATTGATTAGTTTAG"}, {"name": "bottom", "sequence": "GTTTGTAAGTTTATTGGTATGAATTTGTATTGGATTATGTTATGTTAGTT"}, {"name": "junk", "sequence": "ACGTACGTTTGCAGCATCGACGGGATTACACATACG"}]}}
```

**Response:**
```json
{"chromosomes": [{"chromosome": "chrT", "sites": [{"position": 27, "type": "CpG", "context": "CGT", "methylationLevel": 1, "coverage": 1, "reverseStrand": false}, {"position": 33, "type": "CpG", "context": "CGG", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 58, "type": "CpG", "context": "CGA", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 107, "type": "CpG", "context": "CGT", "methylationLevel": 0, "coverage": 1, "reverseStrand": true}, {"position": 130, "type": "CpG", "context": "CGA", "methylationLevel": 0, "coverage": 1, "reverseStrand": true}]}], "report": {"sequences": 3, "uniqueBest": 2, "unaligned": 1, "ambiguous": 0, "contextUnavailable": 0, "originalTop": 1, "originalBottom": 1, "complementaryToOriginalTop": 0, "complementaryToOriginalBottom": 0}}
```
