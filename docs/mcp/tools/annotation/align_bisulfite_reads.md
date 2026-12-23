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

Aligns single-end bisulfite reads the way Bismark v0.24.2 `--bowtie2` does (Krueger & Andrews 2011): the reference and each read are converted C->T (and G->A) in silico, every read is aligned end-to-end with the library's Bowtie 2 port (`--score_min L,0,-0.2`, read and reference gaps 5+3n, mismatch 6, `--ignore-quals`, default `--sensitive`) to the strand instances of the library (`Directional`: original top OT and bottom OB; `NonDirectional`: also CTOT and CTOB; `Pbat`: CTOT and CTOB only) and the unique best hit is kept by a port of Bismark's `check_results_single_end` (alignments keyed by position, `AS == XS` is ambiguous, the second-best score rule, ties of the best two candidates are ambiguous). A read whose reference context is cut by a chromosome end (fewer than 2 bases) is `ContextUnavailable` and dropped, as Bismark does. The MAPQ is Bismark's `calc_mapq`. The library is checked against Bismark v0.24.2 with bowtie2 2.5.2 on a 50 kb two-chromosome genome and 714 simulated reads in the directional, non-directional and PBAT modes: chromosome, position, strand, CIGAR, AS, XS and MAPQ agree for every read. Scope: single-end reads only (paired-end alignment is not provided); the Bowtie 2 index is rebuilt for every read and instance, so keep the reference to a few hundred kb.

See also: [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md) (alignment followed by the methylation call).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BisulfiteAlignment.cs#L257](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteAlignment.cs#L257)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `reads` | array | Yes | Single-end reads (name, sequence, optional Phred+33 qualities) |
| `library` | string | No (default Directional) | Directional, NonDirectional or Pbat |
| `scoreMinIntercept` | number | No (default 0) | Bismark --score_min intercept of L,intercept,slope |
| `scoreMinSlope` | number | No (default -0.2) | Bismark --score_min slope (minimum score -0.2 x read length) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignments[]` | object | `readName`, `status` (Unique / Unaligned / Ambiguous / ContextUnavailable), `chromosome`, `position` (0-based), `referenceEnd` (exclusive), `strand` (OT / OB / CTOT / CTOB), `cigar`, `score` (AS), `secondBestScore` (XS), `mapq`; the alignment fields are null unless the read is unique |
| `report` | object | Bismark mapping-report counts: `sequences`, `uniqueBest`, `unaligned`, `ambiguous`, `contextUnavailable` and the unique reads per strand (`originalTop`, `originalBottom`, `complementaryToOriginalTop`, `complementaryToOriginalBottom`) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give at least one reference chromosome |
| 1003 | library must be one of: 'Directional', 'NonDirectional', 'Pbat' |
| 1003 | Invalid chromosome name / sequence, read name / sequence / qualities or score_min |

## Examples

### Example 1: Two unique reads (top and bottom strand) and one unaligned read

```json
{"tool": "align_bisulfite_reads", "arguments": {"chromosomes": [{"name": "chrT", "sequence": "TTGACTCAGTTAGGCATCGATCCAGTACGTTAACGGATCAGTCATGACCTTAGGCAATCGACTAGCTTAGGATACGCATTCGAACTGATCAGGTCATTCGGACTAACGTAGCATGGTCCAATGCAGATTCGTACCAGTAGGCTTACAAGCTATGGCCATAGTCAGTTCAGGATCGTACAG"}], "reads": [{"name": "top", "sequence": "TTTAGTACGTTAATGGATCAGTTATGATTTTAGGTAATTGATTAGTTTAG"}, {"name": "bottom", "sequence": "GTTTGTAAGTTTATTGGTATGAATTTGTATTGGATTATGTTATGTTAGTT"}, {"name": "junk", "sequence": "ACGTACGTTTGCAGCATCGACGGGATTACACATACG"}]}}
```

**Response:**
```json
{"alignments": [{"readName": "top", "status": "Unique", "chromosome": "chrT", "position": 20, "referenceEnd": 70, "strand": "OT", "cigar": "50M", "score": 0, "secondBestScore": null, "mapq": 42}, {"readName": "bottom", "status": "Unique", "chromosome": "chrT", "position": 100, "referenceEnd": 150, "strand": "OB", "cigar": "50M", "score": 0, "secondBestScore": null, "mapq": 42}, {"readName": "junk", "status": "Unaligned", "chromosome": null, "position": null, "referenceEnd": null, "strand": null, "cigar": null, "score": null, "secondBestScore": null, "mapq": null}], "report": {"sequences": 3, "uniqueBest": 2, "unaligned": 1, "ambiguous": 0, "contextUnavailable": 0, "originalTop": 1, "originalBottom": 1, "complementaryToOriginalTop": 0, "complementaryToOriginalBottom": 0}}
```
