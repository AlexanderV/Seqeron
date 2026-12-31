# methylation_from_bisulfite_read_pairs

Bismark paired-end alignment followed by the paired methylation extractor.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `methylation_from_bisulfite_read_pairs` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReadPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The Bismark chain for paired-end reads: align_bisulfite_read_pairs, then the methylation extractor in paired mode on the uniquely aligned pairs (per-cytosine calls per chromosome; the overlap of the mates is counted once unless includeOverlap, as bismark_methylation_extractor -p; gapped mates included, 0 differences from the real extractor on 359 pairs; per-mate 5'/3' trimming and a base-quality filter). The alignment options of align_bisulfite_read_pairs apply.  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

See also: [align_bisulfite_reads](align_bisulfite_reads.md), [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BisulfiteAlignment.Paired.cs#L422](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteAlignment.Paired.cs#L422)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `pairs` | array | Yes | Read pairs (name, mate 1 and mate 2 sequences, optional qualities) |
| `library` | string | No (default Directional) | Library: Directional (default), NonDirectional or Pbat |
| `contexts` | array | No | Contexts to report: any of CpG, CHG, CHH; default ["CpG"] |
| `scoreMinIntercept` | number | No | Bismark --score_min intercept; default 0 end-to-end, 20 local |
| `scoreMinSlope` | number | No | Bismark --score_min slope; default -0.2 end-to-end, 8 local |
| `ignoreFivePrime` | integer | No (default 0) | Bases ignored at the 5' end of mate 1 (--ignore); default 0 |
| `ignoreThreePrime` | integer | No (default 0) | Bases ignored at the 3' end of mate 1 (--ignore_3prime); default 0 |
| `ignoreFivePrimeRead2` | integer | No (default 0) | Bases ignored at the 5' end of mate 2 (--ignore_r2); default 0 |
| `ignoreThreePrimeRead2` | integer | No (default 0) | Bases ignored at the 3' end of mate 2 (--ignore_3prime_r2); default 0 |
| `includeOverlap` | boolean | No (default false) | Count the bases of the overlap of the mates twice (--include_overlap); default false |
| `minBaseQuality` | integer | No (default 0) | Skip calls of bases with Phred quality below this value; default 0 = off |
| `local` | boolean | No (default false) | Bismark --local |
| `phred64` | boolean | No (default false) | Bismark --phred64-quals |
| `minFragmentLength` | integer | No (default 0) | Bismark -I; default 0 |
| `maxFragmentLength` | integer | No (default 500) | Bismark -X; default 500 |
| `dovetail` | boolean | No (default true) | Dovetail pairs allowed (Bismark default); false = --no_dovetail |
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
| `chromosomes[]` | object | `chromosome` and `sites[]` (`position`, `type`, `context`, `methylationLevel`, `coverage`, `reverseStrand`), every chromosome of the reference present |
| `report` | object | Mapping-report counts of the pair alignment |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give at least one reference chromosome |
| 1003 | library must be one of: 'Directional', 'NonDirectional', 'Pbat' |
| 1003 | Invalid chromosome name / sequence, pair name / mate sequence / qualities, score_min, fragment limits or context |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### Example 1: CpG, CHG and CHH calls of one OT pair

```json
{"tool": "methylation_from_bisulfite_read_pairs", "arguments": {"chromosomes": [{"name": "chrT", "sequence": "TTGACTCAGTTAGGCATCGATCCAGTACGTTAACGGATCAGTCATGACCTTAGGCAATCGACTAGCTTAGGATACGCATTCGAACTGATCAGGTCATTCGGACTAACGTAGCATGGTCCAATGCAGATTCGTACCAGTAGGCTTACAAGCTATGGCCATAGTCAGTTCAGGATCGTACAG"}], "pairs": [{"name": "p1", "sequence1": "TAGGTATTGATTTAGTACGTTAATGGATCAGTTATGATTTTAGGT", "sequence2": "TAATCCAAATAACCTAATCAATTCAAATACATATCCTAAACTAAT"}], "contexts": ["CpG", "CHG", "CHH"]}}
```

**Response:**
```json
{"chromosomes": [{"chromosome": "chrT", "sites": [{"position": 14, "type": "CHH", "context": "CAT", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 17, "type": "CpG", "context": "CGA", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 21, "type": "CHH", "context": "CCA", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 22, "type": "CHG", "context": "CAG", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 27, "type": "CpG", "context": "CGT", "methylationLevel": 1, "coverage": 1, "reverseStrand": false}, {"position": 33, "type": "CpG", "context": "CGG", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 38, "type": "CHG", "context": "CAG", "methylationLevel": 1, "coverage": 1, "reverseStrand": false}, {"position": 42, "type": "CHH", "context": "CAT", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 47, "type": "CHH", "context": "CCT", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 48, "type": "CHH", "context": "CTT", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 54, "type": "CHH", "context": "CAA", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 61, "type": "CHH", "context": "CTA", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 65, "type": "CHH", "context": "CTT", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 74, "type": "CpG", "context": "CGC", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 76, "type": "CHH", "context": "CAT", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 80, "type": "CpG", "context": "CGA", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 84, "type": "CHG", "context": "CTG", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 89, "type": "CHG", "context": "CAG", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 94, "type": "CHH", "context": "CAT", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 98, "type": "CpG", "context": "CGG", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}, {"position": 102, "type": "CHH", "context": "CTA", "methylationLevel": 0, "coverage": 1, "reverseStrand": false}]}], "report": {"sequences": 1, "uniqueBest": 1, "unaligned": 0, "ambiguous": 0, "contextUnavailable": 0, "originalTop": 1, "originalBottom": 0, "complementaryToOriginalTop": 0, "complementaryToOriginalBottom": 0}}
```
