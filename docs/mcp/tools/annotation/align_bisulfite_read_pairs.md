# align_bisulfite_read_pairs

Bismark-style paired-end alignment of bisulfite read pairs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `align_bisulfite_read_pairs` |
| **Method ID** | `EpigeneticsAnalyzer.AlignBisulfiteReadPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Align paired-end bisulfite reads like bismark --bowtie2 -1 -2 (v0.24.2): Bowtie 2 in pair mode (--no-mixed --no-discordant --dovetail, -I/-X) on up to four converted instances (directional OT+OB, PBAT CTOT+CTOB, non-directional all four), the pair kept by the best sum of the mates' scores (Bismark check_results_paired_end, equal to the real tool on 359 pairs x 3 library modes) with Bismark's pair MAPQ. Returns per pair status, chromosome, both 0-based positions and CIGARs, both scores, the pair score sum, second-best sum, MAPQ and the --non_bs_mm counts of both mates, optionally the two --ambig_bam records of ambiguous pairs, the mapping report and the --un / --ambiguous routing. Local alignment (--local), --phred64-quals, -L -N -D -R, --rdg and --rfg, -I and -X and --no_dovetail are exposed. The two converted genomes are indexed once and shared by every pair (the index is not rebuilt per pair).  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

See also: [align_bisulfite_reads](align_bisulfite_reads.md), [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BisulfiteAlignment.Paired.cs#L102](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteAlignment.Paired.cs#L102)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `pairs` | array | Yes | Read pairs (name, mate 1 and mate 2 sequences in sequencing orientation, optional qualities) |
| `library` | string | No (default Directional) | Library: Directional (default), NonDirectional or Pbat |
| `scoreMinIntercept` | number | No | Bismark --score_min intercept; default 0 end-to-end, 20 local |
| `scoreMinSlope` | number | No | Bismark --score_min slope; default -0.2 end-to-end, 8 local |
| `local` | boolean | No (default false) | Bismark --local |
| `phred64` | boolean | No (default false) | Bismark --phred64-quals |
| `minFragmentLength` | integer | No (default 0) | Bismark -I / --minins: minimum fragment length; default 0 |
| `maxFragmentLength` | integer | No (default 500) | Bismark -X / --maxins: maximum fragment length; default 500 (must stay below the 1000 N spacer between chromosomes) |
| `dovetail` | boolean | No (default true) | Bismark --no_dovetail turns this off: a mate may extend past the start of the other; default true |
| `seedLength` | integer | No | Bismark -L; default 22 / 20 local |
| `seedMismatches` | integer | No (default 0) | Bismark -N; default 0 |
| `maxDpFailures` | integer | No (default 15) | Bismark -D; default 15 |
| `reseeds` | integer | No (default 2) | Bismark -R; default 2 |
| `readGapOpen` | integer | No (default 5) | Bismark --rdg open; default 5 |
| `readGapExtend` | integer | No (default 3) | Bismark --rdg extend; default 3 |
| `referenceGapOpen` | integer | No (default 5) | Bismark --rfg open; default 5 |
| `referenceGapExtend` | integer | No (default 3) | Bismark --rfg extend; default 3 |
| `includeAmbiguousRecords` | boolean | No (default false) | Return the --ambig_bam records of pairs ambiguous within one instance |
| `writeUnmapped` | boolean | No (default false) | Bismark --un |
| `writeAmbiguous` | boolean | No (default false) | Bismark --ambiguous |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignments[]` | object | `pairName`, `status` (Unique / Unaligned / Ambiguous / ContextUnavailable), `chromosome`, `position1` / `position2` (0-based), `referenceEnd1` / `referenceEnd2`, `strand` (OT / OB / CTOT / CTOB), `cigar1` / `cigar2`, `score1` / `score2`, `score` (sum), `secondBestScore` (second-best sum), `mapq`, `nonBisulfiteMismatches1` / `nonBisulfiteMismatches2` (--non_bs_mm XA / XB), `ambiguousRecord` (--ambig_bam records); the alignment fields are null unless the pair is unique |
| `report` | object | Bismark mapping-report counts (`sequences`, `uniqueBest`, `unaligned`, `ambiguous`, `contextUnavailable` and the unique pairs per strand) |
| `routing` | object | `unmapped` and `ambiguous` pair names (--un / --ambiguous) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give at least one reference chromosome |
| 1003 | library must be one of: 'Directional', 'NonDirectional', 'Pbat' |
| 1003 | Invalid chromosome name / sequence, pair name / mate sequence / qualities, score_min, fragment limits or context |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### Example 1: A unique OT pair and an unaligned pair, routed with --un

```json
{"tool": "align_bisulfite_read_pairs", "arguments": {"chromosomes": [{"name": "chrT", "sequence": "TTGACTCAGTTAGGCATCGATCCAGTACGTTAACGGATCAGTCATGACCTTAGGCAATCGACTAGCTTAGGATACGCATTCGAACTGATCAGGTCATTCGGACTAACGTAGCATGGTCCAATGCAGATTCGTACCAGTAGGCTTACAAGCTATGGCCATAGTCAGTTCAGGATCGTACAG"}], "pairs": [{"name": "p1", "sequence1": "TAGGTATTGATTTAGTACGTTAATGGATCAGTTATGATTTTAGGT", "sequence2": "TAATCCAAATAACCTAATCAATTCAAATACATATCCTAAACTAAT"}, {"name": "junk", "sequence1": "ACGTACGTTTGCAGCATCGACGGGATTACACATACG", "sequence2": "GTTTAGCATTAGCATGCATGCAGGGATCGATTAGAT"}], "writeUnmapped": true}}
```

**Response:**
```json
{"alignments": [{"pairName": "p1", "status": "Unique", "chromosome": "chrT", "position1": 10, "position2": 60, "referenceEnd1": 55, "referenceEnd2": 105, "strand": "OT", "cigar1": "45M", "cigar2": "45M", "score1": 0, "score2": 0, "score": 0, "mapq": 42, "nonBisulfiteMismatches1": 0, "nonBisulfiteMismatches2": 0}, {"pairName": "junk", "status": "Unaligned"}], "report": {"sequences": 2, "uniqueBest": 1, "unaligned": 1, "ambiguous": 0, "contextUnavailable": 0, "originalTop": 1, "originalBottom": 0, "complementaryToOriginalTop": 0, "complementaryToOriginalBottom": 0}, "routing": {"unmapped": ["junk"], "ambiguous": []}}
```
