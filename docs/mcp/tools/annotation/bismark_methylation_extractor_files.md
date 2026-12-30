# bismark_methylation_extractor_files

Bismark methylation extractor context files.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_methylation_extractor_files` |
| **Method ID** | `EpigeneticsAnalyzer.ToBismarkCallFiles` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Builds the context files of bismark_methylation_extractor (CpG_context_<sample>.txt, CHG_context_<sample>.txt, CHH_context_<sample>.txt, in the order the extractor hands them to bismark2bedGraph) from per-chromosome methylation sites such as the output of methylation_from_bisulfite_reads: every site gives one aggregated call row (chromosome, 1-based position = 0-based site position + 1, methylated = round(level x coverage), unmethylated = coverage - methylated). Contexts without sites are omitted; other site types are ignored. Pass the files as callFiles to bismark_bedgraph.

Chained into bismark_bedgraph (`callFiles`), the files of the 256-read non-directional corpus give the bedGraph and coverage files of the Perl `bismark_methylation_extractor` + `bismark2bedGraph` of Bismark v0.24.2 line for line (default cutoff and `--CX --cutoff 2`; `bismark_postalign_bedgraph_oracle.tsv.gz`).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkReports.cs#L616](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkReports.cs#L616)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Methylation sites per chromosome (0-based positions) |
| `sample` | string | No (default sample) | Sample part of the file names |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `files` | array | Context files (CpG, CHG, CHH order; empty contexts omitted): name and the aggregated per-cytosine calls (1-based position) |

## Errors

| Code | Message |
|------|---------|
| 1003 | A chromosome needs a name and its sites |
| 1003 | Duplicate chromosome |
| 1003 | Unknown methylation type |

## Examples

### Example 1: CpG and CHH sites of two chromosomes

**Request:**
```json
{"chromosomes": [{"chromosome": "chr1", "sites": [{"position": 9, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 4}, {"position": 12, "type": "CHH", "context": "CAT", "methylationLevel": 0.25, "coverage": 4}]}, {"chromosome": "chr2", "sites": [{"position": 0, "type": "CpG", "context": "CG", "methylationLevel": 1.0, "coverage": 2}]}], "sample": "s1"}
```

**Response:**
```json
{"files": [{"name": "CpG_context_s1.txt", "calls": [{"chromosome": "chr1", "position": 10, "methylated": 2, "unmethylated": 2}, {"chromosome": "chr2", "position": 1, "methylated": 2, "unmethylated": 0}]}, {"name": "CHH_context_s1.txt", "calls": [{"chromosome": "chr1", "position": 13, "methylated": 1, "unmethylated": 3}]}]}
```

## Performance

- **Time Complexity:** O(S) in the number of sites

## See Also

- [bismark_bedgraph](bismark_bedgraph.md)
- [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md)
- [bismark_methylation_calls](bismark_methylation_calls.md)
