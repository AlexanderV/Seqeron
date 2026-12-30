# bismark_cytosine_report

Bismark coverage2cytosine: genome-wide cytosine report, NOMe-seq, merged CpG, `--split_by_chromosome`, `--gzip`.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_cytosine_report` |
| **Method ID** | `EpigeneticsAnalyzer.GenerateCytosineReport` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bismark coverage2cytosine: from a Bismark coverage file (chromosome, start, end, percent, methylated, unmethylated; 1-based) and the reference genome write the genome-wide cytosine report (chromosome, position, strand, methylated, unmethylated, C-context CG/CHG/CHH, trinucleotide; both strands, covered or not) and the context summary. Options as the script: cxContext (--CX), zeroBased, coverageThreshold, tetraContext (--ff), nomeSeq (--nome-seq: GpC report, NOMe CpG report with upstream A/T only, coverage threshold >= 1), gcContext (--gc), mergeCpG (--merge_CpG) with discordance 1..100 (--discordance), drach (--drach: m6A DRACH motifs, covered chromosomes). Genome sequence is case-insensitive. Combinations the script rejects raise an error. splitByChromosome (--split_by_chromosome) and gzip (--gzip) additionally return, in `files`, the output files of the script with the names it derives from outputName.

See also: [bismark_bedgraph](bismark_bedgraph.md) (produces the coverage), [merge_methylation_strands](merge_methylation_strands.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkCytosineReport.cs#L192](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkCytosineReport.cs#L192)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `coverage` | array | Yes | Lines of the coverage file (.bismark.cov) |
| `cxContext` | boolean | No (default false) | Report all three contexts (--CX) instead of CpG only |
| `zeroBased` | boolean | No (default false) | 0-based positions in the report (--zero_based) |
| `coverageThreshold` | integer | No (default 0) | Report only cytosines with at least this many calls (--coverage_threshold) |
| `tetraContext` | boolean | No (default false) | Add the tetra- and penta-nucleotide columns (--ff) |
| `nomeSeq` | boolean | No (default false) | NOMe-seq (--nome-seq) |
| `gcContext` | boolean | No (default false) | Also write the GpC report (--gc) |
| `mergeCpG` | boolean | No (default false) | Merge the two strands of every CpG (--merge_CpG) |
| `discordance` | integer | No | With mergeCpG: write CpGs whose strands differ by more than this percentage (1..100) to the discordant file |
| `drach` | boolean | No (default false) | m6A DRACH report instead of the cytosine report (--drach) |
| `splitByChromosome` | boolean | No (default false) | One report per chromosome (--split_by_chromosome); with it, or with gzip, the result lists the script's output files in `files` |
| `gzip` | boolean | No (default false) | gzip compressed output files (--gzip): names end in .gz and carry the gzip bytes as base64 |
| `outputName` | string | No (default x) | The -o/--output name the file names derive from (`files`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `report` | string | The .CpG_report.txt / .CX_report.txt / .NOMe.CpG_report.txt text |
| `contextSummary` | string | The cytosine_context_summary.txt text (every context x upstream base) |
| `nomeCoverage` | string | The .NOMe.CpG.cov text (--nome-seq) |
| `gpCReport` | string | The GpC report (--gc / --nome-seq) |
| `gpCCoverage` | string | The .GpC.cov text |
| `mergedCpGCoverage` | string | The merged_CpG_evidence.cov text (--merge_CpG) |
| `discordantCpGCoverage` | string | The discordant_CpG_evidence.cov text (--discordance) |
| `drachReport` | string | The _DRACH_report.txt text (--drach) |
| `drachCoverage` | string | The _DRACH.cov text (--drach) |
| `files` | array or null | With splitByChromosome or gzip: the script's output files `{name, text, gzipBase64}` (names as the script derives them from outputName, e.g. `x.chrA.CpG_report.txt.gz`; `gzipBase64` only for .gz names; all but the last context summary are empty, as in the script) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give at least one reference chromosome |
| 1003 | Option combination the script rejects (CX with merge or nome-seq, merge with nome-seq or a threshold, discordance without merge or outside 1..100, negative threshold) or duplicate chromosome names |

## Examples

### CpG report of a 12-base chromosome with two covered CpG strands

```json
{
  "chromosomes": [
    {
      "name": "c",
      "sequence": "aacgtcgcgaaa"
    }
  ],
  "coverage": [
    "c\t3\t3\t100.000000\t2\t0",
    "c\t4\t4\t0.000000\t0\t1"
  ]
}
```

Output:

```json
{
  "report": "c\t3\t+\t2\t0\tCG\tCGT\nc\t4\t-\t0\t1\tCG\tCGT\nc\t6\t+\t0\t0\tCG\tCGC\nc\t7\t-\t0\t0\tCG\tCGA\nc\t8\t+\t0\t0\tCG\tCGA\nc\t9\t-\t0\t0\tCG\tCGC\n",
  "contextSummary": "upstream\tC-context\tfull context\tcount methylated\tcount unmethylated\tpercent methylation\nA\tCAA\tACAA\t0\t0\tN/A\nC\tCAA\tCCAA\t0\t0\tN/A\nG\tCAA\tGCAA\t0\t0\tN/A\nT\tCAA\tTCAA\t0\t0\tN/A\nA\tCAC\tACAC\t0\t0\tN/A\nC\tCAC\tCCAC\t0\t0\tN/A\nG\tCAC\tGCAC\t0\t0\tN/A\nT\tCAC\tTCAC\t0\t0\tN/A\nA\tCAG\tACAG\t0\t0\tN/A\nC\tCAG\tCCAG\t0\t0\tN/A\nG\tCAG\tGCAG\t0\t0\tN/A\nT\tCAG\tTCAG\t0\t0\tN/A\nA\tCAT\tACAT\t0\t0\tN/A\nC\tCAT\tCCAT\t0\t0\tN/A\nG\tCAT\tGCAT\t0\t0\tN/A\nT\tCAT\tTCAT\t0\t0\tN/A\nA\tCCA\tACCA\t0\t0\tN/A\nC\tCCA\tCCCA\t0\t0\tN/A\nG\tCCA\tGCCA\t0\t0\tN/A\nT\tCCA\tTCCA\t0\t0\tN/A\nA\tCCC\tACCC\t0\t0\tN/A\nC\tCCC\tCCCC\t0\t0\tN/A\nG\tCCC\tGCCC\t0\t0\tN/A\nT\tCCC\tTCCC\t0\t0\tN/A\nA\tCCG\tACCG\t0\t0\tN/A\nC\tCCG\tCCCG\t0\t0\tN/A\nG\tCCG\tGCCG\t0\t0\tN/A\nT\tCCG\tTCCG\t0\t0\tN/A\nA\tCCT\tACCT\t0\t0\tN/A\nC\tCCT\tCCCT\t0\t0\tN/A\nG\tCCT\tGCCT\t0\t0\tN/A\nT\tCCT\tTCCT\t0\t0\tN/A\nA\tCGA\tACGA\t0\t0\tN/A\nC\tCGA\tCCGA\t0\t0\tN/A\nG\tCGA\tGCGA\t0\t0\tN/A\nT\tCGA\tTCGA\t0\t0\tN/A\nA\tCGC\tACGC\t0\t0\tN/A\nC\tCGC\tCCGC\t0\t0\tN/A\nG\tCGC\tGCGC\t0\t0\tN/A\nT\tCGC\tTCGC\t0\t0\tN/A\nA\tCGG\tACGG\t0\t0\tN/A\nC\tCGG\tCCGG\t0\t0\tN/A\nG\tCGG\tGCGG\t0\t0\tN/A\nT\tCGG\tTCGG\t0\t0\tN/A\nA\tCGT\tACGT\t2\t1\t66.67\nC\tCGT\tCCGT\t0\t0\tN/A\nG\tCGT\tGCGT\t0\t0\tN/A\nT\tCGT\tTCGT\t0\t0\tN/A\nA\tCTA\tACTA\t0\t0\tN/A\nC\tCTA\tCCTA\t0\t0\tN/A\nG\tCTA\tGCTA\t0\t0\tN/A\nT\tCTA\tTCTA\t0\t0\tN/A\nA\tCTC\tACTC\t0\t0\tN/A\nC\tCTC\tCCTC\t0\t0\tN/A\nG\tCTC\tGCTC\t0\t0\tN/A\nT\tCTC\tTCTC\t0\t0\tN/A\nA\tCTG\tACTG\t0\t0\tN/A\nC\tCTG\tCCTG\t0\t0\tN/A\nG\tCTG\tGCTG\t0\t0\tN/A\nT\tCTG\tTCTG\t0\t0\tN/A\nA\tCTT\tACTT\t0\t0\tN/A\nC\tCTT\tCCTT\t0\t0\tN/A\nG\tCTT\tGCTT\t0\t0\tN/A\nT\tCTT\tTCTT\t0\t0\tN/A\n",
  "nomeCoverage": "",
  "gpCReport": "",
  "gpCCoverage": "",
  "mergedCpGCoverage": "",
  "discordantCpGCoverage": "",
  "drachReport": "",
  "drachCoverage": ""
}
```

### NOMe-seq: only CpGs after A or T, with the GpC report

```json
{
  "chromosomes": [
    {
      "name": "c",
      "sequence": "ATCGGCATCGAGCAACGT"
    }
  ],
  "coverage": [
    "c\t3\t3\t100.000000\t3\t0",
    "c\t9\t9\t50.000000\t1\t1",
    "c\t5\t5\t0.000000\t0\t2"
  ],
  "nomeSeq": true
}
```

Output:

```json
{
  "report": "c\t3\t+\t3\t0\tCG\tCGG\nc\t9\t+\t1\t1\tCG\tCGA\n",
  "contextSummary": "upstream\tC-context\tfull context\tcount methylated\tcount unmethylated\tpercent methylation\nA\tCAA\tACAA\t0\t0\tN/A\nC\tCAA\tCCAA\t0\t0\tN/A\nG\tCAA\tGCAA\t0\t0\tN/A\nT\tCAA\tTCAA\t0\t0\tN/A\nA\tCAC\tACAC\t0\t0\tN/A\nC\tCAC\tCCAC\t0\t0\tN/A\nG\tCAC\tGCAC\t0\t0\tN/A\nT\tCAC\tTCAC\t0\t0\tN/A\nA\tCAG\tACAG\t0\t0\tN/A\nC\tCAG\tCCAG\t0\t0\tN/A\nG\tCAG\tGCAG\t0\t0\tN/A\nT\tCAG\tTCAG\t0\t0\tN/A\nA\tCAT\tACAT\t0\t0\tN/A\nC\tCAT\tCCAT\t0\t0\tN/A\nG\tCAT\tGCAT\t0\t0\tN/A\nT\tCAT\tTCAT\t0\t0\tN/A\nA\tCCA\tACCA\t0\t0\tN/A\nC\tCCA\tCCCA\t0\t0\tN/A\nG\tCCA\tGCCA\t0\t0\tN/A\nT\tCCA\tTCCA\t0\t0\tN/A\nA\tCCC\tACCC\t0\t0\tN/A\nC\tCCC\tCCCC\t0\t0\tN/A\nG\tCCC\tGCCC\t0\t0\tN/A\nT\tCCC\tTCCC\t0\t0\tN/A\nA\tCCG\tACCG\t0\t0\tN/A\nC\tCCG\tCCCG\t0\t0\tN/A\nG\tCCG\tGCCG\t0\t2\t0.00\nT\tCCG\tTCCG\t0\t0\tN/A\nA\tCCT\tACCT\t0\t0\tN/A\nC\tCCT\tCCCT\t0\t0\tN/A\nG\tCCT\tGCCT\t0\t0\tN/A\nT\tCCT\tTCCT\t0\t0\tN/A\nA\tCGA\tACGA\t0\t0\tN/A\nC\tCGA\tCCGA\t0\t0\tN/A\nG\tCGA\tGCGA\t0\t0\tN/A\nT\tCGA\tTCGA\t1\t1\t50.00\nA\tCGC\tACGC\t0\t0\tN/A\nC\tCGC\tCCGC\t0\t0\tN/A\nG\tCGC\tGCGC\t0\t0\tN/A\nT\tCGC\tTCGC\t0\t0\tN/A\nA\tCGG\tACGG\t0\t0\tN/A\nC\tCGG\tCCGG\t0\t0\tN/A\nG\tCGG\tGCGG\t0\t0\tN/A\nT\tCGG\tTCGG\t3\t0\t100.00\nA\tCGT\tACGT\t0\t0\tN/A\nC\tCGT\tCCGT\t0\t0\tN/A\nG\tCGT\tGCGT\t0\t0\tN/A\nT\tCGT\tTCGT\t0\t0\tN/A\nA\tCTA\tACTA\t0\t0\tN/A\nC\tCTA\tCCTA\t0\t0\tN/A\nG\tCTA\tGCTA\t0\t0\tN/A\nT\tCTA\tTCTA\t0\t0\tN/A\nA\tCTC\tACTC\t0\t0\tN/A\nC\tCTC\tCCTC\t0\t0\tN/A\nG\tCTC\tGCTC\t0\t0\tN/A\nT\tCTC\tTCTC\t0\t0\tN/A\nA\tCTG\tACTG\t0\t0\tN/A\nC\tCTG\tCCTG\t0\t0\tN/A\nG\tCTG\tGCTG\t0\t0\tN/A\nT\tCTG\tTCTG\t0\t0\tN/A\nA\tCTT\tACTT\t0\t0\tN/A\nC\tCTT\tCCTT\t0\t0\tN/A\nG\tCTT\tGCTT\t0\t0\tN/A\nT\tCTT\tTCTT\t0\t0\tN/A\n",
  "nomeCoverage": "c\t3\t3\t100.000000\t3\t0\nc\t9\t9\t50.000000\t1\t1\n",
  "gpCReport": "c\t5\t-\t0\t2\tCHG\tCCG\n",
  "gpCCoverage": "c\t5\t5\t0.000000\t0\t2\n",
  "mergedCpGCoverage": "",
  "discordantCpGCoverage": "",
  "drachReport": "",
  "drachCoverage": ""
}
```
