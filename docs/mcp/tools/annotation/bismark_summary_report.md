# bismark_summary_report

bismark2summary: the tab-delimited summary table of several Bismark samples.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_summary_report` |
| **Method ID** | `EpigeneticsAnalyzer.FormatBismarkSummaryReport` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The tab-delimited summary table (bismark_summary_report.txt) of bismark2summary (v0.24.2): one row per sample with the read counts (total, aligned, unaligned, ambiguous, no genomic sequence, duplicates removed, unique remaining) and cytosine counts (total, methylated / unmethylated CpG, CHG, CHH) read from the texts of its alignment report, deduplication report and splitting report (the last matching line of a report wins; the deduplication report replaces the aligned count, the splitting report the methylation counts; values absent from every report stay empty). The HTML page of the script is a presentation of this table and is not produced. A BAM file name ending in _pe.bam selects the paired-end report wording.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkSummary.cs#L26](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkSummary.cs#L26)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array | Yes | Samples: BAM file name as given to bismark2summary, text of the alignment report, optional text of the deduplication report and of the splitting report |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string |  |

## Errors

| Code | Message |
|------|---------|
| 1003 | A BAM file name does not end in .bam |

## Examples

### One single-end sample from its alignment report

Input:

```json
{
  "samples": [
    {
      "bamFile": "reads_bismark_bt2.bam",
      "alignmentReport": "Bismark report for: reads.fq (version: v0.24.2)\nFinal Alignment report\n======================\nSequences analysed in total:\t100\nNumber of alignments with a unique best hit from the different alignments:\t60\nMapping efficiency:\t60.0%\nSequences with no alignments under any condition:\t30\nSequences did not map uniquely:\t8\nSequences which were discarded because genomic sequence could not be extracted:\t2\n\nFinal Cytosine Methylation Report\n=================================\nTotal number of C's analysed:\t300\n\nTotal methylated C's in CpG context:\t40\nTotal methylated C's in CHG context:\t5\nTotal methylated C's in CHH context:\t10\nTotal unmethylated C's in CpG context:\t20\nTotal unmethylated C's in CHG context:\t75\nTotal unmethylated C's in CHH context:\t150\n"
    }
  ]
}
```

Output:

```json
{
  "text": "File\tTotal Reads\tAligned Reads\tUnaligned Reads\tAmbiguously Aligned Reads\tNo Genomic Sequence\tDuplicate Reads (removed)\tUnique Reads (remaining)\tTotal Cs\tMethylated CpGs\tUnmethylated CpGs\tMethylated chgs\tUnmethylated chgs\tMethylated CHHs\tUnmethylated CHHs\nreads_bismark_bt2.bam\t100\t60\t30\t8\t2\t\t\t300\t40\t20\t5\t75\t10\t150\n"
}
```

## Performance

- **Time Complexity:** linear in the sizes of the aligned input (the alignment dominates)

## See Also

- [bismark_alignment_report](bismark_alignment_report.md)
- [bismark_methylation_extractor_files](bismark_methylation_extractor_files.md)
