# nome_filtering

Bismark NOMe_filtering: per-read NOMe-seq counts (CpG in ACG / TCG context, GC context) from the --yacht extractor output.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `nome_filtering` |
| **Method ID** | `EpigeneticsAnalyzer.FilterNomeSeq` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bismark NOMe_filtering (v0.24.2): reads the any_C_context_* file of bismark_methylation_extractor_files with yacht = true (read name, +/-, chromosome, position, call, read start, read end, orientation) and the genome, groups the calls of consecutive identical read names into reads and counts per read the calls at NOMe-seq positions: CpGs only in A-CG or T-CG context (methylated / unmethylated), and cytosines of GC context (G-C-A, G-C-C, G-C-T; not CpG) as the nucleosome-accessibility signal; a call counts only when its context letter agrees with the genome context. A read is suitable when it has two more bases on both sides on the chromosome, judged as the script does (start - 2 > 1 and chromosome length >= start - 2 + read length + 4, with start the first column, the right end of a reverse read); unsuitable reads and reads of unknown chromosomes give no row. Returns the reads and the text of the script's output file (header ReadID Chr Start End meth_CG unmeth_CG meth_GC unmeth_GC; <input>.manOwar.txt.gz on disk, always gzip compressed).

See also: [bismark_methylation_extractor_files](bismark_methylation_extractor_files.md) (`yacht` writes the input), [bismark_bedgraph](bismark_bedgraph.md).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkNome.cs#L36](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkNome.cs#L36)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names; the names are the first word of the FastA headers) |
| `extractorLines` | array | Yes | Lines of the any_C_context_* file written with --yacht (the version header line is skipped) |
| `inputName` | string | No (default "any_C_context_reads_bismark_bt2.txt") | Name of the extractor file given to the script; the output name derives from it |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads[]` | object | One row per suitable read: `readId`, `chromosome`, `start`, `end` (left to right), `methylatedCpG`, `unmethylatedCpG`, `methylatedGpC`, `unmethylatedGpC` |
| `fileName` | string | Name of the script's output file (`<input>.manOwar.txt.gz`) |
| `text` | string | The (uncompressed) text of that file: header line and one line per read |

## Errors

| Code | Message |
|------|---------|
| 1003 | No read in the file (the script stops: no last read was defined); a line with fewer than 8 columns (a file written without --yacht), a bad strand sign or a non-integer position; no chromosome given |

## Examples

### One read of 5..40 over ACG, GCG, GCA, CCG and GCC

```json
{
  "chromosomes": [
    {
      "name": "c",
      "sequence": "TTTTACGTTTTGCGTTTTGCATTTTCCGTTTTGCCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"
    }
  ],
  "extractorLines": [
    "Bismark methylation extractor version v0.24.2",
    "r1\t+\tc\t6\tZ\t5\t40\t+",
    "r1\t-\tc\t13\tz\t5\t40\t+",
    "r1\t-\tc\t20\th\t5\t40\t+",
    "r1\t+\tc\t27\tZ\t5\t40\t+",
    "r1\t+\tc\t34\tH\t5\t40\t+"
  ]
}
```

Output:

```json
{
  "reads": [
    {
      "readId": "r1",
      "chromosome": "c",
      "start": 5,
      "end": 40,
      "methylatedCpG": 1,
      "unmethylatedCpG": 0,
      "methylatedGpC": 1,
      "unmethylatedGpC": 1
    }
  ],
  "fileName": "any_C_context_reads_bismark_bt2.manOwar.txt.gz",
  "text": "ReadID\tChr\tStart\tEnd\tmeth_CG\tunmeth_CG\tmeth_GC\tunmeth_GC\nr1\tc\t5\t40\t1\t0\t1\t1\n"
}
```
