# parasail_stats_command

parasail_stats 2.6.2 - sequence file statistics

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `parasail_stats_command` |
| **Method ID** | `ParasailStatsProgram.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The program parasail_stats of parasail 2.6.2 (parasail_stats file) as a function of its command line and the files it names (ParasailStatsProgram.Run): for a FASTA / FASTQ file, plain or gzip-compressed, the sequence count, character count, shortest, longest, mean length and standard deviation of the lengths (parasail's sample values, Welford). The records are those kseq reads; a gzip file is read as zlib's gzread reads it in calls of 16384 bytes, so a truncated or damaged one gives what the program still reads. A file name starting with stdin reads the standard input. Returns the exit status, standard output and standard error with the program's messages. VERIFICATION: exit status, standard output and standard error equal the Ubuntu parasail_stats 2.6.2 on recorded command lines, damaged gzip files among them.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/ParasailStatsProgram.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/ParasailStatsProgram.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: `scripts/alignment/generate_parasail_stats_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The command-line arguments of parasail_stats, one per element: the file name. |
| `files` | object | No | The text of the input files the arguments name: file name -> FASTA / FASTQ text. |
| `binaryFiles` | object | No | Binary input files (for example gzip-compressed FASTA): file name -> base64. |
| `standardInput` | string | No | Text piped to the program (read when the file name starts with stdin). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `exitCode` | integer | 0 = success, 1 = the usage message (missing or unreadable file, wrong number of arguments). |
| `stdout` | string | The six statistics lines. |
| `stderr` | string | The messages of the program. |

## Errors

| Code | Message |
|------|---------|
| 1001 | arguments is null or holds a null argument, or a binary file is not base64 |
| 1002 | (none: a refused command line is exit status 1 with the reason in `stderr`) |

## Examples

### Example 1: Statistics of three records

**Tool Call:**
```json
{
  "tool": "parasail_stats_command",
  "arguments": {
    "arguments": [
      "t.fa"
    ],
    "files": {
      "t.fa": ">a\nACGT\n>b\nACGTACGT\n>c\n"
    }
  }
}
```

**Response:**
```json
{
  "exitCode": 0,
  "stdout": "           sequence count: 3\n          character count: 12\n        shortest sequence: 0\n         longest sequence: 8\n     sequence length mean: 4.000000\n   sequence length stddev: 4.000000\n",
  "stderr": ""
}
```

## See Also

- [parasail_aligner_command](parasail_aligner_command.md)
- [parasail_ssw](parasail_ssw.md)
