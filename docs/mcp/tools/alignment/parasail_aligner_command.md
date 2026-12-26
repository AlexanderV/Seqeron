# parasail_aligner_command

command line (FASTA / FASTQ files)

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `parasail_aligner_command` |
| **Method ID** | `ParasailAlignerProgram.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The program parasail_aligner of parasail 2.6.2 as a function of its command line and the files it names (ParasailAlignerProgram.Run): parasail_aligner [-a funcname] [-c cutoff] [-x] [-e gap_extend] [-o gap_open] [-m matrix] [-d] [-M match] [-X mismatch] [-k band] [-f file] [-q query_file] [-g output_file] [-O EMBOSS|SSW|SAM|SAMH] [-A aliases] [-t threads] [-b batch_size] [-r memory_budget] [-l AOL] [-s SIM] [-i OS] [-E] [-G] [-p] [-C] [-v] [-V] [-h]: all-against-all or query-against-database alignment of FASTA / FASTQ records (optionally gzip-compressed) with the suffix-array exact-match prefilter (-x turns it off), the CSV output (statistics, plain, edge list, graph), the EMBOSS, SSW, SAM and SAMH formats, the table files of the _table functions, the matrix files, the verbose report (-v; times are printed as 0.0000) and the program's messages, including those of the calls parasail refuses and its crashes (exit 1, unflushed output lost). Where parasail reads memory outside its buffers the run is refused with a message of its own. Returns the exit status, standard output, standard error and the written files (-g, default parasail.csv). VERIFICATION: exit status, standard output, standard error and the files equal the Ubuntu parasail_aligner 2.6.2 on recorded command lines.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/ParasailAlignerProgram.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/ParasailAlignerProgram.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: `scripts/alignment/generate_parasail_library_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The command-line arguments of parasail_aligner, one per element (for example ["-f", "db.fa", "-x", "-a", "sw_trace_striped_16", "-O", "SAMH"]). |
| `files` | object | No | The text of the input files the arguments name: file name -> text (FASTA / FASTQ / matrix). |
| `binaryFiles` | object | No | Binary input files (for example gzip-compressed FASTA): file name -> base64. |
| `standardInput` | string | No | Text piped to the program: it reads it as the -f file, or as the -q file when -f is given. |
| `instructionSet` | string | No | Vector width of the dispatching function names: avx2 (default) or sse41 / sse2. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `exitCode` | integer | 0 = success, 1 = the program stops with an error or crashes. |
| `stdout` | string | Standard output: the -v report, --help, the results when -g is stdout-like. |
| `stderr` | string | The messages of the program and of the parasail library. |
| `files` | object<string,string> | The files the program wrote (-g, default parasail.csv; parasail_N_M.txt for the _table functions). |

## Errors

| Code | Message |
|------|---------|
| 1001 | arguments is null, a null argument or an unknown instruction set |
| 1002 | (none: a refused command line is exit status 1 with the reason in `stderr`) |

## Examples

### Example 1: Every pair, SAM with header

**Tool Call:**
```json
{
  "tool": "parasail_aligner_command",
  "arguments": {
    "arguments": [
      "-f",
      "t.fa",
      "-x",
      "-d",
      "-M",
      "2",
      "-X",
      "3",
      "-o",
      "5",
      "-e",
      "2",
      "-a",
      "sw_trace_striped_16",
      "-O",
      "SAMH",
      "-g",
      "o.txt"
    ],
    "files": {
      "t.fa": ">a\nACGTTGCAAC\n>b\nTTACGTGCAACGG\n"
    }
  }
}
```

**Response:**
```json
{
  "exitCode": 0,
  "stdout": "",
  "stderr": "",
  "files": {
    "o.txt": "a\t0\tb\t1\t255\t2D3=1I6=\t*\t0\t0\tACGTTGCAAC\t*\tAS:i:13\tNM:i:3\t\n"
  }
}
```

### Example 2: Statistics CSV (default function sw_stats_striped_16)

**Tool Call:**
```json
{
  "tool": "parasail_aligner_command",
  "arguments": {
    "arguments": [
      "-f",
      "t.fa",
      "-x"
    ],
    "files": {
      "t.fa": ">a\nACGTTGCAAC\n>b\nTTACGTGCAACGG\n"
    }
  }
}
```

**Response:**
```json
{
  "exitCode": 0,
  "stdout": "",
  "stderr": "",
  "files": {
    "parasail.csv": "0,1,10,13,46,9,10,9,9,10\n"
  }
}
```

## See Also

- [parasail_align](parasail_align.md)
- [parasail_score](parasail_score.md)
- [spoa_command](spoa_command.md)
