# parasail_align

parasail functions by name (traceback, CIGAR, banded, saturation)

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `parasail_align` |
| **Method ID** | `ParasailFunction.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

One function of parasail's library, chosen by its name, for one query against one or many references: {nw|sw|sg|sg_qb|sg_qe|sg_db|sg_de|sg_qx|sg_dx|sg_qb_db|sg_qb_de|sg_qe_db|sg_qe_de|sg_flags}[_stats][_table|_rowcol|_trace][_scan|_striped|_diag][_profile][_sse2_128|_sse41_128|_avx2_256|_altivec_128|_neon_128][_8|_16|_32|_64|_sat], nw_banded[_table|_rowcol] and sw_blocked[_table|_rowcol]_sse41_128_{16|32}. The result is the one of that function: score, end coordinates, the saturated flag of the 8 / 16 / 32 / 64-bit vector functions (and the 8 -> 16 -> 32 retry of _sat), statistics, tables, last row and column, and for the _trace functions the CIGAR (parasail_result_get_cigar: =, X, I, D with the begin coordinates), the aligned rows with parasail's comparison line (parasail_result_get_traceback) and, on request, the text of parasail_traceback_generic and the traceback flags. Gap penalties: a gap of length k costs open + (k - 1) * extend. Matrix: a built-in name of parasail (blosum30 ... blosum100, blosum62, pam10 ... pam500, dnafull, nuc44), the text of a matrix file as parasail_matrix_from_file reads it (a square matrix, or a position-specific one with one row per query residue), or match / mismatch over the letters of the sequences. The vector kernels are emulated lane by lane, so the results that depend on the vector width (saturation, the tie breaks of the striped, scan and anti-diagonal tracebacks) are those of the chosen instruction set on any processor. VERIFICATION: equal to the library of the parasail 1.3.4 Python package (SSE2, SSE4.1, AVX2) and to aarch64 / ppc64le builds of parasail 2.6.2 under qemu (NEON, AltiVec) on recorded cases of every family and width.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/ParasailFunction.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/ParasailFunction.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: `scripts/alignment/generate_parasail_library_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | The query (parasail s1). |
| `references` | array<string> | Yes | The references (parasail s2), at least one; every one is aligned with the query. |
| `function` | string | No | The parasail function, with or without the parasail_ prefix (default sw_trace), for example nw_trace_striped_16, sw_stats_striped_sat, sg_dx_trace_diag_avx2_256_32, nw_banded. |
| `open` | integer | No | Penalty of the first gap position (>= 0; default 11). (default: 11) |
| `extend` | integer | No | Penalty of each further gap position (>= 0; default 1). (default: 1) |
| `matrix` | string | No | A built-in parasail matrix name, or the text of a matrix file (several lines); omitted: match / mismatch. |
| `match` | integer | No | Score of an identical pair when no matrix is given (default 2). |
| `mismatch` | integer | No | Score of a different pair when no matrix is given (default -3). |
| `endGaps` | string | No | The free end gaps of a sg_flags function (and only of a semi-global one), as a semi-global variant: sg, sg_qb, sg_qe, sg_db, sg_de, sg_qx, sg_dx, sg_qb_db, sg_qb_de, sg_qe_db or sg_qe_de. |
| `instructionSet` | string | No | Vector width of a function whose name does not give one: avx2 (default, 256 bits), sse41, sse2, altivec or neon (128 bits). |
| `bandWidth` | integer | No | The band of nw_banded (> 0, and only for it). (default: 0) |
| `caseSensitive` | boolean | No | true: CIGAR, rows and text compare letters as they are (parasail ignores case by default); also the case sensitivity of a matrix text. (default: false) |
| `aliases` | string | No | Pairs of letters that count as identical in CIGAR, rows and text (parasail alphabet_aliases), for example "TU". |
| `text` | boolean | No | true (a _trace function): also the text of parasail_traceback_generic (blocks of 50 columns with names, positions and statistics). (default: false) |
| `queryName` | string | No | The query name in that text (default query). |
| `referenceName` | string | No | The reference name in that text (default reference). |
| `traceTable` | boolean | No | true (a _trace function): also the traceback flags of every cell (parasail trace table: 1 INS, 2 DEL, 4 DIAG, 8 DIAG_E, 16 INS_E, 32 DIAG_F, 64 DEL_F); at most 4 000 000 cells per reference. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `function` | string | The full name of the function that ran (with parasail_). |
| `count` | integer | Number of references. |
| `results` | array | One item per reference: scores (score, endQuery, endReference, matches, similar, length, tables, last row / column), saturated, cigar, beginQuery, beginReference, alignedQuery, comparison, alignedReference, text, traceTable. |

## Errors

| Code | Message |
|------|---------|
| 1001 | not a parasail function name / unknown instruction set / unknown end gaps / unknown matrix name / bad matrix text |
| 1002 | an argument the function does not take (end gaps, band width), a negative penalty, an empty sequence, a letter the matrix refuses, too many cells |

## Examples

### Example 1: Local alignment with traceback (sw_trace_striped_16)

**Tool Call:**
```json
{
  "tool": "parasail_align",
  "arguments": {
    "query": "ACGTTGCAAC",
    "references": [
      "TTACGTGCAACGG"
    ],
    "function": "sw_trace_striped_16",
    "open": 5,
    "extend": 2
  }
}
```

**Response:**
```json
{
  "function": "parasail_sw_trace_striped_16",
  "count": 1,
  "results": [
    {
      "scores": {
        "score": 13,
        "endQuery": 9,
        "endReference": 10
      },
      "saturated": false,
      "cigar": "2D3=1I6=",
      "beginQuery": 0,
      "beginReference": 0,
      "alignedQuery": "ACGTTGCAAC",
      "comparison": "||| ||||||",
      "alignedReference": "ACG-TGCAAC"
    }
  ]
}
```

### Example 2: Saturation of the 8-bit function

**Tool Call:**
```json
{
  "tool": "parasail_align",
  "arguments": {
    "query": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA",
    "references": [
      "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
    ],
    "function": "sw_striped_8",
    "open": 5,
    "extend": 2
  }
}
```

**Response:**
```json
{
  "function": "parasail_sw_striped_8",
  "count": 1,
  "results": [
    {
      "scores": {
        "score": 255,
        "endQuery": 0,
        "endReference": 0
      },
      "saturated": true
    }
  ]
}
```

## See Also

- [parasail_score](parasail_score.md)
- [parasail_aligner_command](parasail_aligner_command.md)
- [banded_align](banded_align.md)
