# parasail_ssw

parasail SSW-library emulation (parasail_ssw)

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `parasail_ssw` |
| **Method ID** | `ParasailSsw.Align` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

parasail_ssw, parasail_ssw_init and parasail_ssw_profile of parasail, its emulation of the SSW (Striped Smith-Waterman) library: the local alignment of one query (read) with one or many references as score1, ref_begin1, ref_end1, read_begin1, read_end1 and the CIGAR (= X I D, SSW's length << 4 | code values too). Found as parasail finds it: a forward run of the striped Smith-Waterman for the score and the end, a run over the reversed prefixes for the begin, a traceback run over the aligned part; each tries 8 bits and then 16 (score size 2), and where 16 bits saturate there is no result (parasail returns NULL; found = false). Gap penalties: a gap of length k costs open + (k - 1) * extend. Matrix: as in parasail_align (built-in name, matrix file text, position-specific matrix whose rows are the query letters, or match / mismatch). Where parasail would read outside its traceback table or the query (possible with position-specific matrices) the call is refused. No secondary score (parasail computes none). VERIFICATION: equal to parasail_ssw* of the parasail 1.3.4 Python package (AVX2; SSE4.1 and SSE2 under qemu), the Ubuntu parasail 2.6.2 library and aarch64 / ppc64le builds of parasail 2.6.2 under qemu (NEON, AltiVec) on recorded cases.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/ParasailSsw.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/ParasailSsw.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: `scripts/alignment/generate_parasail_ssw_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | The query, parasail's read (s1). |
| `references` | array<string> | Yes | The references (parasail s2), at least one; every one is aligned with the query. |
| `open` | integer | No | Penalty of the first gap position (>= 0; default 3). (default: 3) |
| `extend` | integer | No | Penalty of each further gap position (>= 0; default 1). (default: 1) |
| `matrix` | string | No | A built-in parasail matrix name, or the text of a matrix file (several lines); omitted: match / mismatch. |
| `match` | integer | No | Score of an identical pair when no matrix is given (default 2). |
| `mismatch` | integer | No | Score of a different pair when no matrix is given (default -2). |
| `scoreSize` | integer | No | parasail_ssw_init's score_size: 0 = 8 bits only, 1 = 16 bits only, 2 (default, parasail_ssw) = 8 then 16 bits. |
| `instructionSet` | string | No | Vector width: avx2 (default, 256 bits), sse41, sse2, altivec or neon (128 bits). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `count` | integer | Number of references. |
| `results` | array | One per reference: `found` (false where parasail returns NULL: 16 bits, or with scoreSize 0 the 8 bits, saturate; the other fields are then null), `score`, `referenceBegin`, `referenceEnd`, `readBegin`, `readEnd` (0-based, inclusive), `cigar` (= X I D) and `cigarValues` (SSW packing `length << 4 | code`, codes MIDNSHP=XB). |

## Errors

| Code | Message |
|------|---------|
| 1001 | An empty query or reference, a negative gap penalty, score_size outside 0 ... 2, an unknown matrix or instruction set, or more than 25 000 000 cells per reference |
| 1002 | parasail reads outside the query or its traceback table (position-specific matrices): the alignment has no defined value |

## Examples

### Example 1: One read against one reference

**Tool Call:**
```json
{
  "tool": "parasail_ssw",
  "arguments": {
    "query": "ACGTACGT",
    "references": [
      "TTACGTTCGTAA"
    ],
    "match": 2,
    "mismatch": -1
  }
}
```

**Response:**
```json
{
  "count": 1,
  "results": [
    {
      "found": true,
      "score": 13,
      "referenceBegin": 2,
      "referenceEnd": 9,
      "readBegin": 0,
      "readEnd": 7,
      "cigar": "4=1X3=",
      "cigarValues": [
        71,
        24,
        55
      ]
    }
  ]
}
```

## See Also

- [parasail_align](parasail_align.md)
- [parasail_score](parasail_score.md)
- [parasail_aligner_command](parasail_aligner_command.md)
