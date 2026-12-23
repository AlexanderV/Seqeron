# hrd_lst_score

Large-scale-state-transition count from allele-specific copy-number segments.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `hrd_lst_score` |
| **Tool Title** | Oncology — HRD-LST Score |
| **Method ID** | `OncologyAnalyzer.CalculateHrdLstScore` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.HrdLstScore` |
| **Backing Unit** | ONCO-HRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Counts the large-scale state transitions of Popova et al. 2012, following scarHRD's `calc.lst`: after iterative 3 Mb smoothing of the per-arm segment list, a breakpoint is counted when both neighbouring segments are at least 10 Mb long, lie on the same chromosome arm and are less than 3 Mb apart. A neighbour below 10 Mb, a gap of 3 Mb or more, a chromosome with fewer than two segments and the sex chromosomes contribute nothing.

The arm boundaries come from the embedded UCSC cytoBand `acen` centromere table, selected by `genome` (GRCh38 by default, GRCh37 on request).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.CalculateHrdLstScore`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.HrdLstScore`)
- Algorithm doc: [HRD_Score.md](../../../algorithms/Oncology/HRD_Score.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HRD-001-Evidence.md](../../../Evidence/ONCO-HRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HRD-001.md](../../../../tests/TestSpecs/ONCO-HRD-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `segments` | object[] | Yes | — | Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0. |
| `genome` | string | No | `GRCh38` | Reference assembly of the centromere table, case-insensitive: GRCh38 (default) or GRCh37. |

### `segments[]` - allele-specific copy-number segment (`AlleleSpecificSegmentItem`)

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `chromosome` | string | Yes | Chromosome identifier of the segment; matched ordinally. |
| `start` | integer | Yes | Segment start in base pairs. |
| `end` | integer | Yes | Segment end in base pairs; the length is `end - start`. |
| `majorCopyNumber` | integer | Yes | Copy number of the major allele (>= 0). |
| `minorCopyNumber` | integer | Yes | Copy number of the minor allele (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | integer | Number of large-scale state transitions. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `segments` is null, a segment is null, a copy number is negative, `start >= end`, or two segments of one chromosome overlap. |
| 1001 | `genome` is not `GRCh38` or `GRCh37` (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Two adjacent 40 Mb p-arm segments of different allele state -> 1

**User Prompt:**
> How many large-scale state transitions are in these two chr1 p-arm segments?

**Expected Tool Call:**

```json
{
  "tool": "hrd_lst_score",
  "arguments": {
    "segments": [
      {
        "chromosome": "1",
        "start": 0,
        "end": 40000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "1",
        "start": 40000000,
        "end": 80000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      }
    ]
  }
}
```

**Response:**

```json
{
  "score": 1
}
```

Both neighbours are 40 Mb (>= 10 Mb), on the same arm, of different allele state (so they are not merged) and 0 bp apart (< 3 Mb) -> one transition (ONCO-HRD-001 M18, Popova 2012 / scarHRD `calc.lst`; TestSpec MCP-ONCO-001 D120).

## Performance

- **Time Complexity:** O(n log n) over the segments (iterative smoothing per arm)
- **Space Complexity:** O(n)

## References

- Popova, T. et al. (2012). Ploidy and large-scale genomic instability consistently identify basal-like breast carcinomas with BRCA1/2 inactivation. *Cancer Research* 72(21):5454-5462.
- Sztupinszki, Z. et al. scarHRD reference implementation (R): `R/calc.hrd.R`, `R/calc.ai_new.R`, `R/calc.lst.R`, `R/scar_score.R`.
- UCSC Genome Browser, cytoBand track (`acen` = centromere) for hg38 and hg19 - the embedded GRCh38 / GRCh37 centromere table.

## See Also

[hrd_tai_score](hrd_tai_score.md), [hrd_loh_score](hrd_loh_score.md), [detect_hrd](detect_hrd.md), [hrd_score](hrd_score.md)
