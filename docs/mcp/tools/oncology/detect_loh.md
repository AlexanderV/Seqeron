# detect_loh

The loss-of-heterozygosity regions that the HRD-LOH rule counts, with their number.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_loh` |
| **Tool Title** | Oncology — Detect LOH Regions |
| **Method ID** | `OncologyAnalyzer.DetectLOH` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectLoh` |
| **Backing Unit** | ONCO-LOH-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Returns the qualifying LOH regions **and** their number, i.e. the HRD-LOH score with its evidence. A segment qualifies under scarHRD's `calc.hrd` when all four conditions hold: the minor copy number is 0, the major copy number is not 0 (a homozygous deletion is not LOH), the length `end - start` is **strictly greater** than 15 Mb, and the segment does not span the whole chromosome (a chromosome whose every segment has minor copy number 0 is excluded).

Use [`hrd_loh_score`](hrd_loh_score.md) when only the count is wanted, and [`loh_fraction`](loh_fraction.md) for the length-weighted share of one chromosome under LOH.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.DetectLOH`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.DetectLoh`)
- Algorithm doc: [Loss_Of_Heterozygosity.md](../../../algorithms/Oncology/Loss_Of_Heterozygosity.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-LOH-001-Evidence.md](../../../Evidence/ONCO-LOH-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-LOH-001.md](../../../../tests/TestSpecs/ONCO-LOH-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `segments` | object[] | Yes | — | Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0. |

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
| `regions` | object[] | The qualifying LOH regions, each with `chromosome`, `start`, `end` and `length`. |
| `score` | integer | HRD-LOH score: the number of qualifying regions. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `segments` is null, a segment is null, a copy number is negative, `start >= end`, or two segments of one chromosome overlap. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: scarHRD calc.hrd dataset of ONCO-LOH-001

**User Prompt:**
> Which of these segments count as HRD-LOH regions?

**Expected Tool Call:**

```json
{
  "tool": "detect_loh",
  "arguments": {
    "segments": [
      {
        "chromosome": "1",
        "start": 0,
        "end": 20000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 0
      },
      {
        "chromosome": "1",
        "start": 20000000,
        "end": 60000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "2",
        "start": 0,
        "end": 10000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 0
      },
      {
        "chromosome": "3",
        "start": 0,
        "end": 16000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 0
      },
      {
        "chromosome": "4",
        "start": 0,
        "end": 30000000,
        "majorCopyNumber": 0,
        "minorCopyNumber": 0
      },
      {
        "chromosome": "5",
        "start": 0,
        "end": 15000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 0
      },
      {
        "chromosome": "5",
        "start": 15000000,
        "end": 50000000,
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
  "regions": [
    {
      "chromosome": "1",
      "start": 0,
      "end": 20000000,
      "length": 20000000
    }
  ],
  "score": 1
}
```

The ONCO-LOH-001 Evidence dataset (scarHRD `calc.hrd`): only the chr1 20 Mb segment qualifies - chr2 is 10 Mb (<= 15 Mb), chr3 is the whole chromosome, chr4 is a homozygous deletion (major 0) and the chr5 segment is exactly 15 Mb, which the strict `>` boundary excludes. (TestSpec MCP-ONCO-001 D073; ONCO-LOH-001 M1/C2.)

## Performance

- **Time Complexity:** O(n log n) over the segments (grouped per chromosome)
- **Space Complexity:** O(n)

## References

- Abkevich, V. et al. (2012). Patterns of genomic loss of heterozygosity predict homologous recombination repair defects in epithelial ovarian cancer. *British Journal of Cancer* 107(10):1776-1782.
- Sztupinszki, Z. et al. scarHRD reference implementation (R): `R/calc.hrd.R`, `R/calc.ai_new.R`, `R/calc.lst.R`, `R/scar_score.R`.
- Telli, M. L. et al. (2016). Homologous Recombination Deficiency (HRD) Score Predicts Response to Platinum-Containing Neoadjuvant Chemotherapy in Patients with Triple-Negative Breast Cancer. *Clinical Cancer Research* 22(15):3764-3773.

## See Also

[hrd_loh_score](hrd_loh_score.md), [loh_fraction](loh_fraction.md), [detect_hrd](detect_hrd.md), [hrd_score](hrd_score.md)
