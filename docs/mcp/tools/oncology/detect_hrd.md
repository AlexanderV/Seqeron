# detect_hrd

End-to-end HRD determination: derives the HRD-LOH count from segments, adds TAI and LST, classifies the sum.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_hrd` |
| **Tool Title** | Oncology — Detect HRD |
| **Method ID** | `OncologyAnalyzer.DetectHRD` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectHrd` |
| **Backing Unit** | ONCO-HRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The **segments** overload of `DetectHRD`: the HRD-LOH component is derived from the supplied allele-specific segments by the scarHRD `calc.hrd` rule (minor copy number 0, major copy number not 0, length strictly greater than 15 Mb, and not spanning the whole chromosome), while the telomeric-allelic-imbalance and large-scale-state-transition counts come from the caller's pipeline - compute them with [`hrd_tai_score`](hrd_tai_score.md) and [`hrd_lst_score`](hrd_lst_score.md) over the same segments if you have no other source.

The three counts are summed unweighted and classified at the Telli 2016 cut-off, so this tool equals `detect_hrd_from_components(detect_loh(segments).score, tai, lst)` by construction (the two-path consistency row of tests/TestSpecs/ONCO-HRD-001.md M11).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.DetectHRD`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.DetectHrd`)
- Algorithm doc: [HRD_Score.md](../../../algorithms/Oncology/HRD_Score.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HRD-001-Evidence.md](../../../Evidence/ONCO-HRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HRD-001.md](../../../../tests/TestSpecs/ONCO-HRD-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `segments` | object[] | Yes | — | Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0. |
| `tai` | integer | Yes | — | Telomeric allelic-imbalance count (>= 0) computed elsewhere, e.g. by hrd_tai_score. |
| `lst` | integer | Yes | — | Large-scale state-transition count (>= 0) computed elsewhere, e.g. by hrd_lst_score. |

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
| `components` | object | The three scar components behind the score: `loh` (derived), `tai`, `lst` (as supplied). |
| `score` | integer | Unweighted sum `loh + tai + lst`. |
| `status` | string | HRD status name: `HrdNegative` or `HrdHigh`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `segments` is null, a segment is null, a copy number is negative, `start >= end`, or two segments of one chromosome overlap. |
| 1001 | A negative `tai` or `lst` count (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: scarHRD dataset of ONCO-LOH-001 with TAI 4 and LST 3

**User Prompt:**
> Determine HRD from these allele-specific segments with TAI 4 and LST 3.

**Expected Tool Call:**

```json
{
  "tool": "detect_hrd",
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
    ],
    "tai": 4,
    "lst": 3
  }
}
```

**Response:**

```json
{
  "components": {
    "loh": 1,
    "tai": 4,
    "lst": 3
  },
  "score": 8,
  "status": "HrdNegative"
}
```

The ONCO-LOH-001 Evidence dataset (scarHRD `calc.hrd`): only the chr1 20 Mb segment qualifies - chr2 is 10 Mb (<= 15 Mb), chr3 is the whole chromosome, chr4 is a homozygous deletion (major 0) and the chr5 segment is exactly 15 Mb, which the strict `>` boundary excludes. LOH 1 + TAI 4 + LST 3 = 8, below the cut-off of 42 (TestSpec MCP-ONCO-001 D071; ONCO-HRD-001 M11).

## Performance

- **Time Complexity:** O(n log n) over the segments (grouped and ordered per chromosome)
- **Space Complexity:** O(n)

## References

- Telli, M. L. et al. (2016). Homologous Recombination Deficiency (HRD) Score Predicts Response to Platinum-Containing Neoadjuvant Chemotherapy in Patients with Triple-Negative Breast Cancer. *Clinical Cancer Research* 22(15):3764-3773.
- Abkevich, V. et al. (2012). Patterns of genomic loss of heterozygosity predict homologous recombination repair defects in epithelial ovarian cancer. *British Journal of Cancer* 107(10):1776-1782.
- Sztupinszki, Z. et al. scarHRD reference implementation (R): `R/calc.hrd.R`, `R/calc.ai_new.R`, `R/calc.lst.R`, `R/scar_score.R`.

## See Also

[detect_hrd_from_components](detect_hrd_from_components.md), [detect_loh](detect_loh.md), [hrd_loh_score](hrd_loh_score.md), [hrd_tai_score](hrd_tai_score.md), [hrd_lst_score](hrd_lst_score.md)
