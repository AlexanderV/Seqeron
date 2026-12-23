# hrd_tai_score

Telomeric-allelic-imbalance (NtAI) count from allele-specific copy-number segments.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `hrd_tai_score` |
| **Tool Title** | Oncology — HRD-TAI Score |
| **Method ID** | `OncologyAnalyzer.CalculateHrdTaiScore` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.HrdTaiScore` |
| **Backing Unit** | ONCO-HRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Counts the telomeric allelic-imbalance regions of Birkbak et al. 2012, following scarHRD's `calc.ai_new`: a segment is in allelic imbalance when its major and minor copy numbers differ, and it is telomeric when it is the first or the last segment of an autosome and lies entirely on one side of the centromere. A segment that crosses the centromere is not telomeric, an interstitial imbalance is not counted, a single imbalanced segment spanning a whole chromosome is not counted, a sub-megabase terminal segment is dropped and sex chromosomes are excluded.

The centromere boundaries come from the embedded UCSC cytoBand `acen` table, selected by `genome` (GRCh38 by default, GRCh37 on request). ONCO-HRD-001 Assumption 2 records that the implemented imbalance rule is scarHRD's default even/diploid path (`major != minor`); the odd-ploidy, ploidy-normalised branch needs the ASCAT ploidy column, which an `AlleleSpecificSegmentItem` does not carry, and is not reproduced.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.CalculateHrdTaiScore`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.HrdTaiScore`)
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
| `score` | integer | Number of telomeric allelic-imbalance regions. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `segments` is null, a segment is null, a copy number is negative, `start >= end`, or two segments of one chromosome overlap. |
| 1001 | `genome` is not `GRCh38` or `GRCh37` (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Both telomeric arms of chr1 imbalanced -> 2

**User Prompt:**
> How many telomeric allelic-imbalance regions do these chr1 segments carry?

**Expected Tool Call:**

```json
{
  "tool": "hrd_tai_score",
  "arguments": {
    "segments": [
      {
        "chromosome": "1",
        "start": 0,
        "end": 50000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "1",
        "start": 50000000,
        "end": 121700000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "1",
        "start": 230000000,
        "end": 248956422,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      }
    ]
  }
}
```

**Response:**

```json
{
  "score": 2
}
```

The first segment ends before the GRCh38 chr1 centromere start (121,700,000) and the last starts after its end (125,100,000), so both touch a sub-telomere without crossing the centromere -> TAI 2 (ONCO-HRD-001 M13, Birkbak 2012 / scarHRD `calc.ai_new`; TestSpec MCP-ONCO-001 D122).

## Performance

- **Time Complexity:** O(n log n) over the segments
- **Space Complexity:** O(n)

## References

- Birkbak, N. J. et al. (2012). Telomeric allelic imbalance indicates defective DNA repair and sensitivity to DNA-damaging agents. *Cancer Discovery* 2(4):366-375.
- Sztupinszki, Z. et al. scarHRD reference implementation (R): `R/calc.hrd.R`, `R/calc.ai_new.R`, `R/calc.lst.R`, `R/scar_score.R`.
- UCSC Genome Browser, cytoBand track (`acen` = centromere) for hg38 and hg19 - the embedded GRCh38 / GRCh37 centromere table.

## See Also

[hrd_lst_score](hrd_lst_score.md), [hrd_loh_score](hrd_loh_score.md), [detect_hrd](detect_hrd.md), [hrd_score](hrd_score.md)
