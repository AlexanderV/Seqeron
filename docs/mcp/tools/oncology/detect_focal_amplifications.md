# detect_focal_amplifications

Select the focal amplifications from a segmentation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_focal_amplifications` |
| **Title** | Oncology — Detect Focal Amplifications |
| **Method ID** | `OncologyAnalyzer.DetectFocalAmplifications` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectFocalAmplifications` |
| **Backing unit** | ONCO-CNA-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The batch form of `is_focal_amplification`: every segment is tested against the amplitude and length conditions and the passing ones are returned in input order, unchanged.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.DetectFocalAmplifications`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.DetectFocalAmplifications`)
- Algorithm doc: [Focal_Amplification_Detection.md](../../../algorithms/Oncology/Focal_Amplification_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-002-Evidence.md](../../../Evidence/ONCO-CNA-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S067 / D067 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | array | Yes | The copy-number segments to screen, each with its arm, coordinates, arm length and mean log2 ratio. |
| `minLog2Ratio` | number | No | GISTIC2 amplification threshold t_amp (finite); library default 0.1. |
| `broadLengthCutoff` | number | No | GISTIC2 broad-length cut-off as a fraction of the arm, in (0, 1]; library default 0.98. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `segments` | array | The segments that are focal amplifications, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A segment end is not above its start, or an arm length is not positive. |
| 1001 | The broad-length cut-off is outside (0, 1], or a threshold is not finite. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One focal amplification among four segments

**User Prompt:**
> Which of these four segments are focal amplifications?

**Expected Tool Call:**

```json
{
  "tool": "detect_focal_amplifications",
  "arguments": {
    "segments": [
      {
        "arm": "17q",
        "start": 0,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": 1.0
      },
      {
        "arm": "8q",
        "start": 0,
        "end": 1500000,
        "armLength": 1500000,
        "log2Ratio": 0.99
      },
      {
        "arm": "11q",
        "start": 0,
        "end": 980000,
        "armLength": 1000000,
        "log2Ratio": 0.98
      },
      {
        "arm": "7p",
        "start": 0,
        "end": 300000,
        "armLength": 1000000,
        "log2Ratio": 0.05
      }
    ]
  }
}
```

**Response:**

```json
{
  "segments": [
    {
      "arm": "17q",
      "start": 0,
      "end": 500000,
      "armLength": 1000000,
      "log2Ratio": 1.0
    }
  ]
}
```

TestSpec D067 (ONCO-CNA-002 M5): the 8q and 11q segments are amplified but cover the whole arm and 98 % of it, and the 7p segment is below t_amp.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(n)

## References

- Mermel, C. H. et al. (2011). GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biology* 12(4):R41.
- Beroukhim, R. et al. (2010). The landscape of somatic copy-number alteration across human cancers. *Nature* 463(7283):899-905.

## See Also

- [is_focal_amplification](is_focal_amplification.md)
- [identify_amplified_oncogenes_by_arm](identify_amplified_oncogenes_by_arm.md)
