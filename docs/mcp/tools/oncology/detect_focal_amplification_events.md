# detect_focal_amplification_events

The focal amplification events of a ziggurat deconstruction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_focal_amplification_events` |
| **Title** | Oncology — Detect Focal Amplification Events |
| **Method ID** | `OncologyAnalyzer.DetectFocalAmplificationEvents` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectFocalAmplificationEvents` |
| **Backing unit** | ONCO-CNA-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Applies the amplitude and arm-fraction conditions to the events of a deconstruction, so a `deconstruct_ziggurat` result can be round-tripped straight into this tool (Evidence rule 6). An event that covers the whole arm is broad and is dropped even when its amplitude is high.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.DetectFocalAmplificationEvents`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.DetectFocalAmplificationEvents`)
- Algorithm doc: [Focal_Amplification_Detection.md](../../../algorithms/Oncology/Focal_Amplification_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-002-Evidence.md](../../../Evidence/ONCO-CNA-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S072 / D072 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `deconstruction` | object | Yes | A ziggurat deconstruction, e.g. the result of deconstruct_ziggurat. |
| `minLog2Ratio` | number | No | GISTIC2 amplitude threshold t_amp (finite); library default 0.1. |
| `broadLengthCutoff` | number | No | GISTIC2 broad-length cut-off as a fraction of the arm, in (0, 1]; library default 0.98. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `events` | array | The events that are focal amplifications, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The deconstruction is missing, or an event arm fraction is outside [0, 1]. |
| 1001 | The broad-length cut-off is outside (0, 1], or a threshold is not finite. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One of two steps is focal

**Expected Tool Call:**

```json
{
  "tool": "detect_focal_amplification_events",
  "arguments": {
    "deconstruction": {
      "events": [
        {
          "type": "Amplification",
          "sample": 0,
          "chromosome": "1",
          "startMarker": 4,
          "endMarker": 6,
          "amplitude": 1.0,
          "startLevel": 0.5,
          "endLevel": 1.5,
          "armFraction": 0.3,
          "score": -0.9241382834507913,
          "armLevel": 0.0
        },
        {
          "type": "Amplification",
          "sample": 0,
          "chromosome": "1",
          "startMarker": 1,
          "endMarker": 10,
          "amplitude": 0.5,
          "startLevel": 0.0,
          "endLevel": 0.5,
          "armFraction": 1.0,
          "score": -9.441531454869695,
          "armLevel": 0.0
        }
      ],
      "segmentCounts": [
        5
      ]
    }
  }
}
```

**Response:**

```json
{
  "events": [
    {
      "type": "Amplification",
      "sample": 0,
      "chromosome": "1",
      "startMarker": 4,
      "endMarker": 6,
      "amplitude": 1.0,
      "startLevel": 0.5,
      "endLevel": 1.5,
      "armFraction": 0.3,
      "score": -0.9241382834507913,
      "armLevel": 0.0
    }
  ]
}
```

TestSpec D072 (ONCO-CNA-002 R1): the base step covers the whole arm (arm fraction 1.0) and is therefore broad, not focal.

## Performance

- **Time Complexity:** O(events)
- **Space Complexity:** O(events)

## References

- Mermel, C. H. et al. (2011). GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biology* 12(4):R41.

## See Also

- [deconstruct_ziggurat](deconstruct_ziggurat.md)
- [is_focal_amplification](is_focal_amplification.md)
