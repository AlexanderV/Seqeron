# is_focal_amplification

Whether one segment is a focal amplification (amplitude and length test).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_focal_amplification` |
| **Title** | Oncology — Is Focal Amplification |
| **Method ID** | `OncologyAnalyzer.IsFocalAmplification` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsFocalAmplification` |
| **Backing unit** | ONCO-CNA-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Applies the two GISTIC2 conditions for a focal amplification: the amplitude must reach the threshold `minLog2Ratio` (GISTIC2 `t_amp`, default 0.1), and the segment must be focal, i.e. cover less than `broadLengthCutoff` of the arm it falls on (GISTIC2 broad-length cut-off, default 0.98 of the arm).

A segment that is amplified but covers almost the whole arm is a broad event, not a focal one, and is rejected by the length test.

`end` must be greater than `start`, `armLength` positive and `broadLengthCutoff` in (0, 1].

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.IsFocalAmplification`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.IsFocalAmplification`)
- Algorithm doc: [Focal_Amplification_Detection.md](../../../algorithms/Oncology/Focal_Amplification_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-002-Evidence.md](../../../Evidence/ONCO-CNA-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S138 / D138 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segment` | object | Yes | The segment with its arm, coordinates, arm length and mean log2 ratio. |
| `minLog2Ratio` | number | No | GISTIC2 amplification threshold t_amp (finite); library default 0.1. |
| `broadLengthCutoff` | number | No | GISTIC2 broad-length cut-off as a fraction of the arm, in (0, 1]; library default 0.98. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isFocalAmplification` | boolean | Whether the segment is a focal amplification. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The segment end is not above its start, or the arm length is not positive. |
| 1001 | The broad-length cut-off is outside (0, 1], or a threshold is not finite. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Half an arm at log2 1.0 is focal

**User Prompt:**
> Is a 0.5 Mb segment at log2 1.0 on a 1 Mb arm 17q a focal amplification?

**Expected Tool Call:**

```json
{
  "tool": "is_focal_amplification",
  "arguments": {
    "segment": {
      "arm": "17q",
      "start": 0,
      "end": 500000,
      "armLength": 1000000,
      "log2Ratio": 1.0
    }
  }
}
```

**Response:**

```json
{
  "isFocalAmplification": true
}
```

TestSpec D138 (ONCO-CNA-002 M1): amplitude 1.0 >= 0.1 and the segment covers 50 % of the arm, well under the 98 % broad cut-off.

### Example 2: An arm-level amplification is not focal

**Expected Tool Call:**

```json
{
  "tool": "is_focal_amplification",
  "arguments": {
    "segment": {
      "arm": "11q",
      "start": 0,
      "end": 980000,
      "armLength": 1000000,
      "log2Ratio": 0.98
    }
  }
}
```

**Response:**

```json
{
  "isFocalAmplification": false
}
```

TestSpec D138 (ONCO-CNA-002 M3 / B1): the segment covers 98 % of the arm, so it is broad.

### Example 3: A focal segment below the amplitude threshold

**Expected Tool Call:**

```json
{
  "tool": "is_focal_amplification",
  "arguments": {
    "segment": {
      "arm": "7p",
      "start": 0,
      "end": 300000,
      "armLength": 1000000,
      "log2Ratio": 0.05
    }
  }
}
```

**Response:**

```json
{
  "isFocalAmplification": false
}
```

TestSpec D138 (ONCO-CNA-002 M4): 0.05 is below t_amp = 0.1.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Mermel, C. H. et al. (2011). GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biology* 12(4):R41.
- Beroukhim, R. et al. (2010). The landscape of somatic copy-number alteration across human cancers. *Nature* 463(7283):899-905.

## See Also

- [detect_focal_amplifications](detect_focal_amplifications.md)
- [identify_amplified_oncogenes_by_arm](identify_amplified_oncogenes_by_arm.md)
