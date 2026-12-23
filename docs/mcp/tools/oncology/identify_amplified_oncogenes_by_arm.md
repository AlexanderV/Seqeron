# identify_amplified_oncogenes_by_arm

Recurrently amplified oncogenes on the arms of the supplied amplifications.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_amplified_oncogenes_by_arm` |
| **Title** | Oncology — Identify Amplified Oncogenes by Arm |
| **Method ID** | `OncologyAnalyzer.IdentifyAmplifiedOncogenes` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyAmplifiedOncogenesByArm` |
| **Backing unit** | ONCO-CNA-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Looks the arm of every supplied amplification up in the bundled table of recurrently amplified oncogenes and returns the distinct gene symbols. The table is the arm-level peak list of the pan-cancer copy-number landscape, not a coordinate lookup: an arm without a listed oncogene contributes nothing.

For coordinate-based lookup, including a caller-supplied panel, use `identify_amplified_oncogenes_by_region`.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.IdentifyAmplifiedOncogenesByArm`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.IdentifyAmplifiedOncogenes`)
- Algorithm doc: [Focal_Amplification_Detection.md](../../../algorithms/Oncology/Focal_Amplification_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-002-Evidence.md](../../../Evidence/ONCO-CNA-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S131 / D131 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `amplifications` | array | Yes | The amplified segments, each naming the chromosome arm it falls on, e.g. 17q. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `genes` | array | The oncogene symbols of the arms concerned. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A segment end is not above its start, or an arm length is not positive. |
| 1001 | The segment list is missing. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: 17q carries ERBB2

**User Prompt:**
> Which oncogene does a focal amplification on 17q implicate?

**Expected Tool Call:**

```json
{
  "tool": "identify_amplified_oncogenes_by_arm",
  "arguments": {
    "amplifications": [
      {
        "arm": "17q",
        "start": 0,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": 1.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "ERBB2"
  ]
}
```

TestSpec D131 (ONCO-CNA-002 M6).

### Example 2: 12q carries two oncogenes

**Expected Tool Call:**

```json
{
  "tool": "identify_amplified_oncogenes_by_arm",
  "arguments": {
    "amplifications": [
      {
        "arm": "12q",
        "start": 0,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": 1.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "MDM2",
    "CDK4"
  ]
}
```

TestSpec D131 (ONCO-CNA-002 M6): the 12q peak lists both MDM2 and CDK4.

### Example 3: An arm with no listed oncogene

**Expected Tool Call:**

```json
{
  "tool": "identify_amplified_oncogenes_by_arm",
  "arguments": {
    "amplifications": [
      {
        "arm": "5q",
        "start": 0,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": 1.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": []
}
```

TestSpec D131 (ONCO-CNA-002 B1): 5q is not an amplification peak in the bundled table.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(k)

## References

- Beroukhim, R. et al. (2010). The landscape of somatic copy-number alteration across human cancers. *Nature* 463(7283):899-905.
- Mermel, C. H. et al. (2011). GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biology* 12(4):R41.

## See Also

- [identify_amplified_oncogenes_by_region](identify_amplified_oncogenes_by_region.md)
- [detect_focal_amplifications](detect_focal_amplifications.md)
