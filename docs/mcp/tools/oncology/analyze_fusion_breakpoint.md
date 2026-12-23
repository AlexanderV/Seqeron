# analyze_fusion_breakpoint

Whether both breakpoints are in coding sequence and what the junction does to the frame.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `analyze_fusion_breakpoint` |
| **Title** | Oncology — Analyze Fusion Breakpoint |
| **Method ID** | `OncologyAnalyzer.AnalyzeBreakpoint` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AnalyzeFusionBreakpoint` |
| **Backing unit** | ONCO-FUSION-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Reports two things about a junction. `breakpointInCoding` is true when both breakpoint sites are coding-sequence sites in the Arriba site vocabulary. `frameStatus` applies the AGFusion frame rule to the coding-frame inputs of the junction and is one of the library's reading-frame names.

`site5Prime` and `site3Prime` are the names of the library's `BreakpointSite` enumeration and are matched case-insensitively; an unknown name is rejected with the allowed names listed in the message (Evidence D-3 / INV-8). `threePrimeStartPhase` must be 0, 1 or 2.

The partner symbols are carried through unchanged.

## Core Documentation Reference

- MCP binding: [OncologyTools.Fusions.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Fusions.cs) (`OncologyTools.AnalyzeFusionBreakpoint`)
- Library member: [OncologyAnalyzer.Fusions.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs) (`OncologyAnalyzer.AnalyzeBreakpoint`)
- Algorithm doc: [Fusion_Breakpoint_Analysis.md](../../../algorithms/Oncology/Fusion_Breakpoint_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-FUSION-003-Evidence.md](../../../Evidence/ONCO-FUSION-003-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S003 / D003 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fusion` | object | Yes | The fusion junction with its partner genes, breakpoint sites and coding-frame inputs. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `gene5Prime` | string | 5' partner, carried through unchanged. |
| `gene3Prime` | string | 3' partner, carried through unchanged. |
| `site5Prime` | string | Breakpoint-site name in the 5' partner. |
| `site3Prime` | string | Breakpoint-site name in the 3' partner. |
| `breakpointInCoding` | boolean | Whether both breakpoints fall in coding sequence. |
| `frameStatus` | string | Frame-status name (`BreakpointFrameStatus`): InFrame, OutOfFrame, StopCodon or NotPredicted. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown breakpoint-site name; the allowed names are listed in the message. |
| 1001 | A coding-start phase is a codon offset of 0, 1 or 2. |
| 1001 | A partner gene symbol is empty, or the 5' coding-base count is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Coding-to-coding junction, in frame

**User Prompt:**
> Is this EML4-ALK junction in frame? 10 coding bases on the 5' side, 3' start phase 1, both breakpoints in CDS.

**Expected Tool Call:**

```json
{
  "tool": "analyze_fusion_breakpoint",
  "arguments": {
    "fusion": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "site5Prime": "Cds",
      "site3Prime": "Cds",
      "fivePrimeCodingBases": 10,
      "threePrimeStartPhase": 1
    }
  }
}
```

**Response:**

```json
{
  "gene5Prime": "EML4",
  "gene3Prime": "ALK",
  "site5Prime": "Cds",
  "site3Prime": "Cds",
  "breakpointInCoding": true,
  "frameStatus": "InFrame"
}
```

TestSpec D003 (ONCO-FUSION-003 M2): (10 - 1) mod 3 == 0, and both sites are `Cds`.

### Example 2: Same junction at phase 0, out of frame

**Expected Tool Call:**

```json
{
  "tool": "analyze_fusion_breakpoint",
  "arguments": {
    "fusion": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "site5Prime": "Cds",
      "site3Prime": "Cds",
      "fivePrimeCodingBases": 10,
      "threePrimeStartPhase": 0
    }
  }
}
```

**Response:**

```json
{
  "gene5Prime": "EML4",
  "gene3Prime": "ALK",
  "site5Prime": "Cds",
  "site3Prime": "Cds",
  "breakpointInCoding": true,
  "frameStatus": "OutOfFrame"
}
```

TestSpec D003 (ONCO-FUSION-003 M4): (10 - 0) mod 3 == 1.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Murphy, C. and Elemento, O. (2016). AGFusion: annotate and visualize gene fusions. *bioRxiv* 080903 (`model.py`).
- Uhrig, S. et al. (2021). Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448-460.

## See Also

- [fusion_is_in_frame](fusion_is_in_frame.md)
- [predict_fusion_protein](predict_fusion_protein.md)
