# fusion_is_in_frame

Whether a fusion junction preserves the reading frame (AGFusion frame rule).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `fusion_is_in_frame` |
| **Title** | Oncology — Fusion Is In Frame |
| **Method ID** | `OncologyAnalyzer.IsInFrame` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.FusionIsInFrame` |
| **Backing unit** | ONCO-FUSION-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Applies the AGFusion frame rule `(fivePrimeCodingBases - threePrimeStartPhase) mod 3 == 0`: the coding bases the 5' partner contributes, reduced by the codon offset at which the 3' partner's coding sequence resumes, must be a whole number of codons for the chimeric transcript to be read in the 3' partner's native frame.

`threePrimeStartPhase` is a codon offset and must be 0, 1 or 2; `fivePrimeCodingBases` must be non-negative.

## Core Documentation Reference

- MCP binding: [OncologyTools.Fusions.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Fusions.cs) (`OncologyTools.FusionIsInFrame`)
- Library member: [OncologyAnalyzer.Fusions.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs) (`OncologyAnalyzer.IsInFrame`)
- Algorithm doc: [Fusion_Breakpoint_Analysis.md](../../../algorithms/Oncology/Fusion_Breakpoint_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-FUSION-003-Evidence.md](../../../Evidence/ONCO-FUSION-003-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S111 / D111 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fivePrimeCodingBases` | integer | Yes | Coding bases the 5' partner contributes upstream of the breakpoint (>= 0). |
| `threePrimeStartPhase` | integer | Yes | Coding-start phase of the 3' partner: 0, 1 or 2. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isInFrame` | boolean | Whether the junction preserves the reading frame. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The 5' coding-base count is negative. |
| 1001 | A coding-start phase is a codon offset of 0, 1 or 2. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Nine coding bases at phase 0 (in frame)

**User Prompt:**
> Is a fusion with 9 coding bases from the 5' partner and a 3' start phase of 0 in frame?

**Expected Tool Call:**

```json
{
  "tool": "fusion_is_in_frame",
  "arguments": {
    "fivePrimeCodingBases": 9,
    "threePrimeStartPhase": 0
  }
}
```

**Response:**

```json
{
  "isInFrame": true
}
```

(9 - 0) mod 3 == 0 (TestSpec D111, ONCO-FUSION-003 M1).

### Example 2: Ten coding bases at phase 0 (out of frame)

**Expected Tool Call:**

```json
{
  "tool": "fusion_is_in_frame",
  "arguments": {
    "fivePrimeCodingBases": 10,
    "threePrimeStartPhase": 0
  }
}
```

**Response:**

```json
{
  "isInFrame": false
}
```

(10 - 0) mod 3 == 1 (TestSpec D111, ONCO-FUSION-003 M4); at phase 1 the same junction is in frame again.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Murphy, C. and Elemento, O. (2016). AGFusion: annotate and visualize gene fusions. *bioRxiv* 080903 (`model.py`).
- Uhrig, S. et al. (2021). Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448-460.

## See Also

- [analyze_fusion_breakpoint](analyze_fusion_breakpoint.md)
- [predict_fusion_protein](predict_fusion_protein.md)
