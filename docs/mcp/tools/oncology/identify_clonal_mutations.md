# identify_clonal_mutations

Indices of the mutations whose cancer cell fraction reaches the clonal threshold.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_clonal_mutations` |
| **Title** | Oncology — Identify Clonal Mutations |
| **Method ID** | `OncologyAnalyzer.IdentifyClonalMutations` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyClonalMutations` |
| **Backing unit** | ONCO-CLONAL-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Returns the 0-based positions of the CCF values that are at least the clonal threshold 0.95. Unlike `classify_clonality` this is a plain threshold test on already-estimated CCFs: it does no read-count modelling and reports no posterior probability.

Every value must be finite and non-negative.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.IdentifyClonalMutations`)
- Library member: [OncologyAnalyzer.Clonality.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Clonality.cs) (`OncologyAnalyzer.IdentifyClonalMutations`)
- Algorithm doc: [Clonal_Subclonal_Classification.md](../../../algorithms/Oncology/Clonal_Subclonal_Classification.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CLONAL-001-Evidence.md](../../../Evidence/ONCO-CLONAL-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S127 / D127 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `ccfValues` | array | Yes | Cancer cell fractions, one per mutation; each must be a finite, non-negative value. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `indices` | array | 0-based indices of the clonal mutations, ascending. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A value is not finite, or is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Three of five CCFs are clonal

**User Prompt:**
> Which of these mutations are clonal? CCFs 0.96, 0.95, 1.0, 0.5 and 0.951.

**Expected Tool Call:**

```json
{
  "tool": "identify_clonal_mutations",
  "arguments": {
    "ccfValues": [
      0.96,
      0.95,
      1.0,
      0.5,
      0.951
    ]
  }
}
```

**Response:**

```json
{
  "indices": [
    0,
    2,
    4
  ]
}
```

TestSpec D127 (ONCO-CLONAL-001 M5 / B1): 0.95 sits exactly on the threshold and the library's comparison is strict, so index 1 is not clonal while 0.951 at index 4 is.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(k)

## References

- Landau, D. A. et al. (2013). Evolution and impact of subclonal mutations in chronic lymphocytic leukemia. *Cell* 152(4):714-726.

## See Also

- [classify_clonality](classify_clonality.md)
- [estimate_ccf](estimate_ccf.md)
