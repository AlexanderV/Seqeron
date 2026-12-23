# classify_msi_status

Classify an MSI score against the MSIsensor2 cut-off.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_msi_status` |
| **Title** | Oncology — Classify MSI Status |
| **Method ID** | `OncologyAnalyzer.ClassifyMSIStatus` |
| **Binding** | `OncologyTools.ClassifyMsiStatus` |
| **Backing unit** | ONCO-MSI-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Returns the MSI status of a score. The MSIsensor2 cut-off is inclusive at 0.20, so a score of exactly 0.20 is `MSI_High` and 0.16 is not (TestSpec D046).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.ClassifyMsiStatus`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.ClassifyMSIStatus`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S046 / D046)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `score` | number | Yes | MSI score in [0, 1] (finite). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `status` | string | MSI status name: MSS, MSI_Low or MSI_High. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Score outside [0, 1] or not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: At the cut-off (TestSpec D046)

**Expected Tool Call:**

```json
{
  "tool": "classify_msi_status",
  "arguments": {
    "score": 0.2
  }
}
```

**Response:**

```json
{
  "status": "MSI_High"
}
```

### Example 2: Below the cut-off (TestSpec D046)

**Expected Tool Call:**

```json
{
  "tool": "classify_msi_status",
  "arguments": {
    "score": 0.16
  }
}
```

**Response:**

```json
{
  "status": "MSS"
}
```

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Niu, B. et al. (2014). MSIsensor. *Bioinformatics* 30(7):1015-1016; MSIsensor2 README.

## See Also

- [msi_score](msi_score.md), [detect_msi](detect_msi.md), [classify_bethesda_panel](classify_bethesda_panel.md)
