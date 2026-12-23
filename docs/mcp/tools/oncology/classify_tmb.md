# classify_tmb

Classify a tumour mutational burden against the FDA TMB-H definition.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_tmb` |
| **Title** | Oncology — Classify TMB |
| **Method ID** | `OncologyAnalyzer.ClassifyTMB` |
| **Binding** | `OncologyTools.ClassifyTmb` |
| **Backing unit** | ONCO-TMB-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Returns the two-band TMB status. The cut-off is inclusive at 10 mutations per megabase, the TMB-H definition of the FDA approval of pembrolizumab for TMB-high solid tumours; 9.9 mut/Mb is Low and 10.0 mut/Mb is High (TestSpec D049).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.ClassifyTmb`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.ClassifyTMB`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S049 / D049)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `tmb` | number | Yes | Tumour mutational burden in mutations per megabase (finite, >= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `status` | string | TMB status name: Low or High. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Negative or non-finite tumour mutational burden. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Just below the cut-off (TestSpec D049)

**Expected Tool Call:**

```json
{
  "tool": "classify_tmb",
  "arguments": {
    "tmb": 9.9
  }
}
```

**Response:**

```json
{
  "status": "Low"
}
```

### Example 2: At the cut-off (inclusive, TestSpec D049)

**User Prompt:**
> Is a TMB of 10 mutations per megabase TMB-high?

**Expected Tool Call:**

```json
{
  "tool": "classify_tmb",
  "arguments": {
    "tmb": 10.0
  }
}
```

**Response:**

```json
{
  "status": "High"
}
```

The FDA TMB-H definition is inclusive at 10 mut/Mb.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Marcus, L. et al. (2021). FDA approval summary: pembrolizumab for the treatment of tumor mutational burden-high solid tumors. *Clinical Cancer Research* 27(17):4685-4689.

## See Also

- [calculate_tmb](calculate_tmb.md), [classify_tmb_tier](classify_tmb_tier.md)
