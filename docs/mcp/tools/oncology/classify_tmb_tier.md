# classify_tmb_tier

Classify a tumour mutational burden into the three FoundationOne bands.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_tmb_tier` |
| **Title** | Oncology — Classify TMB Tier |
| **Method ID** | `OncologyAnalyzer.ClassifyTmbTier` |
| **Binding** | `OncologyTools.ClassifyTmbTier` |
| **Backing unit** | ONCO-TMB-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Returns the three-band FoundationOne tier: Low below 6, Intermediate from 6 up to (but not including) 20, High from 20 mutations per megabase. The band edges are the ones recorded in the ONCO-TMB-001 Evidence addendum of 2026-12-23 (FoundationOne bands); TestSpec D050 pins 3 -> Low, 12 -> Intermediate, 25 -> High.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.ClassifyTmbTier`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.ClassifyTmbTier`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S050 / D050)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `tmb` | number | Yes | Tumour mutational burden in mutations per megabase (finite, >= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tier` | string | TMB tier name: Low, Intermediate or High. |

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

### Example 1: Low band (TestSpec D050)

**Expected Tool Call:**

```json
{
  "tool": "classify_tmb_tier",
  "arguments": {
    "tmb": 3.0
  }
}
```

**Response:**

```json
{
  "tier": "Low"
}
```

### Example 2: Intermediate band (TestSpec D050)

**Expected Tool Call:**

```json
{
  "tool": "classify_tmb_tier",
  "arguments": {
    "tmb": 12.0
  }
}
```

**Response:**

```json
{
  "tier": "Intermediate"
}
```

### Example 3: High band (TestSpec D050)

**Expected Tool Call:**

```json
{
  "tool": "classify_tmb_tier",
  "arguments": {
    "tmb": 25.0
  }
}
```

**Response:**

```json
{
  "tier": "High"
}
```

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Chalmers, Z. R. et al. (2017). Analysis of 100,000 human cancer genomes reveals the landscape of tumor mutational burden. *Genome Medicine* 9:34.
- ONCO-TMB-001 Evidence addendum 2026-12-23 (FoundationOne three-band reporting).

## See Also

- [classify_tmb](classify_tmb.md), [calculate_tmb](calculate_tmb.md)
