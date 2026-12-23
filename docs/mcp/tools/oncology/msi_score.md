# msi_score

Fraction of unstable microsatellite sites among the evaluable sites.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `msi_score` |
| **Title** | Oncology — MSI Score |
| **Method ID** | `OncologyAnalyzer.CalculateMSIScore` |
| **Binding** | `OncologyTools.MsiScore` |
| **Backing unit** | ONCO-MSI-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The MSIsensor2 score: the number of unstable microsatellite sites over the number of valid (evaluable) sites. TestSpec D155 pins 5 unstable of 25 valid loci to 0.20.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.MsiScore`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.CalculateMSIScore`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S155 / D155)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `unstableLoci` | integer | Yes | Number of unstable loci (0 <= unstableLoci <= totalLoci). |
| `totalLoci` | integer | Yes | Number of valid, evaluable loci (> 0); the score is undefined without one. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | number | Fraction of unstable loci among the valid loci. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Negative unstable-locus count; total locus count of zero or less; unstable count above the total. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: 5 unstable of 25 loci (TestSpec D155)

**User Prompt:**
> What is the MSI score when 5 of 25 microsatellite loci are unstable?

**Expected Tool Call:**

```json
{
  "tool": "msi_score",
  "arguments": {
    "unstableLoci": 5,
    "totalLoci": 25
  }
}
```

**Response:**

```json
{
  "score": 0.2
}
```

5 / 25 = 0.20, exactly the MSIsensor2 cut-off (TestSpec D155).

### Example 2: No unstable locus

**Expected Tool Call:**

```json
{
  "tool": "msi_score",
  "arguments": {
    "unstableLoci": 0,
    "totalLoci": 25
  }
}
```

**Response:**

```json
{
  "score": 0.0
}
```

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Niu, B. et al. (2014). MSIsensor. *Bioinformatics* 30(7):1015-1016; MSIsensor2 README.

## See Also

- [classify_msi_status](classify_msi_status.md), [detect_msi](detect_msi.md), [classify_bethesda_panel](classify_bethesda_panel.md)
