# detect_msi

Count, score and classify microsatellite instability from per-locus flags.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `detect_msi` |
| **Title** | Oncology — Detect MSI |
| **Method ID** | `OncologyAnalyzer.DetectMSI` |
| **Binding** | `OncologyTools.DetectMsi` |
| **Backing unit** | ONCO-MSI-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The aggregate of `msi_score` and `classify_msi_status`: the flag vector is counted, scored and classified in one call, and the counts are returned beside the score so the denominator is visible. TestSpec D075 pins 25 flags of which 5 are true to score 0.20 and status `MSI_High`.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.DetectMsi`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.DetectMSI`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S075 / D075)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `locusUnstableFlags` | boolean[] | Yes | One flag per evaluated microsatellite locus; true = unstable. At least one locus is required. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `unstableLoci` | integer | Number of unstable loci. |
| `totalLoci` | integer | Number of evaluated loci. |
| `score` | number | Unstable loci divided by evaluated loci. |
| `status` | string | MSI status name: MSS, MSI_Low or MSI_High. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null flag vector; empty flag vector (the score needs at least one evaluated locus). |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: 25 loci, 5 unstable (TestSpec D075)

**User Prompt:**
> Five of these 25 microsatellite loci are unstable — is the sample MSI-high?

**Expected Tool Call:**

```json
{
  "tool": "detect_msi",
  "arguments": {
    "locusUnstableFlags": [true, true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false]
  }
}
```

**Response:**

```json
{
  "unstableLoci": 5,
  "totalLoci": 25,
  "score": 0.2,
  "status": "MSI_High"
}
```

5 / 25 = 0.20, which the inclusive MSIsensor2 cut-off calls MSI_High (TestSpec D075).

## Performance

- **Time Complexity:** O(n) in the loci
- **Space Complexity:** O(1) incremental

## References

- Niu, B. et al. (2014). MSIsensor. *Bioinformatics* 30(7):1015-1016; MSIsensor2 README.

## See Also

- [msi_score](msi_score.md), [classify_msi_status](classify_msi_status.md), [classify_bethesda_panel](classify_bethesda_panel.md)
