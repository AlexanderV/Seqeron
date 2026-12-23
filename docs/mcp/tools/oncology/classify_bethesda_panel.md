# classify_bethesda_panel

Classify a Bethesda marker panel as MSS, MSI-Low or MSI-High.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_bethesda_panel` |
| **Title** | Oncology — Classify Bethesda Panel |
| **Method ID** | `OncologyAnalyzer.ClassifyBethesdaPanel` |
| **Binding** | `OncologyTools.ClassifyBethesdaPanel` |
| **Backing unit** | ONCO-MSI-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

On the five-marker NCI Bethesda reference panel the counting rule of Boland et al. 1998 applies: two or more unstable markers are MSI-High, exactly one is MSI-Low and none is MSS. For a panel of more than five markers the library switches to the fraction cut-off `largePanelMsiHighFraction` (library default 0.30). TestSpec D037 pins 1/5 -> MSI_Low, 2/5 -> MSI_High, 0/5 -> MSS.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.ClassifyBethesdaPanel`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.ClassifyBethesdaPanel`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S037 / D037)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `unstableMarkers` | integer | Yes | Number of unstable markers (0 <= unstableMarkers <= totalMarkers). |
| `totalMarkers` | integer | Yes | Number of markers in the panel (> 0). |
| `largePanelMsiHighFraction` | number | No | MSI-High fraction applied to panels larger than five markers, in (0, 1]; library default 0.30. |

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
| 1001 | Negative unstable-marker count; total marker count of zero or less; unstable count above the total; MSI-High fraction outside (0, 1] or not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: One unstable Bethesda marker (TestSpec D037)

**Expected Tool Call:**

```json
{
  "tool": "classify_bethesda_panel",
  "arguments": {
    "unstableMarkers": 1,
    "totalMarkers": 5
  }
}
```

**Response:**

```json
{
  "status": "MSI_Low"
}
```

### Example 2: Two unstable Bethesda markers (TestSpec D037)

**User Prompt:**
> Two of the five Bethesda markers are unstable — what is the MSI status?

**Expected Tool Call:**

```json
{
  "tool": "classify_bethesda_panel",
  "arguments": {
    "unstableMarkers": 2,
    "totalMarkers": 5
  }
}
```

**Response:**

```json
{
  "status": "MSI_High"
}
```

### Example 3: No unstable marker (TestSpec D037)

**Expected Tool Call:**

```json
{
  "tool": "classify_bethesda_panel",
  "arguments": {
    "unstableMarkers": 0,
    "totalMarkers": 5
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

- Boland, C. R. et al. (1998). A National Cancer Institute workshop on microsatellite instability. *Cancer Research* 58:5248-5257.
- Niu, B. et al. (2014). MSIsensor. *Bioinformatics* 30(7):1015-1016; MSIsensor2 README.

## See Also

- [msi_score](msi_score.md), [classify_msi_status](classify_msi_status.md), [detect_msi](detect_msi.md)
