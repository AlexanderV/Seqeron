# classify_hrd_status

Classify a combined HRD score against the myChoice / Telli 2016 cut-off of 42.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_hrd_status` |
| **Tool Title** | Oncology — Classify HRD Status |
| **Method ID** | `OncologyAnalyzer.ClassifyHRDStatus` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyHrdStatus` |
| **Backing Unit** | ONCO-HRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Maps the combined score to the two-state myChoice call: `HrdHigh` at or above the cut-off of 42, `HrdNegative` below it. The score must be non-negative.

The exact inclusivity of the cut-off is an **open question of the backing unit** (MCP-ONCO-001 Evidence S7, OQ-3): the Telli 2016 abstract is quoted as "HRD score >= 42" in the unit's Evidence file, while the PMC rendering of the same sentence reads "> 42", and the full text could not be opened in this sandbox. The MCP tests therefore use scores far from the boundary (47 high, 12 negative) and the boundary stays a library-level matter.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.ClassifyHRDStatus`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.ClassifyHrdStatus`)
- Algorithm doc: [HRD_Score.md](../../../algorithms/Oncology/HRD_Score.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HRD-001-Evidence.md](../../../Evidence/ONCO-HRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HRD-001.md](../../../../tests/TestSpecs/ONCO-HRD-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `score` | integer | Yes | — | Combined HRD score (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `status` | string | HRD status name: `HrdNegative` or `HrdHigh`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The score cannot be negative (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Score 47 -> HRD-high

**User Prompt:**
> Is an HRD score of 47 HRD-high?

**Expected Tool Call:**

```json
{
  "tool": "classify_hrd_status",
  "arguments": {
    "score": 47
  }
}
```

**Response:**

```json
{
  "status": "HrdHigh"
}
```

Above the Telli 2016 cut-off (TestSpec MCP-ONCO-001 D044; boundary avoided, OQ-3).

### Example 2: Score 12 -> HRD-negative

**User Prompt:**
> And an HRD score of 12?

**Expected Tool Call:**

```json
{
  "tool": "classify_hrd_status",
  "arguments": {
    "score": 12
  }
}
```

**Response:**

```json
{
  "status": "HrdNegative"
}
```

Below the cut-off (ONCO-HRD-001 Evidence, triple 5/4/3 = 12).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Telli, M. L. et al. (2016). Homologous Recombination Deficiency (HRD) Score Predicts Response to Platinum-Containing Neoadjuvant Chemotherapy in Patients with Triple-Negative Breast Cancer. *Clinical Cancer Research* 22(15):3764-3773.

## See Also

[hrd_score](hrd_score.md), [detect_hrd](detect_hrd.md), [detect_hrd_from_components](detect_hrd_from_components.md)
