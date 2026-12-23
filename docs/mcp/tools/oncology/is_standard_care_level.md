# is_standard_care_level

Whether an OncoKB level is standard care rather than investigational.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_standard_care_level` |
| **Tool Title** | Oncology — Is Standard-Care Level |
| **Method ID** | `OncologyAnalyzer.IsStandardCareLevel` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsStandardCareLevel` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The standard-care / investigational split of the OncoKB SOP: `Level1` (FDA-recognised biomarker), `Level2` (standard-care biomarker) and `R1` (standard-care resistance biomarker) are standard care; `Level3A`, `Level3B`, `Level4` and `R2` are investigational or hypothetical; `None` is not a level and is therefore not standard care.

This is the split that [`to_fda_evidence_level`](to_fda_evidence_level.md) turns into the FDA tier.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.IsStandardCareLevel`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.IsStandardCareLevel`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `level` | string | Yes | — | OncoKB level name, case-insensitive: Level1, Level2, Level3A, Level3B, Level4, R1, R2 or None. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isStandardCare` | boolean | Whether the level is standard care. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `level` is null, empty, or not an OncoKB level name (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Level 1 is standard care

**User Prompt:**
> Is OncoKB Level 1 standard of care?

**Expected Tool Call:**

```json
{
  "tool": "is_standard_care_level",
  "arguments": {
    "level": "Level1"
  }
}
```

**Response:**

```json
{
  "isStandardCare": true
}
```

An FDA-recognised biomarker is standard care, as are `Level2` and `R1` (TestSpec MCP-ONCO-001 D142; OncoKB SOP v3, Chakravarty et al. 2017).

### Example 2: Level 3A is investigational

**User Prompt:**
> And Level 3A?

**Expected Tool Call:**

```json
{
  "tool": "is_standard_care_level",
  "arguments": {
    "level": "Level3A"
  }
}
```

**Response:**

```json
{
  "isStandardCare": false
}
```

3A, 3B, 4 and R2 are investigational or hypothetical, and `None` is not a level at all (same Evidence row).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- OncoKB Levels of Evidence, Standard Operating Procedure v3 (oncokb.org/levels).
- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.

## See Also

[to_fda_evidence_level](to_fda_evidence_level.md), [compare_oncokb_levels](compare_oncokb_levels.md)
