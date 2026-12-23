# compare_oncokb_levels

Compare two OncoKB levels in the combined order R1 > 1 > 2 > 3A > 3B > 4 > R2.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `compare_oncokb_levels` |
| **Tool Title** | Oncology — Compare OncoKB Levels |
| **Method ID** | `OncologyAnalyzer.CompareLevels` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CompareOncokbLevels` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The single order oncokb-annotator uses for its `HIGHEST_LEVEL` column, in which resistance and sensitivity levels are interleaved: `R1 > Level1 > Level2 > Level3A > Level3B > Level4 > R2`, with `None` below every level. Standard-care resistance (`R1`) therefore outranks FDA-recognised sensitivity (`Level1`), and investigational sensitivity (`Level4`) outranks hypothetical resistance (`R2`).

The result is the sign of the comparison: negative when the first level ranks below the second, zero when they are equal, positive when it ranks above.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.CompareLevels`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.CompareOncokbLevels`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `level` | string | Yes | — | First OncoKB level name, case-insensitive. |
| `other` | string | Yes | — | Second OncoKB level name, case-insensitive. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `comparison` | integer | Negative, zero or positive as the first level ranks below, equal to or above the second. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `level` or `other` is null, empty, or not an OncoKB level name (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: R1 outranks Level 1

**User Prompt:**
> Does R1 outrank Level 1 in OncoKB's combined order?

**Expected Tool Call:**

```json
{
  "tool": "compare_oncokb_levels",
  "arguments": {
    "level": "R1",
    "other": "Level1"
  }
}
```

**Response:**

```json
{
  "comparison": 1
}
```

Standard-care resistance sits above FDA-recognised sensitivity in the combined order, so the comparison is positive (TestSpec MCP-ONCO-001 D055; oncokb-annotator `HIGHEST_LEVEL`).

### Example 2: A level equals itself

**User Prompt:**
> And Level 2 against Level 2?

**Expected Tool Call:**

```json
{
  "tool": "compare_oncokb_levels",
  "arguments": {
    "level": "Level2",
    "other": "Level2"
  }
}
```

**Response:**

```json
{
  "comparison": 0
}
```

Equal ranks compare to zero; the same Evidence row also pins `Level4` above `R2`.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- oncokb-annotator (`AnnotatorCore.py`), README HIGHEST_LEVEL / clinical columns.
- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.

## See Also

[classify_actionability_level](classify_actionability_level.md), [get_therapy_recommendations](get_therapy_recommendations.md), [to_fda_evidence_level](to_fda_evidence_level.md)
