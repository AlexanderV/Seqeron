# to_fda_evidence_level

Map an OncoKB therapeutic level to the FDA evidence level of its companion-diagnostic tier.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `to_fda_evidence_level` |
| **Tool Title** | Oncology — To FDA Evidence Level |
| **Method ID** | `OncologyAnalyzer.ToFdaEvidenceLevel` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ToFdaEvidenceLevel` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The two-tier collapse OncoKB applies when it reports an alteration's FDA evidence level: `Level1`, `Level2` and `R1` - the levels that are standard of care - become **FDA Level 2** (companion-diagnostic evidence), while `Level3A`, `Level3B`, `Level4` and `R2` - the investigational and hypothetical levels - become **FDA Level 3**. `None` is not a level and stays `None`.

The level name is matched case-insensitively; an unknown name is an input error that lists the allowed names.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.ToFdaEvidenceLevel`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.ToFdaEvidenceLevel`)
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
| `fdaEvidenceLevel` | string | FDA evidence-level name: `Level2`, `Level3` or `None`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `level` is null, empty, or not an OncoKB level name (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Level 1 -> FDA Level 2

**User Prompt:**
> What FDA evidence level does OncoKB Level 1 map to?

**Expected Tool Call:**

```json
{
  "tool": "to_fda_evidence_level",
  "arguments": {
    "level": "Level1"
  }
}
```

**Response:**

```json
{
  "fdaEvidenceLevel": "Level2"
}
```

A standard-care level maps to the companion-diagnostic tier FDA Level 2; the same Evidence row pins `Level2` and `R1` to `Level2` as well (TestSpec MCP-ONCO-001 D184; OncoKB `FdaAlterationUtils.convertToFdaLevel`).

### Example 2: Level 3A -> FDA Level 3

**User Prompt:**
> And Level 3A?

**Expected Tool Call:**

```json
{
  "tool": "to_fda_evidence_level",
  "arguments": {
    "level": "Level3A"
  }
}
```

**Response:**

```json
{
  "fdaEvidenceLevel": "Level3"
}
```

An investigational level maps to FDA Level 3, as do `Level3B`, `Level4` and `R2`; `None` stays `None` (same Evidence row).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.
- OncoKB Levels of Evidence, Standard Operating Procedure v3 (oncokb.org/levels).

## See Also

[is_standard_care_level](is_standard_care_level.md), [compare_oncokb_levels](compare_oncokb_levels.md), [assess_tumor_type_actionability](assess_tumor_type_actionability.md)
