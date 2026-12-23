# default_propagation_level

The level a curated therapeutic evidence row takes in another indication of the same tumour form.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `default_propagation_level` |
| **Tool Title** | Oncology — Default Propagation Level |
| **Method ID** | `OncologyAnalyzer.DefaultPropagationLevel` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DefaultPropagationLevel` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

OncoKB's indication-propagation rule. A sensitivity row curated at `Level1`, `Level2` or `Level3A` in one indication is reported at **`Level3B`** in another indication of the **same** tumour form - the evidence is compelling but not in the queried type. `Level4` does not propagate at all, and nothing propagates when the two forms differ or when either is `Unknown`: the answer is then `None`.

All three names are matched case-insensitively.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.DefaultPropagationLevel`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.DefaultPropagationLevel`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `level` | string | Yes | — | OncoKB level name of the curated row, case-insensitive. |
| `evidenceForm` | string | Yes | — | Tumour form the evidence was curated in, case-insensitive: Solid, Liquid, Mixed or Unknown. |
| `tumorForm` | string | Yes | — | Tumour form of the queried indication, case-insensitive: Solid, Liquid, Mixed or Unknown. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `level` | string | The propagated OncoKB level name: `Level3B` or `None`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `level` is not an OncoKB level name, or a form is not one of `Solid`, `Liquid`, `Mixed`, `Unknown` (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Solid-tumour Level 1 propagates to 3B

**User Prompt:**
> A Level 1 solid-tumour row - what level does it take in a different solid tumour?

**Expected Tool Call:**

```json
{
  "tool": "default_propagation_level",
  "arguments": {
    "level": "Level1",
    "evidenceForm": "Solid",
    "tumorForm": "Solid"
  }
}
```

**Response:**

```json
{
  "level": "Level3B"
}
```

`Level1`, `Level2` and `Level3A` all propagate to `Level3B` within the same form (TestSpec MCP-ONCO-001 D064; OncoKB `LevelUtils.getDefaultPropagationLevelByTumorForm`).

### Example 2: Nothing propagates across forms

**User Prompt:**
> And from a solid tumour to a liquid one?

**Expected Tool Call:**

```json
{
  "tool": "default_propagation_level",
  "arguments": {
    "level": "Level1",
    "evidenceForm": "Solid",
    "tumorForm": "Liquid"
  }
}
```

**Response:**

```json
{
  "level": "None"
}
```

Propagation is confined to one tumour form; the same Evidence row also pins `Level4` (Solid, Solid) -> `None` and `Level1` (Unknown, Solid) -> `None`.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.
- OncoKB Levels of Evidence, Standard Operating Procedure v3 (oncokb.org/levels).

## See Also

[assess_tumor_type_actionability](assess_tumor_type_actionability.md), [compare_oncokb_levels](compare_oncokb_levels.md), [to_fda_evidence_level](to_fda_evidence_level.md)
