# get_therapy_recommendations

Order a variant's therapy associations most actionable first.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `get_therapy_recommendations` |
| **Tool Title** | Oncology — Get Therapy Recommendations |
| **Method ID** | `OncologyAnalyzer.GetTherapyRecommendations` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.GetTherapyRecommendations` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

A **stable** sort of the variant's associations by the combined order, most actionable first: associations that share a level keep the order they were given in, so a curator's own preference within a level survives. A variant with no associations yields an empty list rather than an error.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.GetTherapyRecommendations`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.GetTherapyRecommendations`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `variant` | object | Yes | — | The variant: a gene symbol, an alteration and its therapy associations. |

### `variant` object

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `gene` | string | Yes | Hugo gene symbol. |
| `proteinChange` | string | Yes | Alteration name, e.g. `V600E`. |
| `associations` | object[] | Yes | Therapy associations, each `{ drug, level }`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `associations` | object[] | The variant's associations ordered most actionable first, each `{ drug, level }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `variant` or its `associations` list is null. |
| 1001 | `gene` or `proteinChange` is empty or whitespace. |
| 1001 | An association level is not an OncoKB level name. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Level 4, 1 and 3A ordered

**User Prompt:**
> Which therapies should I consider first for this variant?

**Expected Tool Call:**

```json
{
  "tool": "get_therapy_recommendations",
  "arguments": {
    "variant": {
      "gene": "BRAF",
      "proteinChange": "V600E",
      "associations": [
        {
          "drug": "DrugC",
          "level": "Level4"
        },
        {
          "drug": "DrugA",
          "level": "Level1"
        },
        {
          "drug": "DrugB",
          "level": "Level3A"
        }
      ]
    }
  }
}
```

**Response:**

```json
{
  "associations": [
    {
      "drug": "DrugA",
      "level": "Level1"
    },
    {
      "drug": "DrugB",
      "level": "Level3A"
    },
    {
      "drug": "DrugC",
      "level": "Level4"
    }
  ]
}
```

The combined order puts `Level1` before `Level3A` before `Level4` (TestSpec MCP-ONCO-001 D116; oncokb-annotator README `HIGHEST_LEVEL`).

## Performance

- **Time Complexity:** O(n log n) over the associations (stable sort)
- **Space Complexity:** O(n)

## References

- oncokb-annotator (`AnnotatorCore.py`), README HIGHEST_LEVEL / clinical columns.
- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.

## See Also

[classify_actionability_level](classify_actionability_level.md), [compare_oncokb_levels](compare_oncokb_levels.md), [assess_tumor_type_actionability](assess_tumor_type_actionability.md)
