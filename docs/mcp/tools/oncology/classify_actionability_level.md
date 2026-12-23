# classify_actionability_level

Collapse a variant's therapy associations to its single highest OncoKB level.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_actionability_level` |
| **Tool Title** | Oncology — Classify Actionability Level |
| **Method ID** | `OncologyAnalyzer.ClassifyActionabilityLevel` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyActionabilityLevel` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The maximum of the variant's association levels in the combined order (see [`compare_oncokb_levels`](compare_oncokb_levels.md)). A variant whose associations are all at `None`, or which has none at all, is reported as `None`.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.ClassifyActionabilityLevel`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.ClassifyActionabilityLevel`)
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
| `level` | string | The variant's highest OncoKB level name. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `variant` or its `associations` list is null. |
| 1001 | `gene` or `proteinChange` is empty or whitespace ("A non-empty symbol is required."). |
| 1001 | An association level is not an OncoKB level name. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Highest of 3B, 2 and 4

**User Prompt:**
> What is the actionability level of this variant?

**Expected Tool Call:**

```json
{
  "tool": "classify_actionability_level",
  "arguments": {
    "variant": {
      "gene": "BRAF",
      "proteinChange": "V600E",
      "associations": [
        {
          "drug": "DrugA",
          "level": "Level3B"
        },
        {
          "drug": "DrugB",
          "level": "Level2"
        },
        {
          "drug": "DrugC",
          "level": "Level4"
        }
      ]
    }
  }
}
```

**Response:**

```json
{
  "level": "Level2"
}
```

`Level2` is the highest of the three in the combined order (TestSpec MCP-ONCO-001 D035; OncoKB `LevelUtils`).

## Performance

- **Time Complexity:** O(associations)
- **Space Complexity:** O(1)

## References

- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.
- oncokb-annotator (`AnnotatorCore.py`), README HIGHEST_LEVEL / clinical columns.

## See Also

[assess_actionability](assess_actionability.md), [get_therapy_recommendations](get_therapy_recommendations.md), [compare_oncokb_levels](compare_oncokb_levels.md)
