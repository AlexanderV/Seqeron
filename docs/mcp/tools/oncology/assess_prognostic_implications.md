# assess_prognostic_implications

The highest OncoKB prognostic (Px) level of a variant's curated implications.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `assess_prognostic_implications` |
| **Tool Title** | Oncology — Assess Prognostic Implications |
| **Method ID** | `OncologyAnalyzer.AssessPrognosticImplications` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AssessPrognosticImplications` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The prognostic counterpart of [`assess_diagnostic_implications`](assess_diagnostic_implications.md): the maximum over `Px3 < Px2 < Px1`, together with the implications that apply to the queried tumour type. An empty list gives `None`.

Omitting `tumorType` keeps every implication; `oncoTreeJson` resolves the tumour types in an OncoTree document by code or name.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.AssessPrognosticImplications`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.AssessPrognosticImplications`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `implications` | object[] | Yes | — | Curated prognostic implications, each with a Px level and the tumour types it was curated for. |
| `tumorType` | object \| null | No | — | The queried OncoTree tumour type; omit to keep every implication. |
| `oncoTreeJson` | string \| null | No | — | An OncoTree document the tumour types are resolved in by code or name; omit to treat each distinct tumour-type record as its own type. |

### `implications[]` item

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `level` | string | Yes | Px level name: `Px1`, `Px2`, `Px3` or `None`. |
| `tumorTypes` | object[] | Yes | The tumour types the implication was curated for. |
| `excludedTumorTypes` | object[] \| null | Yes | Tumour types the implication does not apply to. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `highestLevel` | string | Highest prognostic level name: `Px1`, `Px2`, `Px3` or `None`. |
| `implications` | object[] | The implications that apply to the queried tumour type, each `{ level, tumorTypes, excludedTumorTypes }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `implications`, an implication, or its `tumorTypes` list is null. |
| 1001 | A level is not a Px level name, or a tumour form is not a defined name. |
| 1001 | `oncoTreeJson` is not a valid OncoTree document (FormatException). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Px3, Px2 and Px1 without a tumour type

**User Prompt:**
> What is the highest prognostic level of these implications?

**Expected Tool Call:**

```json
{
  "tool": "assess_prognostic_implications",
  "arguments": {
    "implications": [
      {
        "level": "Px3",
        "tumorTypes": [
          {
            "code": "MEL",
            "subtype": "Melanoma",
            "mainType": "Melanoma",
            "tissue": "Skin",
            "form": "Solid"
          }
        ]
      },
      {
        "level": "Px2",
        "tumorTypes": [
          {
            "code": "MEL",
            "subtype": "Melanoma",
            "mainType": "Melanoma",
            "tissue": "Skin",
            "form": "Solid"
          }
        ]
      },
      {
        "level": "Px1",
        "tumorTypes": [
          {
            "code": "MEL",
            "subtype": "Melanoma",
            "mainType": "Melanoma",
            "tissue": "Skin",
            "form": "Solid"
          }
        ]
      }
    ]
  }
}
```

**Response:**

```json
{
  "highestLevel": "Px1",
  "implications": [
    {
      "level": "Px3",
      "tumorTypes": [
        {
          "code": "MEL",
          "subtype": "Melanoma",
          "mainType": "Melanoma",
          "tissue": "Skin",
          "form": "Solid"
        }
      ],
      "excludedTumorTypes": null
    },
    {
      "level": "Px2",
      "tumorTypes": [
        {
          "code": "MEL",
          "subtype": "Melanoma",
          "mainType": "Melanoma",
          "tissue": "Skin",
          "form": "Solid"
        }
      ],
      "excludedTumorTypes": null
    },
    {
      "level": "Px1",
      "tumorTypes": [
        {
          "code": "MEL",
          "subtype": "Melanoma",
          "mainType": "Melanoma",
          "tissue": "Skin",
          "form": "Solid"
        }
      ],
      "excludedTumorTypes": null
    }
  ]
}
```

`Px1` is the highest level in the increasing order `Px3 < Px2 < Px1`, and every implication is kept because no tumour type was queried (TestSpec MCP-ONCO-001 D011; OncoKB `LevelUtils.getHighestPrognosticImplicationLevel`). An empty list gives `None`.

## Performance

- **Time Complexity:** O(implications x tumour types) plus the OncoTree parse when given
- **Space Complexity:** O(kept implications)

## References

- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.
- Kundra, R. et al. (2021). OncoTree: A Cancer Classification System for Precision Oncology. *JCO Clinical Cancer Informatics* 5:221-230.

## See Also

[assess_diagnostic_implications](assess_diagnostic_implications.md), [assess_sample_actionability](assess_sample_actionability.md)
