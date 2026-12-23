# assess_diagnostic_implications

The highest OncoKB diagnostic (Dx) level of a variant's curated implications.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `assess_diagnostic_implications` |
| **Tool Title** | Oncology — Assess Diagnostic Implications |
| **Method ID** | `OncologyAnalyzer.AssessDiagnosticImplications` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AssessDiagnosticImplications` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The maximum over the diagnostic order `Dx3 < Dx2 < Dx1`, together with the implications that **apply to the queried tumour type**. An empty list, or implications none of which applies, gives `None`.

Omitting `tumorType` keeps **every** implication; `oncoTreeJson` resolves the tumour types in an OncoTree document by code or name, so an implication curated for a broader type reaches its subtypes. Omitted, each distinct tumour-type record is its own type.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.AssessDiagnosticImplications`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.AssessDiagnosticImplications`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `implications` | object[] | Yes | — | Curated diagnostic implications, each with a Dx level and the tumour types it was curated for. |
| `tumorType` | object \| null | No | — | The queried OncoTree tumour type; omit to keep every implication. |
| `oncoTreeJson` | string \| null | No | — | An OncoTree document the tumour types are resolved in by code or name; omit to treat each distinct tumour-type record as its own type. |

### `implications[]` item

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `level` | string | Yes | Dx level name: `Dx1`, `Dx2`, `Dx3` or `None`. |
| `tumorTypes` | object[] | Yes | The tumour types the implication was curated for. |
| `excludedTumorTypes` | object[] \| null | Yes | Tumour types the implication does not apply to. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `highestLevel` | string | Highest diagnostic level name: `Dx1`, `Dx2`, `Dx3` or `None`. |
| `implications` | object[] | The implications that apply to the queried tumour type, each `{ level, tumorTypes, excludedTumorTypes }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `implications`, an implication, or its `tumorTypes` list is null. |
| 1001 | A level is not a Dx level name, or a tumour form is not a defined name. |
| 1001 | `oncoTreeJson` is not a valid OncoTree document (FormatException). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Dx3, Dx2 and Dx1 without a tumour type

**User Prompt:**
> What is the highest diagnostic level of these implications?

**Expected Tool Call:**

```json
{
  "tool": "assess_diagnostic_implications",
  "arguments": {
    "implications": [
      {
        "level": "Dx3",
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
        "level": "Dx2",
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
        "level": "Dx1",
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
  "highestLevel": "Dx1",
  "implications": [
    {
      "level": "Dx3",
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
      "level": "Dx2",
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
      "level": "Dx1",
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

`Dx1` is the highest level in the increasing order `Dx3 < Dx2 < Dx1`, and with no `tumorType` every implication is kept, in input order - three in, three out (TestSpec MCP-ONCO-001 D010; OncoKB `LevelUtils.getHighestDiagnosticImplicationLevel`). An empty list gives `None`.

## Performance

- **Time Complexity:** O(implications x tumour types) plus the OncoTree parse when given
- **Space Complexity:** O(kept implications)

## References

- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.
- Kundra, R. et al. (2021). OncoTree: A Cancer Classification System for Precision Oncology. *JCO Clinical Cancer Informatics* 5:221-230.

## See Also

[assess_prognostic_implications](assess_prognostic_implications.md), [assess_sample_actionability](assess_sample_actionability.md), [assess_tumor_type_actionability](assess_tumor_type_actionability.md)
