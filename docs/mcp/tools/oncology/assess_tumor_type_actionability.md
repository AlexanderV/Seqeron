# assess_tumor_type_actionability

OncoKB therapy reporting for one alteration in one tumour type, with indication propagation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `assess_tumor_type_actionability` |
| **Tool Title** | Oncology — Assess Tumor-Type Actionability |
| **Method ID** | `OncologyAnalyzer.AssessTumorTypeActionability` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AssessTumorTypeActionability` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The full OncoKB reporting path for one alteration in one indication:

1. a row curated **for the queried type** (or for any type) keeps its curated level; 2. a **sensitivity** row curated in another indication of the same tumour form propagates to `Level3B` (see [`default_propagation_level`](default_propagation_level.md)); 3. one therapy is reported **once**, at its highest level, whatever order its drugs are written in (the drug set, not the string, identifies the therapy); 4. each reported therapy carries its FDA evidence level (see [`to_fda_evidence_level`](to_fda_evidence_level.md)).

**Without a `tumorType` nothing is propagated** and the curated levels are listed as they stand - the "evidence of all tumour types" view.

`oncoTreeJson` is an OncoTree document (the JSON of `oncotree.mskcc.org/api/tumorTypes/tree`) in which the tumour types are resolved by code or name, so a row curated for a broader type reaches its subtypes. Omitted, each distinct tumour-type record is its own type with no hierarchy.

A row curated at `Level3B` is rejected: 3B is a propagation result, not a curated level.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.AssessTumorTypeActionability`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.AssessTumorTypeActionability`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `gene` | string | Yes | — | Hugo gene symbol of the alteration. |
| `alteration` | string | Yes | — | Alteration name, e.g. V600E. |
| `evidence` | object[] | Yes | — | Curated therapeutic evidence rows; Level3B is not a curated level and is rejected. |
| `tumorType` | object \| null | No | — | The queried OncoTree tumour type; omit for no tumour-type propagation. |
| `oncoTreeJson` | string \| null | No | — | An OncoTree document (the JSON of oncotree.mskcc.org/api/tumorTypes/tree) the tumour types are resolved in by code or name; omit to treat each distinct tumour-type record as its own type. |

### `evidence[]` row

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `level` | string | Yes | Curated OncoKB level; `Level3B` is rejected. |
| `tumorTypes` | object[] | Yes | The tumour types the row was curated for. |
| `therapies` | object[] | Yes | The therapies, each `{ drugs: string[] }`. |
| `alterations` | string[] \| null | Yes | Alterations the row applies to; omit for any. |
| `excludedTumorTypes` | object[] \| null | Yes | Tumour types the row does not apply to. |
| `solidPropagationLevel` | string \| null | Yes | Curated solid-tumour propagation level overriding the default. |
| `liquidPropagationLevel` | string \| null | Yes | Curated liquid-tumour propagation level overriding the default. |
| `broaderAlterations` | string[] \| null | Yes | Broader alterations the row also covers. |

### `tumorType` / `tumorTypes[]` object (OncoTree)

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `code` | string \| null | Yes | OncoTree code, e.g. `MEL`. |
| `subtype` | string \| null | Yes | OncoTree subtype name. |
| `mainType` | string | Yes | OncoTree main type name. |
| `tissue` | string \| null | Yes | OncoTree tissue name. |
| `form` | string | Yes | Tumour form: `Solid`, `Liquid`, `Mixed` or `Unknown`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `assessment` | object | The alteration's level assessment over the reported therapies (same shape as `assess_actionability`). |
| `therapies` | object[] | The reported therapies, each `{ therapy: { drugs, name }, level, fdaLevel }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `gene`, `alteration` is empty or whitespace, or `evidence`, a row or one of its lists is null. |
| 1001 | A row is curated at `Level3B`, or propagates to a level other than `Level3B`, `Level4` or `None`. |
| 1001 | A level or tumour form name is not a defined name (the message lists the allowed names). |
| 1001 | `oncoTreeJson` is not a valid OncoTree document (FormatException). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: A Level 1 row in the queried tumour type

**User Prompt:**
> What therapies does BRAF V600E have in melanoma on this evidence?

**Expected Tool Call:**

```json
{
  "tool": "assess_tumor_type_actionability",
  "arguments": {
    "gene": "BRAF",
    "alteration": "V600E",
    "evidence": [
      {
        "level": "Level1",
        "tumorTypes": [
          {
            "code": "MEL",
            "subtype": "Melanoma",
            "mainType": "Melanoma",
            "tissue": "Skin",
            "form": "Solid"
          }
        ],
        "therapies": [
          {
            "drugs": [
              "Vemurafenib"
            ]
          }
        ]
      }
    ],
    "tumorType": {
      "code": "MEL",
      "subtype": "Melanoma",
      "mainType": "Melanoma",
      "tissue": "Skin",
      "form": "Solid"
    }
  }
}
```

**Response:**

```json
{
  "assessment": {
    "gene": "BRAF",
    "proteinChange": "V600E",
    "associations": [
      {
        "drug": "Vemurafenib",
        "level": "Level1"
      }
    ],
    "highestSensitiveLevel": "Level1",
    "highestResistanceLevel": "None",
    "highestCombinedLevel": "Level1",
    "isActionable": true
  },
  "therapies": [
    {
      "therapy": {
        "drugs": [
          "Vemurafenib"
        ],
        "name": "Vemurafenib"
      },
      "level": "Level1",
      "fdaLevel": "Level2"
    }
  ]
}
```

The row is curated for the queried type, so it keeps `Level1` with no propagation; `fdaLevel` is the companion-diagnostic tier of `Level1`, i.e. `Level2`. The `assessment` is the single-variant assessment over the reported therapies, whose `drug` is the therapy's `name` (the drugs joined with `+`). Without `oncoTreeJson` the two identical tumour-type records are the same type (MCP-ONCO-001 Evidence, tumour-type reporting rows; Chakravarty et al. 2017).

## Performance

- **Time Complexity:** O(rows x therapies) plus the OncoTree parse when `oncoTreeJson` is given
- **Space Complexity:** O(reported therapies)

## References

- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.
- Kundra, R. et al. (2021). OncoTree: A Cancer Classification System for Precision Oncology. *JCO Clinical Cancer Informatics* 5:221-230.
- OncoKB Levels of Evidence, Standard Operating Procedure v3 (oncokb.org/levels).

## See Also

[default_propagation_level](default_propagation_level.md), [to_fda_evidence_level](to_fda_evidence_level.md), [assess_actionability](assess_actionability.md)
