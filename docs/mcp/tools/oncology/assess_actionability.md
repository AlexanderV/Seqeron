# assess_actionability

Assess several variants at once: sensitivity, resistance and combined levels, in input order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `assess_actionability` |
| **Tool Title** | Oncology — Assess Actionability |
| **Method ID** | `OncologyAnalyzer.AssessActionability` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AssessActionability` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

One assessment per input variant, **in input order**: the highest sensitivity level over `Level1`-`Level4`, the highest resistance level over `R1`, `R2`, the highest of both in the combined order, and whether the variant is actionable at all. The variant's gene, alteration and associations are echoed so an assessment can be read on its own.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.AssessActionability`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.AssessActionability`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `variants` | object[] | Yes | — | The variants, each with a gene symbol, an alteration and its therapy associations. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `assessments` | object[] | One assessment per input variant, in input order: `gene`, `proteinChange`, `associations`, `highestSensitiveLevel`, `highestResistanceLevel`, `highestCombinedLevel`, `isActionable`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `variants`, a variant, or a variant's `associations` list is null. |
| 1001 | A `gene` or `proteinChange` is empty or whitespace. |
| 1001 | An association level is not an OncoKB level name. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: A sensitivity variant and a resistance variant

**User Prompt:**
> Assess these two variants.

**Expected Tool Call:**

```json
{
  "tool": "assess_actionability",
  "arguments": {
    "variants": [
      {
        "gene": "BRAF",
        "proteinChange": "V600E",
        "associations": [
          {
            "drug": "Vemurafenib",
            "level": "Level1"
          }
        ]
      },
      {
        "gene": "EGFR",
        "proteinChange": "T790M",
        "associations": [
          {
            "drug": "Gefitinib",
            "level": "R1"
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
  "assessments": [
    {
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
    {
      "gene": "EGFR",
      "proteinChange": "T790M",
      "associations": [
        {
          "drug": "Gefitinib",
          "level": "R1"
        }
      ],
      "highestSensitiveLevel": "None",
      "highestResistanceLevel": "R1",
      "highestCombinedLevel": "R1",
      "isActionable": true
    }
  ]
}
```

Each variant keeps its position, and the sensitivity and resistance maxima are computed over their own level sets: a resistance-only variant has no sensitivity level and vice versa (TestSpec MCP-ONCO-001 D009, which pins one assessment per input variant in input order; oncokb-annotator `AnnotatorCore`).

## Performance

- **Time Complexity:** O(total associations)
- **Space Complexity:** O(variants)

## References

- oncokb-annotator (`AnnotatorCore.py`), README HIGHEST_LEVEL / clinical columns.
- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.

## See Also

[classify_actionability_level](classify_actionability_level.md), [assess_sample_actionability](assess_sample_actionability.md), [assess_tumor_type_actionability](assess_tumor_type_actionability.md)
