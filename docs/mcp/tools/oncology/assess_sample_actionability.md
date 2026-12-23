# assess_sample_actionability

Roll a sample's annotated variants up to the oncokb-annotator clinical columns.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `assess_sample_actionability` |
| **Tool Title** | Oncology — Assess Sample Actionability |
| **Method ID** | `OncologyAnalyzer.AssessSampleActionability` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AssessSampleActionability` |
| **Backing Unit** | ONCO-ACTION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The sample-level clinical columns of oncokb-annotator, computed over one record per input row.

**The counting rules differ on purpose**, and the tool reproduces them: `sensitiveVariantCount` and `resistanceVariantCount` count **distinct variants** (two rows of the same gene and alteration count once), `diagnosticVariantCount` and `prognosticVariantCount` count **rows** carrying a level, and `variantCount` is oncokb-annotator's `#MUTATIONS`, which counts **input rows**.

A variant is named by its `variantName` when one is given, otherwise by `gene` + a space + `proteinChange`. That name is what appears in `therapiesByLevel`, `oncogenicVariants`, `germlinePathogenicVariants` and `resistanceVariants`.

`oncogenicVariants` lists the rows whose `oncogenicity` is `Oncogenic`, `LikelyOncogenic` or `PredictedOncogenic`; `resistanceVariants` the rows whose `oncogenicity` is `Resistance`; `germlinePathogenicVariants` the rows whose `pathogenicity` is `Pathogenic` or `LikelyPathogenic`.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Actionability.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs) (`OncologyAnalyzer.AssessSampleActionability`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.AssessSampleActionability`)
- Algorithm doc: [Clinical_Actionability_Assessment.md](../../../algorithms/Oncology/Clinical_Actionability_Assessment.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-ACTION-001-Evidence.md](../../../Evidence/ONCO-ACTION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-ACTION-001.md](../../../../tests/TestSpecs/ONCO-ACTION-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `variants` | object[] | Yes | — | The annotated variants of one sample, one record per input row. |

### `variants[]` row

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `variant` | object | Yes | The variant: `{ gene, proteinChange, associations }`. |
| `diagnostic` | string | Yes | Diagnostic level name: `Dx1`, `Dx2`, `Dx3` or `None`. |
| `prognostic` | string | Yes | Prognostic level name: `Px1`, `Px2`, `Px3` or `None`. |
| `oncogenicity` | string \| null | Yes | Oncogenicity name; omit for unknown. |
| `pathogenicity` | string \| null | Yes | Germline pathogenicity name; omit for unknown. |
| `variantName` | string \| null | Yes | Display name; omit to use `gene` + `proteinChange`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `highestLevel` | string | Highest therapeutic level in the combined order. |
| `highestSensitiveLevel` | string | Highest sensitivity level. |
| `highestResistanceLevel` | string | Highest resistance level. |
| `highestDiagnosticLevel` | string | Highest diagnostic level. |
| `highestPrognosticLevel` | string | Highest prognostic level. |
| `therapiesByLevel` | object | The drugs reported at each level, keyed by level name, each `{ drug, variant }`. |
| `sensitiveVariantCount` | integer | Distinct variants with a sensitivity level. |
| `resistanceVariantCount` | integer | Distinct variants with a resistance level. |
| `diagnosticVariantCount` | integer | Rows carrying a diagnostic level. |
| `prognosticVariantCount` | integer | Rows carrying a prognostic level. |
| `variantCount` | integer | oncokb-annotator `#MUTATIONS`: the number of input rows. |
| `oncogenicVariants` | string[] | Names of the oncogenic rows. |
| `germlinePathogenicVariants` | string[] | Names of the germline-pathogenic rows. |
| `resistanceVariants` | string[] | Names of the rows annotated `Resistance`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `variants`, a row, its `variant`, or the variant's `associations` list is null. |
| 1001 | A `gene` or `proteinChange` is empty or whitespace. |
| 1001 | A level, oncogenicity or pathogenicity name is not a defined name (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Two rows of one variant plus a resistance variant

**User Prompt:**
> Roll this sample's three annotated rows up to the clinical columns.

**Expected Tool Call:**

```json
{
  "tool": "assess_sample_actionability",
  "arguments": {
    "variants": [
      {
        "variant": {
          "gene": "BRAF",
          "proteinChange": "p.V600E",
          "associations": [
            {
              "drug": "Vemurafenib",
              "level": "Level1"
            }
          ]
        },
        "diagnostic": "None",
        "prognostic": "None"
      },
      {
        "variant": {
          "gene": "BRAF",
          "proteinChange": "p.V600E",
          "associations": [
            {
              "drug": "Dabrafenib",
              "level": "Level1"
            }
          ]
        },
        "diagnostic": "None",
        "prognostic": "None"
      },
      {
        "variant": {
          "gene": "EGFR",
          "proteinChange": "p.T790M",
          "associations": [
            {
              "drug": "Osimertinib",
              "level": "R1"
            }
          ]
        },
        "diagnostic": "Dx2",
        "prognostic": "Px1"
      }
    ]
  }
}
```

**Response:**

```json
{
  "highestLevel": "R1",
  "highestSensitiveLevel": "Level1",
  "highestResistanceLevel": "R1",
  "highestDiagnosticLevel": "Dx2",
  "highestPrognosticLevel": "Px1",
  "therapiesByLevel": {
    "Level1": [
      {
        "drug": "Vemurafenib",
        "variant": "BRAF p.V600E"
      },
      {
        "drug": "Dabrafenib",
        "variant": "BRAF p.V600E"
      }
    ],
    "R1": [
      {
        "drug": "Osimertinib",
        "variant": "EGFR p.T790M"
      }
    ]
  },
  "sensitiveVariantCount": 1,
  "resistanceVariantCount": 1,
  "diagnosticVariantCount": 1,
  "prognosticVariantCount": 1,
  "variantCount": 3,
  "oncogenicVariants": [],
  "germlinePathogenicVariants": [],
  "resistanceVariants": []
}
```

`R1` outranks `Level1` in the combined order, so it is the sample's `highestLevel`. The two BRAF rows are the **same distinct variant**, so `sensitiveVariantCount` is 1 while `variantCount` (`#MUTATIONS`) is 3 - the two counts answer different questions. `resistanceVariants` stays empty because it lists rows annotated with the **oncogenicity** `Resistance`, which none of these rows carries, not rows with an R level (TestSpec MCP-ONCO-001 D012; oncokb-annotator `AnnotatorCore.process_clinical_data`).

## Performance

- **Time Complexity:** O(total associations)
- **Space Complexity:** O(distinct variants + reported therapies)

## References

- oncokb-annotator (`AnnotatorCore.py`), README HIGHEST_LEVEL / clinical columns.
- Chakravarty, D. et al. (2017). OncoKB: A Precision Oncology Knowledge Base. *JCO Precision Oncology* 1:1-16.

## See Also

[assess_actionability](assess_actionability.md), [assess_diagnostic_implications](assess_diagnostic_implications.md), [assess_prognostic_implications](assess_prognostic_implications.md)
