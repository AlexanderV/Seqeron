# identify_expression_outliers

Find the over- and under-expressed genes of a sample against per-gene reference cohorts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_expression_outliers` |
| **Tool Title** | Oncology — Identify Expression Outliers |
| **Method ID** | `OncologyAnalyzer.IdentifyOutlierGenes` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyExpressionOutliers` |
| **Backing Unit** | ONCO-EXPR-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Z-scores every gene of `sampleExpression` against **its own** cohort in `referenceCohorts` (same gene symbol, ordinal match) and reports the genes whose absolute z-score **exceeds** `threshold`, each with its z-score and the direction of the deviation (`Over` or `Under`). A gene of the sample that has no cohort is skipped rather than rejected.

The default threshold is the library constant `DefaultExpressionOutlierThreshold = 2.0`, the cBioPortal convention. A gene whose cohort has no variance has an undefined z-score, reported as JSON `null` (INV-7).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.IdentifyOutlierGenes`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.IdentifyExpressionOutliers`)
- Algorithm doc: [Tumor_Gene_Expression_Outlier.md](../../../algorithms/Oncology/Tumor_Gene_Expression_Outlier.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-EXPR-001-Evidence.md](../../../Evidence/ONCO-EXPR-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-EXPR-001.md](../../../../tests/TestSpecs/ONCO-EXPR-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `sampleExpression` | object | Yes | — | The sample's expression value per gene, keyed by gene symbol. |
| `referenceCohorts` | object | Yes | — | The reference cohort per gene, keyed by the same gene symbols; a gene without a cohort is skipped. |
| `threshold` | number | No | 2.0 | Absolute z-score a gene must exceed to be an outlier (finite, > 0); library default 2.0 (cBioPortal). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `outliers` | object[] | The outlier genes, each with `gene`, `zScore` (null when not finite) and `direction` (`Over` \| `Under`). |

## Errors

| Code | Message |
|------|---------|
| 1001 | `sampleExpression` or `referenceCohorts` is null, or a cohort is null. |
| 1001 | A gene key is empty or whitespace ("A non-empty symbol is required."). |
| 1001 | `threshold` is not finite or not positive. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: One over-expressed gene at the default threshold

**User Prompt:**
> Which of these genes is an expression outlier?

**Expected Tool Call:**

```json
{
  "tool": "identify_expression_outliers",
  "arguments": {
    "sampleExpression": {
      "MYC": 10.0,
      "GAPDH": 4.0
    },
    "referenceCohorts": {
      "MYC": [
        2,
        2,
        4,
        6,
        6
      ],
      "GAPDH": [
        2,
        2,
        4,
        6,
        6
      ]
    }
  }
}
```

**Response:**

```json
{
  "outliers": [
    {
      "gene": "MYC",
      "zScore": 3.0,
      "direction": "Over"
    }
  ]
}
```

`MYC` scores z = 3.0, which exceeds the default threshold of 2 and is positive -> `Over`; `GAPDH` sits on the cohort mean (z = 0) and is not reported (TestSpec MCP-ONCO-001 D131; tests/TestSpecs/ONCO-EXPR-001.md M5).

## Performance

- **Time Complexity:** O(sum of cohort sizes)
- **Space Complexity:** O(number of outliers)

## References

- cBioPortal z-score specification (z-Scores of mRNA expression relative to a reference population), https://docs.cbioportal.org/user-guide/faq/#z-score-calculations

## See Also

[expression_z_score](expression_z_score.md), [expression_signature_score](expression_signature_score.md)
