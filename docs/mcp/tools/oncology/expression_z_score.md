# expression_z_score

Expression z-score of one gene against a reference cohort.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `expression_z_score` |
| **Tool Title** | Oncology — Expression Z-Score |
| **Method ID** | `OncologyAnalyzer.CalculateExpressionZScore` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ExpressionZScore` |
| **Backing Unit** | ONCO-EXPR-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

`z = (value - mean(cohort)) / sd(cohort)`, where `sd` is the **sample** standard deviation (divisor `n - 1`), as in the cBioPortal z-score specification. The cohort must hold at least two observations, since a sample standard deviation needs two.

A cohort with no variance (every value identical) has no scale: the z-score is undefined and is reported as JSON `null` rather than as infinity, because JSON has no NaN or Infinity (INV-7).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.CalculateExpressionZScore`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.ExpressionZScore`)
- Algorithm doc: [Tumor_Gene_Expression_Outlier.md](../../../algorithms/Oncology/Tumor_Gene_Expression_Outlier.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-EXPR-001-Evidence.md](../../../Evidence/ONCO-EXPR-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-EXPR-001.md](../../../../tests/TestSpecs/ONCO-EXPR-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `value` | number | Yes | — | The sample's expression value for the gene (finite). |
| `referenceCohort` | number[] | Yes | — | The reference cohort's expression values for the same gene; at least two, since a sample standard deviation needs two observations. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `zScore` | number \| null | (value - cohort mean) / cohort sample standard deviation; null when the cohort has no variance. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `referenceCohort` is null, holds fewer than two values, or a value is not finite. |
| 1001 | `value` is not finite. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Over-expressed gene, z = 3

**User Prompt:**
> Z-score of an expression value of 10 against the cohort 2, 2, 4, 6, 6?

**Expected Tool Call:**

```json
{
  "tool": "expression_z_score",
  "arguments": {
    "value": 10,
    "referenceCohort": [
      2,
      2,
      4,
      6,
      6
    ]
  }
}
```

**Response:**

```json
{
  "zScore": 3.0
}
```

Mean 4, sample standard deviation 2 -> `(10 - 4) / 2 = 3` (TestSpec MCP-ONCO-001 D097; ONCO-EXPR-001 M1-M4).

### Example 2: Under-expressed gene, z = -2.5

**User Prompt:**
> And for a value of -1 against the same cohort?

**Expected Tool Call:**

```json
{
  "tool": "expression_z_score",
  "arguments": {
    "value": -1,
    "referenceCohort": [
      2,
      2,
      4,
      6,
      6
    ]
  }
}
```

**Response:**

```json
{
  "zScore": -2.5
}
```

`(-1 - 4) / 2 = -2.5`; the same Evidence row also pins `value = 4 -> 0.0` (ONCO-EXPR-001 M1-M4).

## Performance

- **Time Complexity:** O(n) over the cohort
- **Space Complexity:** O(1)

## References

- cBioPortal z-score specification (z-Scores of mRNA expression relative to a reference population), https://docs.cbioportal.org/user-guide/faq/#z-score-calculations

## See Also

[identify_expression_outliers](identify_expression_outliers.md), [expression_signature_score](expression_signature_score.md)
