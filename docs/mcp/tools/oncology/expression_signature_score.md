# expression_signature_score

Combined z-score of an expression signature: sum of member z-scores over the square root of their number.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `expression_signature_score` |
| **Tool Title** | Oncology — Expression Signature Score |
| **Method ID** | `OncologyAnalyzer.CalculateSignatureScore` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ExpressionSignatureScore` |
| **Backing Unit** | ONCO-EXPR-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

`score = sum(z_i) / sqrt(k)` over the `k` member genes - the combined z-score of Lee et al. 2008, also the cBioPortal gene-set score. Dividing by `sqrt(k)` rather than by `k` keeps the null variance at 1 for independent members, so a coherent signature scores higher the larger it is, while an incoherent one averages out.

At least one member z-score is required and every value must be finite; a non-finite result is reported as JSON `null` (INV-7).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.CalculateSignatureScore`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.ExpressionSignatureScore`)
- Algorithm doc: [Tumor_Gene_Expression_Outlier.md](../../../algorithms/Oncology/Tumor_Gene_Expression_Outlier.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-EXPR-001-Evidence.md](../../../Evidence/ONCO-EXPR-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-EXPR-001.md](../../../../tests/TestSpecs/ONCO-EXPR-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `memberZScores` | number[] | Yes | — | Z-scores of the signature's member genes; at least one, each finite. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | number \| null | The combined z-score (sum of member z-scores divided by the square root of their count); null when not finite. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `memberZScores` is null, empty, or a value is not finite. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Four members each at z = 1

**User Prompt:**
> Combined signature score for four genes each one standard deviation above the cohort?

**Expected Tool Call:**

```json
{
  "tool": "expression_signature_score",
  "arguments": {
    "memberZScores": [
      1.0,
      1.0,
      1.0,
      1.0
    ]
  }
}
```

**Response:**

```json
{
  "score": 2.0
}
```

`(1 + 1 + 1 + 1) / sqrt(4) = 4 / 2 = 2.0`, the value pinned for this tool in TestSpec MCP-ONCO-001 (sourced from Lee et al. 2008).

## Performance

- **Time Complexity:** O(k) over the members
- **Space Complexity:** O(1)

## References

- Lee, E. et al. (2008). Inferring pathway activity toward precise disease classification. *Genome Research* 18(7):1183-1189 (combined gene-set z-score).
- cBioPortal z-score specification (z-Scores of mRNA expression relative to a reference population), https://docs.cbioportal.org/user-guide/faq/#z-score-calculations

## See Also

[expression_z_score](expression_z_score.md), [identify_expression_outliers](identify_expression_outliers.md)
