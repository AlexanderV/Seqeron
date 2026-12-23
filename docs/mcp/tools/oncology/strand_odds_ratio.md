# strand_odds_ratio

GATK StrandOddsRatio (SOR): the symmetric, depth-tolerant strand odds ratio.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `strand_odds_ratio` |
| **Title** | Oncology — Strand Odds Ratio |
| **Method ID** | `OncologyAnalyzer.CalculateStrandOddsRatio` |
| **Binding** | `OncologyTools.StrandOddsRatio` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

With a pseudocount of 1 in every cell, `SOR = ln(R + 1/R) + ln(refRatio) - ln(altRatio)`, where `R = (refFwd * altRev) / (refRev * altFwd)` and `refRatio` / `altRatio` are the smaller over the larger strand count of each allele (GATK `StrandOddsRatio.calculateSOR`). Unlike FS, SOR does not grow with coverage, so it is the companion filter at high depth; the GATK SNP hard-filter threshold is 3. A value that is not finite reaches the model as `null` (Evidence INV-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.StrandOddsRatio`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.CalculateStrandOddsRatio`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S180 / D180)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `refForward` | integer | Yes | Reference-supporting reads on the forward strand (>= 0). |
| `refReverse` | integer | Yes | Reference-supporting reads on the reverse strand (>= 0). |
| `altForward` | integer | Yes | Alternate-supporting reads on the forward strand (>= 0). |
| `altReverse` | integer | Yes | Alternate-supporting reads on the reverse strand (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | number \| null | GATK symmetric odds-ratio SOR; null when not finite. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | A negative read count. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Perfectly balanced table

**Expected Tool Call:**

```json
{
  "tool": "strand_odds_ratio",
  "arguments": {
    "refForward": 20,
    "refReverse": 20,
    "altForward": 10,
    "altReverse": 10
  }
}
```

**Response:**

```json
{
  "score": 0.6931471805599453
}
```

R = 1, so the symmetric ratio is 2 and both allele ratios are 1: SOR = ln 2 = 0.693, far below the GATK threshold of 3.

### Example 2: Alternate allele on one strand only

**User Prompt:**
> Does an alternate allele seen only on the forward strand fail the SOR filter?

**Expected Tool Call:**

```json
{
  "tool": "strand_odds_ratio",
  "arguments": {
    "refForward": 20,
    "refReverse": 20,
    "altForward": 20,
    "altReverse": 0
  }
}
```

**Response:**

```json
{
  "score": 6.091309882077699
}
```

With the pseudocounts the alternate ratio is 1/21, which lifts SOR above the GATK SNP hard-filter threshold of 3.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Broad Institute GATK, `StrandOddsRatio.calculateSOR`.

## See Also

- [strand_bias](strand_bias.md), [classify_artifact](classify_artifact.md), [filter_artifacts](filter_artifacts.md)
