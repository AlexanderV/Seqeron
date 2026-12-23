# test_breakpoint_clustering

Criterion A of the chromothripsis criteria: breakpoint clustering against the exponential null.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `test_breakpoint_clustering` |
| **Tool Title** | Oncology — Test Breakpoint Clustering |
| **Method ID** | `OncologyAnalyzer.TestBreakpointClustering` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.TestBreakpointClustering` |
| **Backing Unit** | ONCO-SV-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Under the null of uniformly random breakpoints the inter-breakpoint distances are exponentially distributed, whose coefficient of variation (population standard deviation over mean) is exactly **1**. The gaps are tested against that null with a Kolmogorov-Smirnov goodness-of-fit test at the same mean.

A **clustered** call needs both halves: a rejected null (`p < 0.05`) **and** over-dispersed gaps (`cv > 1`, many short distances and a few long ones). A rejected null with `cv <= 1` is regular spacing, not clustering, and is not called.

At least three breakpoints are required, because a coefficient of variation needs two gaps. Coincident breakpoints (mean gap 0) are degenerate and reported as not assessable. A worked over-dispersed case from the unit's Evidence: gaps of 1, 1, 1 and 997 bp have mean 250 and coefficient of variation `sqrt(186003) / 250 = 1.7251226043386019`.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.TestBreakpointClustering`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.TestBreakpointClustering`)
- Algorithm doc: [Complex_Rearrangement_Classification.md](../../../algorithms/Oncology/Complex_Rearrangement_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SV-001-Evidence.md](../../../Evidence/ONCO-SV-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SV-001.md](../../../../tests/TestSpecs/ONCO-SV-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `breakpointPositions` | integer[] | Yes | — | Breakpoint positions in base pairs (>= 0); at least three, because two gaps are needed for a coefficient of variation. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `breakpointCount` | integer | The number of breakpoints given. |
| `meanGap` | number | Mean distance between adjacent breakpoints, in base pairs. |
| `coefficientOfVariation` | number | Population standard deviation of the gaps over their mean; the exponential null is 1. |
| `isClustered` | boolean | Whether the null is rejected (p < 0.05) AND the gaps are over-dispersed (cv > 1). |
| `pValue` | number \| null | Kolmogorov-Smirnov p value against the exponential null; null when the test gives none. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `breakpointPositions` is null. |
| 1001 | `At least three breakpoints are required: a coefficient of variation needs two gaps.` |
| 1001 | `A genomic position is non-negative (got <p>).` |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Regular spacing is not clustering

**User Prompt:**
> Are these four evenly spaced breakpoints clustered?

**Expected Tool Call:**

```json
{
  "tool": "test_breakpoint_clustering",
  "arguments": {
    "breakpointPositions": [
      0,
      1000,
      2000,
      3000
    ]
  }
}
```

**Response:**

```json
{
  "breakpointCount": 4,
  "meanGap": 1000.0,
  "coefficientOfVariation": 0.0,
  "isClustered": false
}
```

**Abridged**: `pValue`, the Kolmogorov-Smirnov p value of the gaps, is not shown because this page pins no value for it. Identical gaps have no variance, so the coefficient of variation is 0; since a clustered call needs `cv > 1`, the locus is not called however the goodness-of-fit test turns out (Korbel & Campbell 2013, criterion A; MCP-ONCO-001 TestSpec D183, whose over-dispersed companion case gives `cv = sqrt(186003) / 250 = 1.7251226043386019`).

## Performance

- **Time Complexity:** O(n log n) - the positions are sorted internally
- **Space Complexity:** O(n)

## References

- Korbel, J. O. and Campbell, P. J. (2013). Criteria for inference of chromothripsis in cancer genomes. *Cell* 152(6):1226-1236.
- Cortes-Ciriano, I. et al. (2020). Comprehensive analysis of chromothripsis in 2,658 human cancers using whole-genome sequencing. *Nature Genetics* 52(3):331-341.

## See Also

[classify_complex_rearrangement](classify_complex_rearrangement.md), [count_copy_number_state_oscillations](count_copy_number_state_oscillations.md)
