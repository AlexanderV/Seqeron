# calculate_ith_maftools

Unfiltered maftools MATH score of a distribution.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `calculate_ith_maftools` |
| **Title** | Oncology — Calculate ITH (MATH) |
| **Method ID** | `OncologyAnalyzer.CalculateITHMaftools` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CalculateIthMaftools` |
| **Backing unit** | ONCO-HETERO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The plain MATH score: the median absolute deviation of the distribution, scaled by the normal consistency constant 1.4826 and divided by the median, as a percentage. No cut-off is applied and no minimum count is required, so the score is always defined for a non-empty input.

A distribution with no spread scores 0.

At least one value is required; the score is undefined without one.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.CalculateIthMaftools`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.CalculateITHMaftools`)
- Algorithm doc: [Tumor_Heterogeneity_Analysis.md](../../../algorithms/Oncology/Tumor_Heterogeneity_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HETERO-001-Evidence.md](../../../Evidence/ONCO-HETERO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S022 / D022 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `ccfDistribution` | array | Yes | The distribution to score (variant allele fractions or cancer cell fractions), each in [0, 1]; at least one value, the score is undefined without one. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mathScore` | number | 100 x 1.4826 x MAD / median of the distribution. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The distribution is empty. |
| 1001 | A value is outside [0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Five evenly spaced allele fractions

**User Prompt:**
> MATH score of 0.1, 0.2, 0.3, 0.4, 0.5?

**Expected Tool Call:**

```json
{
  "tool": "calculate_ith_maftools",
  "arguments": {
    "ccfDistribution": [
      0.1,
      0.2,
      0.3,
      0.4,
      0.5
    ]
  }
}
```

**Response:**

```json
{
  "mathScore": 49.420000000000016
}
```

TestSpec D022 (ONCO-HETERO-001 M1): MAD = 0.1, median = 0.3.

### Example 2: A distribution with no spread scores 0

**Expected Tool Call:**

```json
{
  "tool": "calculate_ith_maftools",
  "arguments": {
    "ccfDistribution": [
      0.3,
      0.3,
      0.3
    ]
  }
}
```

**Response:**

```json
{
  "mathScore": 0.0
}
```

TestSpec D022 (ONCO-HETERO-001 B1): the MAD of identical values is 0, so the sample is maximally homogeneous.

## Performance

- **Time Complexity:** O(n log n)
- **Space Complexity:** O(n)

## References

- Mroz, E. A. and Rocco, J. W. (2013). MATH, a novel measure of intratumor genetic heterogeneity, is high in poor-outcome classes of head and neck squamous cell carcinoma. *Oral Oncology* 49(3):211-215.
- Mayakonda, A. et al. (2018). Maftools: efficient and comprehensive analysis of somatic variants in cancer. *Genome Research* 28(11):1747-1756 (`math.score`).

## See Also

- [calculate_ith](calculate_ith.md)
- [analyze_heterogeneity](analyze_heterogeneity.md)
