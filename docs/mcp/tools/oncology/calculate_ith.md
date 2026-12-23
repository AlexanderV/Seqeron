# calculate_ith

MATH score of the variant allele fractions that survive a cut-off, or null.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `calculate_ith` |
| **Title** | Oncology — Calculate ITH (MATH, filtered) |
| **Method ID** | `OncologyAnalyzer.CalculateITH` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CalculateIth` |
| **Backing unit** | ONCO-HETERO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The filtered form of the MATH score: variant allele fractions at or below `vafCutOff` are discarded first, and the score 100 x 1.4826 x MAD / median is computed over the rest.

When fewer than `minMutations` allele fractions survive the filter the score is **undefined** and `mathScore` is an explicit JSON `null`, which is maftools' `NA`. The field is always present, so the model sees the null rather than a missing key (Evidence INV-7).

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.CalculateIth`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.CalculateITH`)
- Algorithm doc: [Tumor_Heterogeneity_Analysis.md](../../../algorithms/Oncology/Tumor_Heterogeneity_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HETERO-001-Evidence.md](../../../Evidence/ONCO-HETERO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S021 / D021 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variantAlleleFractions` | array | Yes | Variant allele fractions of the sample, each in [0, 1]. |
| `vafCutOff` | number | Yes | Allele-fraction cut-off, in [0, 1]; maftools uses 0.075. |
| `minMutations` | integer | No | Retained mutations needed for a defined score (>= 1); library default 5. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mathScore` | number \| null | The MATH score, or null when fewer than minMutations survive the cut-off (maftools NA). |

## Errors

| Code | Message |
|------|---------|
| 1001 | An allele fraction is outside [0, 1], or the cut-off is. |
| 1001 | minMutations is below 1. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Five VAFs above the cut-off

**User Prompt:**
> What is the MATH score of VAFs 0.1, 0.2, 0.3, 0.4 and 0.5 at the maftools cut-off?

**Expected Tool Call:**

```json
{
  "tool": "calculate_ith",
  "arguments": {
    "variantAlleleFractions": [
      0.1,
      0.2,
      0.3,
      0.4,
      0.5
    ],
    "vafCutOff": 0.075
  }
}
```

**Response:**

```json
{
  "mathScore": 49.420000000000016
}
```

TestSpec D021 (ONCO-HETERO-001 M1): all five survive the 0.075 cut-off; MAD = 0.1 and median = 0.3 give 100 x 1.4826 x 0.1 / 0.3.

### Example 2: Too few survive the cut-off, so the score is null

**Expected Tool Call:**

```json
{
  "tool": "calculate_ith",
  "arguments": {
    "variantAlleleFractions": [
      0.05,
      0.1,
      0.2,
      0.3,
      0.4
    ],
    "vafCutOff": 0.075
  }
}
```

**Response:**

```json
{
  "mathScore": null
}
```

TestSpec D021 (ONCO-HETERO-001 M4): 0.05 is dropped, leaving four of the five required mutations, so the score is maftools' NA, reported as an explicit null (Evidence INV-7).

## Performance

- **Time Complexity:** O(n log n)
- **Space Complexity:** O(n)

## References

- Mroz, E. A. and Rocco, J. W. (2013). MATH, a novel measure of intratumor genetic heterogeneity, is high in poor-outcome classes of head and neck squamous cell carcinoma. *Oral Oncology* 49(3):211-215.
- Mayakonda, A. et al. (2018). Maftools: efficient and comprehensive analysis of somatic variants in cancer. *Genome Research* 28(11):1747-1756 (`math.score`).

## See Also

- [calculate_ith_maftools](calculate_ith_maftools.md)
- [analyze_heterogeneity](analyze_heterogeneity.md)
