# analyze_heterogeneity

MATH score, Shannon diversity, clone richness and subclonal fraction of one sample.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `analyze_heterogeneity` |
| **Title** | Oncology — Analyze Heterogeneity |
| **Method ID** | `OncologyAnalyzer.AnalyzeHeterogeneity` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AnalyzeHeterogeneity` |
| **Backing unit** | ONCO-HETERO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Runs the three heterogeneity views of one sample in a single call: the MATH score over the variant allele fractions, the Shannon diversity and richness over a fresh clustering of the cancer cell fractions, and the subclonal fraction, the share of CCFs at or below the clonal threshold 0.95.

The VAF list and the CCF list are separate inputs and need not be the same length: the MATH score is a property of the allele-fraction distribution while the diversity statistics are properties of the CCF clustering.

`clusterCount` must be between 1 and the number of CCF values.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.AnalyzeHeterogeneity`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.AnalyzeHeterogeneity`)
- Algorithm doc: [Tumor_Heterogeneity_Analysis.md](../../../algorithms/Oncology/Tumor_Heterogeneity_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HETERO-001-Evidence.md](../../../Evidence/ONCO-HETERO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S004 / D004 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variantAlleleFractions` | array | Yes | Variant allele fractions of the sample, each in [0, 1]. |
| `ccfValues` | array | Yes | Cancer cell fractions of the sample, each a finite non-negative value. |
| `clusterCount` | integer | Yes | Number of CCF clusters to fit (>= 1, <= the number of CCF values). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mathScore` | number | MATH score of the variant allele fractions. |
| `shannonDiversity` | number | Shannon diversity of the fitted CCF clusters. |
| `subcloneCount` | integer | Distinct clusters the CCFs were assigned to. |
| `subclonalFraction` | number | Share of the CCFs at or below the clonal threshold 0.95. |

## Errors

| Code | Message |
|------|---------|
| 1001 | An allele fraction is outside [0, 1], or a CCF is not finite or negative. |
| 1001 | The cluster count is below 1 or above the number of CCF values. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A sample with a clonal and a subclonal CCF cluster

**User Prompt:**
> Profile the heterogeneity of this sample: VAFs 0.1-0.5 and CCFs 0.20, 0.22, 0.90, 0.92, 0.95 in two clusters.

**Expected Tool Call:**

```json
{
  "tool": "analyze_heterogeneity",
  "arguments": {
    "variantAlleleFractions": [
      0.1,
      0.2,
      0.3,
      0.4,
      0.5
    ],
    "ccfValues": [
      0.2,
      0.22,
      0.9,
      0.92,
      0.95
    ],
    "clusterCount": 2
  }
}
```

**Response:**

```json
{
  "mathScore": 49.420000000000016,
  "shannonDiversity": 0.6730116670092565,
  "subcloneCount": 2,
  "subclonalFraction": 1.0
}
```

TestSpec D004 (ONCO-HETERO-001 M9): the MATH score is that of the VAF distribution, and every CCF is at or below 0.95, so the subclonal fraction is 1.

### Example 2: A dominant clone with one small subclone

**Expected Tool Call:**

```json
{
  "tool": "analyze_heterogeneity",
  "arguments": {
    "variantAlleleFractions": [
      0.1,
      0.11,
      0.12,
      0.45
    ],
    "ccfValues": [
      0.2,
      0.21,
      0.22,
      0.9
    ],
    "clusterCount": 2
  }
}
```

**Response:**

```json
{
  "mathScore": 12.892173913043473,
  "shannonDiversity": 0.5623351446188083,
  "subcloneCount": 2,
  "subclonalFraction": 1.0
}
```

TestSpec D004 (ONCO-HETERO-001 M10): the diversity 0.562 is the Shannon index of a 3:1 split of the mutations over the two clusters.

## Performance

- **Time Complexity:** O(n log n + n x k x iterations)
- **Space Complexity:** O(n + k)

## References

- Mroz, E. A. and Rocco, J. W. (2013). MATH, a novel measure of intratumor genetic heterogeneity, is high in poor-outcome classes of head and neck squamous cell carcinoma. *Oral Oncology* 49(3):211-215.
- Martinez, P. et al. (2017). Dissecting the evolutionary landscape of intratumour heterogeneity. *Annals of Oncology* 28(2):288-294.
- Landau, D. A. et al. (2013). Evolution and impact of subclonal mutations in chronic lymphocytic leukemia. *Cell* 152(4):714-726.
- Mayakonda, A. et al. (2018). Maftools: efficient and comprehensive analysis of somatic variants in cancer. *Genome Research* 28(11):1747-1756 (`math.score`).

## See Also

- [calculate_ith_maftools](calculate_ith_maftools.md)
- [clone_shannon_diversity](clone_shannon_diversity.md)
- [infer_subclones](infer_subclones.md)
