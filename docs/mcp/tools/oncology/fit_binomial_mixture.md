# fit_binomial_mixture

BMix binomial mixture of read counts, selected by ICL.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `fit_binomial_mixture` |
| **Title** | Oncology — Fit Binomial Mixture |
| **Method ID** | `OncologyAnalyzer.FitBinomialMixture` |
| **Binding** | `OncologyTools.FitBinomialMixture` |
| **Backing unit** | ONCO-PURITY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

BMix's clustering of (alternate reads, depth) pairs: for every requested component count K an expectation-maximisation fit is started from k-means centres and the grid is selected by the integrated complete likelihood, which penalises a mixture whose components overlap. A K that R's `kmeans` cannot start — too few distinct points for its centres — is dropped, and its grid entry reaches the model as an explicit JSON `null` rather than being silently left out, so the grid stays aligned with the requested component counts. The `seed` is required because those starts are random (Evidence D-5 / ASM-7). TestSpec 5.5 sources the grid null pattern {f, f, f, f, t, t, t, t} with the best K = 2.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.FitBinomialMixture`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.FitBinomialMixture`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S103 / D103)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `alternateReads` | integer[] | Yes | Alternate read count per mutation (>= 0 and <= its depth). |
| `depths` | integer[] | Yes | Sequencing depth per mutation (> 0), one per alternate count. |
| `seed` | integer | Yes | R set.seed value of the k-means starts; required, so that two identical calls give identical results. |
| `components` | integer[] | No | Component counts to try (BMix K.Binomials, each >= 1); omit for the library's default grid. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `best` | object | The ICL-selected fit. |
| `grid` | object[] | One entry per requested component count, in that order; null where R's kmeans could not start that K. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null alternate-read or depth array; a depth below 1, a negative alternate count or an alternate count above its depth; arrays of different lengths; a requested component count below 1. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Two clusters of read counts (TestSpec 5.5: best K = 2, abridged)

**User Prompt:**
> Cluster these mutations into binomial components with seed 42.

**Expected Tool Call:**

```json
{
  "tool": "fit_binomial_mixture",
  "arguments": {
    "alternateReads": [10, 11, 12, 48, 50, 52],
    "depths": [100, 100, 100, 100, 100, 100],
    "seed": 42,
    "components": [1, 2]
  }
}
```

**Response:**

```json
{
  "best": {
    "components": 2
  }
}
```

Abridged: the sourced row of TestSpec 5.5 pins the best K at 2 with the grid null pattern {f, f, f, f, t, t, t, t} over the library's default component grid; a real response also carries the component means, mixing proportions, negative log-likelihood, BIC and ICL of the selected fit and one entry per requested K in `grid`. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(|grid| x iterations x mutations)
- **Space Complexity:** O(mutations)

## References

- caravagnalab/BMix `R/bmixfit.R`: binomial mixtures selected by the integrated complete likelihood, as used by CNAqc 1.1.5.
- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing. *Genome Biology* 25(1):38 (CNAqc).

## See Also

- [analyze_purity_peaks](analyze_purity_peaks.md), [estimate_purity](estimate_purity.md), [fit_subclonal_copy_number](fit_subclonal_copy_number.md)
