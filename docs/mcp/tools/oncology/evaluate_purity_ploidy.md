# evaluate_purity_ploidy

Score one caller-supplied (purity, ploidy) pair instead of searching.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `evaluate_purity_ploidy` |
| **Title** | Oncology — Evaluate Purity and Ploidy |
| **Method ID** | `OncologyAnalyzer.EvaluatePurityPloidy` |
| **Binding** | `OncologyTools.EvaluatePurityPloidy` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

ASCAT's `rho_manual` / `psi_manual` path: the grid search is skipped and the segments are scored at the supplied pair alone, which is how a solution taken from another tool, a publication or a previous run is checked against this segmentation. The result has the same shape as [fit_purity_ploidy](fit_purity_ploidy.md) — `psi` echoes the pair that was scored. TestSpec 5.5 sources the planted (2, 1) states scoring a goodness of fit of 100.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.EvaluatePurityPloidy`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.EvaluatePurityPloidy`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S092 / D092)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Segment summaries with a locus count >= 1, a finite logR and a BAF in [0, 1]; at least one segment. |
| `purity` | number | Yes | Tumour purity rho in (0, 1]. |
| `ploidy` | number | Yes | Tumour ploidy psi (> 0). |
| `sexModel` | object | No | Sex model (gender XX or XY with an optional X non-PAR interval); omit for ASCAT's female default. |
| `gamma` | number | No | ASCAT gamma (> 0; sequencing default 1). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `purity` | number | Fitted tumour purity rho. |
| `ploidy` | number | Probe-weighted mean total copy number of the fitted profile. |
| `goodnessOfFit` | number | ASCAT goodness of fit in percent. |
| `psi` | number | The psi the fit was scored at (ASCAT psi). |
| `isNonAberrant` | boolean | Whether ASCAT judged the sample non-aberrant. |
| `segments` | object[] | The fitted integer allele-specific segments, in input order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list, null entry or an empty segment list; an empty chromosome label; a locus count below 1; a logR that is not finite; a BAF outside [0, 1]. |
| 1001 | A purity outside (0, 1] or not finite; a ploidy or gamma that is zero, negative or not finite; a gender that is neither XX nor XY. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The planted (2, 1) solution (TestSpec 5.5: GoF 100, abridged)

**User Prompt:**
> Does purity 0.80 with ploidy 2.2 fit these segments?

**Expected Tool Call:**

```json
{
  "tool": "evaluate_purity_ploidy",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 100000,
        "locusCount": 100,
        "meanLogR": 0.3,
        "meanBaf": 0.67
      }
    ],
    "purity": 0.8,
    "ploidy": 2.2
  }
}
```

**Response:**

```json
{
  "goodnessOfFit": 100.0,
  "psi": 2.2,
  "segments": [
    {
      "chromosome": "chr1",
      "start": 1,
      "end": 100000,
      "majorCopyNumber": 2,
      "minorCopyNumber": 1
    }
  ]
}
```

Abridged: the sourced row pins the planted (2, 1) states at a goodness of fit of 100; a real response also carries `purity`, `ploidy` and `isNonAberrant`, and the logR / BAF above stand in for the unit's synthesised track. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(segments)
- **Space Complexity:** O(segments)

## References

- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [fit_purity_ploidy](fit_purity_ploidy.md), [evaluate_purity_ploidy_from_aspcf](evaluate_purity_ploidy_from_aspcf.md), [fit_subclonal_copy_number](fit_subclonal_copy_number.md)
