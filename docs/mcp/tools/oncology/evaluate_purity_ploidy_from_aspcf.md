# evaluate_purity_ploidy_from_aspcf

Score one (purity, ploidy) pair on an ASPCF segmentation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `evaluate_purity_ploidy_from_aspcf` |
| **Title** | Oncology — Evaluate Purity and Ploidy (ASPCF) |
| **Method ID** | `OncologyAnalyzer.EvaluatePurityPloidyFromAspcf` |
| **Binding** | `OncologyTools.EvaluatePurityPloidyFromAspcf` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The `rho_manual` / `psi_manual` path of [fit_purity_ploidy_from_aspcf](fit_purity_ploidy_from_aspcf.md): the grid search is skipped and the segmentation's germline-heterozygous autosomal probes are scored at the supplied pair alone. TestSpec 5.5 sources the planted (0.80, 2.2) pair scoring a goodness of fit of 100 with the planted states.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.EvaluatePurityPloidyFromAspcf`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.EvaluatePurityPloidyFromAspcf`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S093 / D093)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segmentation` | object | Yes | An ASPCF segmentation as returned by the segmentation tools, fed back unchanged. |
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
| 1001 | A null segmentation or a vector that is not one entry per locus; an empty chromosome label; an infinite logR; a BAF outside [0, 1] that is not NaN |
| 1001 | A purity outside (0, 1] or not finite; a ploidy or gamma that is zero, negative or not finite; a gender that is neither XX nor XY. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The planted pair (TestSpec 5.5: GoF 100, abridged)

**User Prompt:**
> Check purity 0.80 and ploidy 2.2 against this segmentation.

**Expected Tool Call:**

```json
{
  "tool": "evaluate_purity_ploidy_from_aspcf",
  "arguments": {
    "segmentation": {
      "loci": [
        {
          "chromosome": "chr1",
          "position": 1000,
          "logR": 0.0,
          "baf": 0.5
        },
        {
          "chromosome": "chr1",
          "position": 2000,
          "logR": 0.0,
          "baf": 0.5
        },
        {
          "chromosome": "chr1",
          "position": 3000,
          "logR": 0.0,
          "baf": 0.5
        }
      ],
      "germlineHeterozygous": [true, true, true],
      "segmentedLogR": [0.0, 0.0, 0.0],
      "segmentedBaf": [0.5, 0.5, 0.5],
      "segments": [
        {
          "chromosome": "chr1",
          "start": 1000,
          "end": 3000,
          "locusCount": 3,
          "heterozygousLocusCount": 3,
          "meanLogR": 0.0,
          "meanBaf": 0.5
        }
      ]
    },
    "purity": 0.8,
    "ploidy": 2.2
  }
}
```

**Response:**

```json
{
  "goodnessOfFit": 100.0,
  "psi": 2.2
}
```

Abridged: the sourced row pins the planted (0.80, 2.2) pair at a goodness of fit of 100 with the planted states; a real response also carries `purity`, `ploidy`, `isNonAberrant` and the integer `segments`. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(probes)
- **Space Complexity:** O(probes)

## References

- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [fit_purity_ploidy_from_aspcf](fit_purity_ploidy_from_aspcf.md), [evaluate_purity_ploidy](evaluate_purity_ploidy.md), [segment_allele_specific_aspcf](segment_allele_specific_aspcf.md)
