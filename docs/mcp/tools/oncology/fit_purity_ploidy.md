# fit_purity_ploidy

ASCAT grid search for tumour purity and ploidy over segment summaries.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `fit_purity_ploidy` |
| **Title** | Oncology — Fit Purity and Ploidy |
| **Method ID** | `OncologyAnalyzer.FitPurityPloidy` |
| **Binding** | `OncologyTools.FitPurityPloidy` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

`ascat.runAscat`'s grid search: for every (rho, psi) of the purity x ploidy grid the segmented logR and BAF imply real-valued allele copy numbers, the solution is scored by how far those sit from whole numbers, and the best-scoring pair is returned with its goodness of fit in percent and the rounded integer segments. The grid bounds and steps are ASCAT's; `gamma` is the fraction of the logR shift a copy-number change produces (1 for sequencing data, about 0.55 for SNP arrays). TestSpec D104 pins segments synthesised at rho 0.80 / psi 2.2 to a fitted purity of 0.80 and ploidy of 2.2.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.FitPurityPloidy`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.FitPurityPloidy`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S104 / D104)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Segment summaries with a locus count >= 1, a finite logR and a BAF in [0, 1]; at least one segment. |
| `sexModel` | object | No | Sex model (gender XX or XY with an optional X non-PAR interval); omit for ASCAT's female default. |
| `purityMin` | number | No | Lower bound of the purity grid (library default 0.1). |
| `purityMax` | number | No | Upper bound of the purity grid (library default 1.05). |
| `purityStep` | number | No | Step of the purity grid (> 0; library default 0.01). |
| `ploidyMin` | number | No | Lower bound of the ploidy grid (library default 1.5). |
| `ploidyMax` | number | No | Upper bound of the ploidy grid (library default 5.5). |
| `ploidyStep` | number | No | Step of the ploidy grid (> 0; library default 0.05). |
| `gamma` | number | No | ASCAT gamma, the fraction of the logR shift a copy-number change produces (> 0; sequencing default 1). |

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
| 1001 | A grid bound that is not finite, a maximum below its minimum or a step that is zero, negative or not finite; a gamma that is zero, negative or not finite. |
| 1001 | A gender that is neither XX nor XY, or an X non-PAR interval that is given only in part. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Segments synthesised at rho 0.80 / psi 2.2 (TestSpec D104, abridged)

**User Prompt:**
> Fit purity and ploidy to these segments.

**Expected Tool Call:**

```json
{
  "tool": "fit_purity_ploidy",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 100000,
        "locusCount": 100,
        "meanLogR": 0.0,
        "meanBaf": 0.5
      },
      {
        "chromosome": "chr2",
        "start": 1,
        "end": 100000,
        "locusCount": 100,
        "meanLogR": 0.3,
        "meanBaf": 0.67
      }
    ],
    "gamma": 1.0
  }
}
```

**Response:**

```json
{
  "purity": 0.8,
  "ploidy": 2.2,
  "goodnessOfFit": 100.0
}
```

Abridged: only the fields TestSpec D104 pins (purity 0.80, ploidy 2.2 at goodness of fit 100) are shown; a real response also carries `psi`, `isNonAberrant` and the integer `segments`, and the logR / BAF values above stand in for the unit's synthesised track. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(|purity grid| x |ploidy grid| x segments)
- **Space Complexity:** O(segments)

## References

- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [evaluate_purity_ploidy](evaluate_purity_ploidy.md), [fit_purity_ploidy_from_aspcf](fit_purity_ploidy_from_aspcf.md), [segment_allele_specific](segment_allele_specific.md), [estimate_tumor_ploidy](estimate_tumor_ploidy.md)
