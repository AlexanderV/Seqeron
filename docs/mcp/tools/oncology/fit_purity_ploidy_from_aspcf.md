# fit_purity_ploidy_from_aspcf

ASCAT grid search directly on an ASPCF segmentation's heterozygous probes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `fit_purity_ploidy_from_aspcf` |
| **Title** | Oncology — Fit Purity and Ploidy (ASPCF) |
| **Method ID** | `OncologyAnalyzer.FitPurityPloidyFromAspcf` |
| **Binding** | `OncologyTools.FitPurityPloidyFromAspcf` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The probe-level grid search ASCAT actually runs: instead of segment summaries the objective runs over the germline-heterozygous autosomal probes of an ASPCF segmentation that carry a segmented BAF, which weights each segment by its informative probes rather than by its length. The segmentation is fed back unchanged from the segmentation tools. TestSpec 5.5 sources purity 0.80, ploidy 2.2 over 5 segments at a goodness of fit of 100.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.FitPurityPloidyFromAspcf`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.FitPurityPloidyFromAspcf`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S105 / D105)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segmentation` | object | Yes | An ASPCF segmentation as returned by the segmentation tools, fed back unchanged. |
| `sexModel` | object | No | Sex model (gender XX or XY with an optional X non-PAR interval); omit for ASCAT's female default. |
| `purityMin` | number | No | Lower bound of the purity grid (library default 0.1). |
| `purityMax` | number | No | Upper bound of the purity grid (library default 1.05). |
| `purityStep` | number | No | Step of the purity grid (> 0; library default 0.01). |
| `ploidyMin` | number | No | Lower bound of the ploidy grid (library default 1.5). |
| `ploidyMax` | number | No | Upper bound of the ploidy grid (library default 5.5). |
| `ploidyStep` | number | No | Step of the ploidy grid (> 0; library default 0.05). |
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
| 1001 | A null segmentation or a vector that is not one entry per locus; an empty chromosome label; an infinite logR; a BAF outside [0, 1] that is not NaN; a segment whose locus count is below 1 |
| 1001 | A grid bound that is not finite, a maximum below its minimum or a step that is zero, negative or not finite; a gamma that is zero, negative or not finite. |
| 1001 | A gender that is neither XX nor XY. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A segmentation fed back from ASPCF (TestSpec 5.5, abridged)

**User Prompt:**
> Fit purity and ploidy to the segmentation you just produced.

**Expected Tool Call:**

```json
{
  "tool": "fit_purity_ploidy_from_aspcf",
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
    }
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

Abridged: the sourced row pins purity 0.80, ploidy 2.2 and goodness of fit 100 over the unit's 5-segment ASPCF segmentation; the flat three-locus segmentation above only shows the shape the tool takes back. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(|purity grid| x |ploidy grid| x probes)
- **Space Complexity:** O(probes)

## References

- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [segment_allele_specific_aspcf](segment_allele_specific_aspcf.md), [evaluate_purity_ploidy_from_aspcf](evaluate_purity_ploidy_from_aspcf.md), [fit_purity_ploidy](fit_purity_ploidy.md)
