# fit_subclonal_copy_number_bootstrap

The Battenberg sub-clone table with six alternative solutions and bootstrap.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `fit_subclonal_copy_number_bootstrap` |
| **Title** | Oncology — Fit Sub-clonal Copy Number (Bootstrap) |
| **Method ID** | `OncologyAnalyzer.FitSubclonalCopyNumberWithBootstrap` |
| **Binding** | `OncologyTools.FitSubclonalCopyNumberBootstrap` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The full Battenberg sub-clone table. Beside the chosen fit it reports the six alternative solutions A-F that Battenberg always writes out, each with its two states, their cell fractions, the analytic and bootstrap standard deviations of the fraction and the 2.5th / 97.5th percentiles of the bootstrapped first fraction. A solution the data cannot reach is `NA` in R and reaches the model as an explicit JSON `null` (Evidence INV-7). The `seed` is required because the bootstrap resamples the segment's SNPs, so without it two identical calls would differ (Evidence D-5 / ASM-7). TestSpec 5.5 sources p = 2.1020858614373501e-05 with a bootstrap standard deviation of 0.0058290159705588597.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.FitSubclonalCopyNumberBootstrap`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.FitSubclonalCopyNumberWithBootstrap`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S108 / D108)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Segments with their phased SNP BAFs; each needs at least one BAF in [0, 1], because the bootstrap resamples them. |
| `purity` | number | Yes | Tumour purity rho in (0, 1]. |
| `ploidy` | number | Yes | Tumour ploidy psi_t (> 0). |
| `seed` | integer | Yes | R set.seed value of the bootstrap; required, so that two identical calls give identical results. |
| `gamma` | number | No | ASCAT gamma (> 0; sequencing default 1). |
| `significanceLevel` | number | No | Battenberg siglevel, the t-test cut-off (default 0.05). |
| `maxBafDistance` | number | No | Battenberg maxdist, the BAF distance within which a segment is clonal (default 0.01). |
| `permutations` | integer | No | Battenberg noperms, the number of bootstrap resamples (>= 1; default 1000). |

## Output Schema

The tool returns a JSON **array**: one sub-clone call per segment, in input order. Each element carries these fields.

| Field | Type | Description |
|-------|------|-------------|
| `fit` | object | The sub-clonal fit of the segment. |
| `pValue` | number | The per-SNP t-test p-value (Battenberg pval). |
| `baf` | number | The segment's BAFseg (Battenberg BAF). |
| `totalCopyNumber` | number | The segment's total copy number (Battenberg ntot). |
| `solutions` | object[] | The six alternative solutions A-F, in Battenberg order. |
| `isMasked` | boolean | Whether mask_high_copy_number_segments masked this segment. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list, null entry or a segment with no SNP BAF; an empty chromosome label; a locus count below 1; a logR that is not finite; a BAF outside [0, 1]. |
| 1001 | A purity outside (0, 1] or not finite; a ploidy or gamma that is zero, negative or not finite. |
| 1001 | A significance level or maximum BAF distance that is not finite; a permutation count below 1. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: One bootstrapped segment (TestSpec 5.5, abridged)

**User Prompt:**
> Bootstrap the sub-clonal fit of this segment with seed 42.

**Expected Tool Call:**

```json
{
  "tool": "fit_subclonal_copy_number_bootstrap",
  "arguments": {
    "segments": [
      {
        "segment": {
          "chromosome": "chr1",
          "start": 1,
          "end": 100000,
          "locusCount": 3,
          "meanLogR": 0.1,
          "meanBaf": 0.56
        },
        "phasedSnpBafs": [0.55, 0.56, 0.57]
      }
    ],
    "purity": 0.8,
    "ploidy": 2.2,
    "seed": 42,
    "permutations": 1000
  }
}
```

**Response:**

```json
[
  {
    "pValue": 2.10208586143735e-05,
    "solutions": [
      {
        "majorCopyNumber1": 2,
        "minorCopyNumber1": 0,
        "fraction1": 0.156050245445912,
        "majorCopyNumber2": 2,
        "minorCopyNumber2": 1,
        "fraction2": 0.843949754554088,
        "fractionBootstrapSd": 0.00582901597055886
      }
    ],
    "isMasked": false
  }
]
```

Abridged: the p-value and the bootstrap standard deviation are the sourced s1 values of TestSpec 5.5, and one of the six solutions is shown without its analytic standard deviation and percentile interval; a real response carries all six solutions beside `fit`, `baf` and `totalCopyNumber`. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(permutations x SNPs) per segment
- **Space Complexity:** O(SNPs)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.

## See Also

- [fit_subclonal_copy_number_snp_test](fit_subclonal_copy_number_snp_test.md), [merge_battenberg_segments](merge_battenberg_segments.md), [call_battenberg_subclones](call_battenberg_subclones.md)
