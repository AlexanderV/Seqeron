# fit_subclonal_copy_number_snp_test

The clonality call with Battenberg's per-SNP t-test against the clonal BAF.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `fit_subclonal_copy_number_snp_test` |
| **Title** | Oncology — Fit Sub-clonal Copy Number (SNP Test) |
| **Method ID** | `OncologyAnalyzer.FitSubclonalCopyNumberWithSnpTest` |
| **Binding** | `OncologyTools.FitSubclonalCopyNumberSnpTest` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The decision Battenberg actually ships: the segment's own phased SNP BAFs are t-tested against the BAF the nearest clonal state would produce. A p-value at or below `siglevel` makes the segment sub-clonal, a larger one keeps it clonal — either way the test can overrule the plain `maxdist` distance rule, so a segment just outside the corner stays clonal when its SNPs do not reject it, and one just inside becomes sub-clonal when they do. The p-value comes back beside the fit. TestSpec 5.5 sources p = 2.10208586143735e-05 with the states (2,0) at 0.156050245445912 and (2,1) at 0.843949754554088.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.FitSubclonalCopyNumberSnpTest`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.FitSubclonalCopyNumberWithSnpTest`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S109 / D109)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Segments with their phased SNP BAFs; each needs at least one BAF in [0, 1]. |
| `purity` | number | Yes | Tumour purity rho in (0, 1]. |
| `ploidy` | number | Yes | Tumour ploidy psi_t (> 0). |
| `gamma` | number | No | ASCAT gamma (> 0; sequencing default 1). |
| `significanceLevel` | number | No | Battenberg siglevel, the t-test cut-off (default 0.05). |
| `maxBafDistance` | number | No | Battenberg maxdist, the BAF distance within which a segment is clonal (default 0.01). |

## Output Schema

The tool returns a JSON **array**: one tested fit per segment, in input order. Each element carries these fields.

| Field | Type | Description |
|-------|------|-------------|
| `fit` | object | The sub-clonal fit of the segment. |
| `pValue` | number | The per-SNP t-test p-value against the nearest clonal BAF (Battenberg pval). |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list, null entry or a segment with no SNP BAF; an empty chromosome label; a locus count below 1; a logR that is not finite; a BAF outside [0, 1]. |
| 1001 | A purity outside (0, 1] or not finite; a ploidy or gamma that is zero, negative or not finite. |
| 1001 | A significance level or maximum BAF distance that is not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The SNPs reject the clonal state (TestSpec 5.5, abridged)

**User Prompt:**
> Do the phased SNPs of this segment support a clonal copy number?

**Expected Tool Call:**

```json
{
  "tool": "fit_subclonal_copy_number_snp_test",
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
    "ploidy": 2.2
  }
}
```

**Response:**

```json
[
  {
    "fit": {
      "primaryState": {
        "majorCopyNumber": 2,
        "minorCopyNumber": 0,
        "cellFraction": 0.156050245445912,
        "totalCopyNumber": 2
      },
      "secondaryState": {
        "majorCopyNumber": 2,
        "minorCopyNumber": 1,
        "cellFraction": 0.843949754554088,
        "totalCopyNumber": 3
      },
      "isSubclonal": true
    },
    "pValue": 2.10208586143735e-05
  }
]
```

Abridged: the p-value, the two states and their cell fractions are the sourced G1S42 values of TestSpec 5.5; a real response also echoes the `segment`, and the BAFs above stand in for the unit's segment. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(sum of SNPs over the segments)
- **Space Complexity:** O(n)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.

## See Also

- [fit_subclonal_copy_number](fit_subclonal_copy_number.md), [fit_subclonal_copy_number_bootstrap](fit_subclonal_copy_number_bootstrap.md), [build_battenberg_segments](build_battenberg_segments.md)
