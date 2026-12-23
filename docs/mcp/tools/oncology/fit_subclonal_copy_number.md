# fit_subclonal_copy_number

Battenberg determine_copynumber: clonal corner or nearest-edge mixture.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `fit_subclonal_copy_number` |
| **Title** | Oncology — Fit Sub-clonal Copy Number |
| **Method ID** | `OncologyAnalyzer.FitSubclonalCopyNumber` |
| **Binding** | `OncologyTools.FitSubclonalCopyNumber` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Battenberg's clonality call: the segment's (logR, BAF) at the given purity and ploidy implies a point in the allele copy-number square. Within `maxdist` (0.01) of a whole-number corner the segment is clonal with cell fraction 1; otherwise it is explained as a mixture of the two states of the nearest edge, which differ in exactly one allele, and their cell fractions are reported. TestSpec 5.5 sources the unit's M-SUB-1 segment to (1,1) at 0.70000000000000051 plus (2,1) at 0.29999999999999949.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.FitSubclonalCopyNumber`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.FitSubclonalCopyNumber`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S107 / D107)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Segment summaries with a locus count >= 1, a finite logR and a BAF in [0, 1]. |
| `purity` | number | Yes | Tumour purity rho in (0, 1]. |
| `ploidy` | number | Yes | Tumour ploidy psi_t (> 0). |
| `gamma` | number | No | ASCAT gamma (> 0; sequencing default 1). |

## Output Schema

The tool returns a JSON **array**: one fit per segment, in input order. Each element carries these fields.

| Field | Type | Description |
|-------|------|-------------|
| `segment` | object | The segment that was fitted. |
| `primaryState` | object | The first copy-number state (Battenberg nMaj1_A / nMin1_A). |
| `secondaryState` | object \| null | The second state of a sub-clonal segment, or null for a clonal one. |
| `isSubclonal` | boolean | Whether the segment needs two states. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list or null entry; an empty chromosome label; a locus count below 1; a logR that is not finite; a BAF outside [0, 1]. |
| 1001 | A purity outside (0, 1] or not finite; a ploidy or gamma that is zero, negative or not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A sub-clonal segment on the (1,1)-(2,1) edge (TestSpec 5.5, abridged)

**User Prompt:**
> Is this segment clonal, and if not which states mix?

**Expected Tool Call:**

```json
{
  "tool": "fit_subclonal_copy_number",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 100000,
        "locusCount": 100,
        "meanLogR": 0.1,
        "meanBaf": 0.55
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
    "primaryState": {
      "majorCopyNumber": 1,
      "minorCopyNumber": 1,
      "cellFraction": 0.7000000000000005,
      "totalCopyNumber": 2
    },
    "secondaryState": {
      "majorCopyNumber": 2,
      "minorCopyNumber": 1,
      "cellFraction": 0.2999999999999995,
      "totalCopyNumber": 3
    },
    "isSubclonal": true
  }
]
```

Abridged: the two states and the cell fractions are the sourced M-SUB-1 values of TestSpec 5.5; a real response also echoes the `segment`, and the logR / BAF above stand in for the unit's segment. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(n) in the segments
- **Space Complexity:** O(n)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.
- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).

## See Also

- [fit_subclonal_copy_number_snp_test](fit_subclonal_copy_number_snp_test.md), [fit_subclonal_copy_number_bootstrap](fit_subclonal_copy_number_bootstrap.md), [evaluate_purity_ploidy](evaluate_purity_ploidy.md)
