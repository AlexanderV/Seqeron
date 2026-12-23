# merge_battenberg_segments

Battenberg merge_segments: join neighbours carrying the same solution.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `merge_battenberg_segments` |
| **Title** | Oncology — Merge Battenberg Segments |
| **Method ID** | `OncologyAnalyzer.MergeBattenbergSegments` |
| **Binding** | `OncologyTools.MergeBattenbergSegments` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Battenberg's clean-up pass: two neighbouring segments are merged when they carry the same clonal solution, or when both are sub-clonal and their cell fractions do not differ by the t-test, provided they lie close enough together. A merged row recomputes its BAF (by the chosen statistic) and its logR from the SNPs and probes, but keeps the FIRST segment's solution, and the segmented SNPs come back with the rewritten BAFseg so the next fitting pass sees the merged track. TestSpec 5.5 sources the unit's G1 input to 8 segments with BAF 0.62799468431472782 and logR 0.14598358798027039.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.MergeBattenbergSegments`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.MergeBattenbergSegments`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S152 / D152)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `calls` | object[] | Yes | Sub-clone calls as returned by fit_subclonal_copy_number_bootstrap, fed back unchanged. |
| `segmentedSnps` | object[] | Yes | Segmented SNPs of the same sample, as returned by segment_phased_baf. |
| `logR` | object[] | Yes | LogR probes of the same sample, in genome order. |
| `purity` | number | Yes | Tumour purity rho in (0, 1]. |
| `ploidy` | number | Yes | Tumour ploidy psi_t (> 0). |
| `gamma` | number | No | ASCAT gamma (> 0; sequencing default 1). |
| `bafOption` | string | No | Segment BAF statistic, case-insensitive: Median, Mean or MedianUnlessExtreme (default). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `segments` | object[] | The merged segments, in genome order. |
| `segmentedSnps` | object[] | The segmented SNPs with the rewritten BAFseg. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null call, SNP or probe list, or a null entry; a call whose segment is malformed (empty chromosome label, locus count below 1, non-finite logR, BAF outside [0, 1]); a solution list that is not the six Battenberg solutions. |
| 1001 | A purity outside (0, 1] or not finite; a ploidy or gamma that is zero, negative or not finite. |
| 1001 | An unknown segment-BAF option name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Feeding the bootstrap's calls back (TestSpec 5.5, abridged)

**User Prompt:**
> Merge the neighbouring segments of this sub-clone table.

**Expected Tool Call:**

```json
{
  "tool": "merge_battenberg_segments",
  "arguments": {
    "calls": [
      {
        "fit": {
          "segment": {
            "chromosome": "chr1",
            "start": 1000,
            "end": 3000,
            "locusCount": 3,
            "meanLogR": 0.146,
            "meanBaf": 0.628
          },
          "primaryState": {
            "majorCopyNumber": 2,
            "minorCopyNumber": 1,
            "cellFraction": 1.0,
            "totalCopyNumber": 3
          },
          "secondaryState": null,
          "isSubclonal": false
        },
        "pValue": 1.0,
        "baf": 0.628,
        "totalCopyNumber": 3.0,
        "solutions": [],
        "isMasked": false
      }
    ],
    "segmentedSnps": [
      {
        "chromosome": "chr1",
        "position": 1000,
        "baf": 0.5,
        "bafPhased": 0.5,
        "bafSegment": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 2000,
        "baf": 0.5,
        "bafPhased": 0.5,
        "bafSegment": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 3000,
        "baf": 0.5,
        "bafPhased": 0.5,
        "bafSegment": 0.5
      }
    ],
    "logR": [
      {
        "chromosome": "chr1",
        "position": 1500,
        "logR": 0.146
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
  "segments": [
    {
      "chromosome": "chr1",
      "start": 1000,
      "end": 3000,
      "baf": 0.6279946843147278,
      "logR": 0.1459835879802704,
      "wasMerged": true
    }
  ]
}
```

Abridged on both sides: each call carries its six solutions A-F (elided here) and each merged row carries the kept `call`, while the response also returns the rewritten `segmentedSnps`. The BAF and logR shown are the sourced G1 values of TestSpec 5.5. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(segments + SNPs + probes)
- **Space Complexity:** O(segments + SNPs)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.

## See Also

- [fit_subclonal_copy_number_bootstrap](fit_subclonal_copy_number_bootstrap.md), [mask_high_copy_number_segments](mask_high_copy_number_segments.md), [call_battenberg_subclones](call_battenberg_subclones.md)
