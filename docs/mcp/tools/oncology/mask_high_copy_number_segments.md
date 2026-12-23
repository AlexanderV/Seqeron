# mask_high_copy_number_segments

Battenberg mask_high_cn_segments: flag and blank implausible copy numbers.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `mask_high_copy_number_segments` |
| **Title** | Oncology — Mask High Copy-Number Segments |
| **Method ID** | `OncologyAnalyzer.MaskHighCopyNumberSegments` |
| **Binding** | `OncologyTools.MaskHighCopyNumberSegments` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The last pass of the Battenberg chain. A segment whose copy number exceeds `max_allowed_state` cannot be believed, so it is flagged (`isMasked`), its copy numbers are set to `NA` — which reaches the model as JSON `null` — while its cell fractions are kept, and every SNP inside the half-open masked range loses its BAFseg. The count of masked segments and their total length in base pairs come back beside the rewritten calls and SNPs. TestSpec 5.5 sources masked_count 1, masked_size 780000 and 39 masked BAFseg rows for the unit's input.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.MaskHighCopyNumberSegments`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.MaskHighCopyNumberSegments`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S148 / D148)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `calls` | object[] | Yes | Sub-clone calls as returned by the Battenberg fitting tools, fed back unchanged. |
| `segmentedSnps` | object[] | Yes | Segmented SNPs of the same sample. |
| `maxAllowedState` | integer | No | Battenberg max_allowed_state, the highest copy number kept (>= 1; default 250). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | object[] | The sub-clone calls, with the masked ones flagged and their copy numbers set to null. |
| `segmentedSnps` | object[] | The segmented SNPs; a masked segment's SNPs lose their BAFseg. |
| `maskedCount` | integer | Number of masked segments (Battenberg masked_count). |
| `maskedSize` | integer | Total masked length in base pairs (Battenberg masked_size). |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null call or SNP list, or a null entry; a call whose segment is malformed; a solution list that is not the six Battenberg solutions; a maxAllowedState below 1. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: One segment masked (TestSpec 5.5, abridged)

**User Prompt:**
> Mask the implausible copy numbers in this sub-clone table.

**Expected Tool Call:**

```json
{
  "tool": "mask_high_copy_number_segments",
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
    "maxAllowedState": 250
  }
}
```

**Response:**

```json
{
  "maskedCount": 1,
  "maskedSize": 780000
}
```

Abridged: `maskedCount` and `maskedSize` are the sourced values of TestSpec 5.5 (39 BAFseg rows masked); a real response also returns the flagged `calls` and the rewritten `segmentedSnps`, and the single call above is shown without its six solutions. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(segments + SNPs)
- **Space Complexity:** O(segments + SNPs)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.

## See Also

- [merge_battenberg_segments](merge_battenberg_segments.md), [call_battenberg_subclones](call_battenberg_subclones.md), [fit_subclonal_copy_number_bootstrap](fit_subclonal_copy_number_bootstrap.md)
