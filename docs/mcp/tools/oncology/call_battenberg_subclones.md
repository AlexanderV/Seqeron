# call_battenberg_subclones

Battenberg callSubclones end to end on one seeded random stream.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `call_battenberg_subclones` |
| **Title** | Oncology — Call Battenberg Subclones |
| **Method ID** | `OncologyAnalyzer.CallBattenbergSubclones` |
| **Binding** | `OncologyTools.CallBattenbergSubclones` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The whole Battenberg driver in one call: segment construction, a first bootstrapped fit, `merge_segments`, a second fit of the merged segments and `mask_high_cn_segments`. The two fits draw from ONE random stream seeded once at the start, exactly as `callSubclones` does — which is why running the steps separately with the same seed does not reproduce this result, and why the `seed` is required (Evidence D-5 / ASM-7). Every intermediate step is returned so the chain can be audited. TestSpec 5.5 sources the unit's G1 sample to 10 initial calls merged to 8, a mask of (1, 780000) and ntot 2.9681330471709799.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.CallBattenbergSubclones`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.CallBattenbergSubclones`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S027 / D027)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segmentedSnps` | object[] | Yes | Segmented SNPs as returned by segment_phased_baf. |
| `logR` | object[] | Yes | LogR probes of the same sample, in genome order. |
| `purity` | number | Yes | Tumour purity rho in (0, 1]. |
| `ploidy` | number | Yes | Tumour ploidy psi_t (> 0). |
| `seed` | integer | Yes | R set.seed value, set once before the whole chain; required, because the library default is the wall clock. |
| `gamma` | number | No | ASCAT gamma (> 0; sequencing default 1). |
| `significanceLevel` | number | No | Battenberg siglevel, the t-test cut-off (default 0.05). |
| `maxBafDistance` | number | No | Battenberg maxdist, the BAF distance within which a segment is clonal (default 0.01). |
| `permutations` | integer | No | Battenberg noperms, the number of bootstrap resamples (>= 1; default 1000). |
| `maxAllowedState` | integer | No | Battenberg max_allowed_state, the highest copy number kept (>= 1; default 250). |
| `bafOption` | string | No | Segment BAF statistic, case-insensitive: Median, Mean or MedianUnlessExtreme (default). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `initialCalls` | object[] | The sub-clone calls of the first bootstrapped fit. |
| `merge` | object | The merge step: merged segments and rewritten SNPs. |
| `mask` | object | The masking step with its counts. |
| `calls` | object[] | The final sub-clone table (the masking step's calls). |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null SNP or probe list, or a null entry; an empty chromosome label; a BAF outside [0, 1] that is not NaN. |
| 1001 | A purity outside (0, 1] or not finite; a ploidy or gamma that is zero, negative or not finite. |
| 1001 | A significance level or maximum BAF distance that is not finite; a permutation count or maxAllowedState below 1; an unknown segment-BAF option name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The whole chain on one sample (TestSpec 5.5, abridged)

**User Prompt:**
> Call the sub-clones of this sample with seed 42.

**Expected Tool Call:**

```json
{
  "tool": "call_battenberg_subclones",
  "arguments": {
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
      },
      {
        "chromosome": "chr2",
        "position": 1000,
        "baf": 0.75,
        "bafPhased": 0.75,
        "bafSegment": 0.75
      },
      {
        "chromosome": "chr2",
        "position": 2000,
        "baf": 0.75,
        "bafPhased": 0.75,
        "bafSegment": 0.75
      },
      {
        "chromosome": "chr2",
        "position": 3000,
        "baf": 0.75,
        "bafPhased": 0.75,
        "bafSegment": 0.75
      }
    ],
    "logR": [
      {
        "chromosome": "chr1",
        "position": 1500,
        "logR": 0.0
      },
      {
        "chromosome": "chr2",
        "position": 1500,
        "logR": 0.3
      }
    ],
    "purity": 0.8,
    "ploidy": 2.2,
    "seed": 42
  }
}
```

**Response:**

```json
{
  "mask": {
    "maskedCount": 1,
    "maskedSize": 780000
  }
}
```

Abridged: the sourced G1 run of TestSpec 5.5 gives 10 initial calls merged to 8, the mask (1, 780000) shown here and a total copy number of 2.9681330471709799; a real response also returns `initialCalls`, the whole `merge` step and the final `calls`. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(permutations x SNPs) over the two fits
- **Space Complexity:** O(SNPs + segments)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.

## See Also

- [segment_phased_baf](segment_phased_baf.md), [build_battenberg_segments](build_battenberg_segments.md), [fit_subclonal_copy_number_bootstrap](fit_subclonal_copy_number_bootstrap.md), [merge_battenberg_segments](merge_battenberg_segments.md), [mask_high_copy_number_segments](mask_high_copy_number_segments.md)
