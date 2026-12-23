# calculate_tmb_from_variants

Tumour mutational burden under a named assay counting rule.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `calculate_tmb_from_variants` |
| **Title** | Oncology — TMB from Annotated Variants |
| **Method ID** | `OncologyAnalyzer.CalculateTMB` |
| **Binding** | `OncologyTools.CalculateTmbFromVariants` |
| **Backing unit** | ONCO-TMB-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Applies one of the three bundled `TmbCountingRules` presets to the annotated variants and divides the surviving count by the region size. Germline and non-coding variants are removed under every preset; the presets differ in the VAF floor, whether synonymous variants count and whether known or likely drivers are removed. The preset itself is library data selected by name, not a tool (Evidence D-3).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.CalculateTmbFromVariants`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.CalculateTMB`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S025 / D025)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | Annotated tumour variants with effect, tumour VAF, germline flag and driver flag. |
| `targetRegionMb` | number | Yes | Size of the sequenced coding region in megabases (finite, > 0). |
| `countingRules` | string | Yes | Counting-rule preset, case-insensitive: foundation_one_cdx (VAF >= 0.05, synonymous counted, drivers removed), chalmers_2017 (no VAF floor, synonymous counted, drivers removed) or non_synonymous_exome (non-synonymous only, drivers kept). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tmbPerMb` | number | Tumour mutational burden in mutations per megabase. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Empty or unknown counting-rule preset name (the message lists the three allowed names); unknown variant effect name; target region size that is zero, negative or not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Three countable variants, one germline, one non-coding (TestSpec D025)

**User Prompt:**
> TMB for these annotated variants on a 1 Mb panel under the Chalmers rules?

**Expected Tool Call:**

```json
{
  "tool": "calculate_tmb_from_variants",
  "arguments": {
    "variants": [
      {
        "effect": "NonSynonymous",
        "tumorVaf": 0.3
      },
      {
        "effect": "NonSynonymous",
        "tumorVaf": 0.25
      },
      {
        "effect": "NonSynonymous",
        "tumorVaf": 0.2
      },
      {
        "effect": "NonSynonymous",
        "tumorVaf": 0.48,
        "isGermline": true
      },
      {
        "effect": "NonCoding",
        "tumorVaf": 0.3
      }
    ],
    "targetRegionMb": 1.0,
    "countingRules": "chalmers_2017"
  }
}
```

**Response:**

```json
{
  "tmbPerMb": 3.0
}
```

The germline and the non-coding variant are always removed, leaving 3 over 1.0 Mb = 3.0 mut/Mb (TestSpec D025, ONCO-TMB-001 M10).

## Performance

- **Time Complexity:** O(n) in the variants
- **Space Complexity:** O(n) for the shaped variant array

## References

- Chalmers, Z. R. et al. (2017). Analysis of 100,000 human cancer genomes reveals the landscape of tumor mutational burden. *Genome Medicine* 9:34.
- Marcus, L. et al. (2021). FDA approval summary: pembrolizumab for the treatment of tumor mutational burden-high solid tumors. *Clinical Cancer Research* 27(17):4685-4689.
- FDA Summary of Safety and Effectiveness Data, FoundationOne CDx, P170019/S016.

## See Also

- [calculate_tmb](calculate_tmb.md), [calculate_tmb_from_somatic_calls](calculate_tmb_from_somatic_calls.md), [classify_tmb_tier](classify_tmb_tier.md)
