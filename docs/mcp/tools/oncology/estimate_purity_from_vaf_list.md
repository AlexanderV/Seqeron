# estimate_purity_from_vaf_list

Purity from a set of clonal heterozygous mutations: 2 x median VAF.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `estimate_purity_from_vaf_list` |
| **Title** | Oncology — Estimate Purity from VAF List |
| **Method ID** | `OncologyAnalyzer.EstimatePurityFromVAF` |
| **Binding** | `OncologyTools.EstimatePurityFromVafList` |
| **Backing unit** | ONCO-PURITY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Twice the median tumour VAF of the observations, the diploid inversion applied to a set rather than to one mutation; the median keeps a sub-clonal or mis-genotyped tail from dragging the estimate. The VAF of each observation is its tumour alternate reads over its tumour depth. TestSpec D089 pins the VAFs 0.10, 0.15 and 0.30 to a purity of 0.30 (median 0.15).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.EstimatePurityFromVafList`)
- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.EstimatePurityFromVAF`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S089 / D089)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | Variant observations with tumour and normal read counts; at least one is required. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `purity` | number | Twice the median allele frequency. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null variant list, null entry or an empty variant list; an empty chromosome label, reference or alternate allele; a position below 1; a negative read count or an alternate count above its total. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Three mutations, median VAF 0.15 (TestSpec D089)

**User Prompt:**
> Estimate the purity from these three clonal mutations.

**Expected Tool Call:**

```json
{
  "tool": "estimate_purity_from_vaf_list",
  "arguments": {
    "variants": [
      {
        "chromosome": "chr1",
        "position": 1000,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "tumorAltReads": 10,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      },
      {
        "chromosome": "chr1",
        "position": 2000,
        "referenceAllele": "C",
        "alternateAllele": "G",
        "tumorAltReads": 15,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      },
      {
        "chromosome": "chr2",
        "position": 3000,
        "referenceAllele": "G",
        "alternateAllele": "A",
        "tumorAltReads": 30,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      }
    ]
  }
}
```

**Response:**

```json
{
  "purity": 0.3
}
```

The median of the VAFs 0.10, 0.15 and 0.30 is 0.15, so the purity is 0.30 (TestSpec D089, ONCO-PURITY-001 M4).

## Performance

- **Time Complexity:** O(n log n) for the median
- **Space Complexity:** O(n)

## References

- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing. *Genome Biology* 25(1):38 (CNAqc).

## See Also

- [estimate_purity](estimate_purity.md), [estimate_purity_from_vaf](estimate_purity_from_vaf.md)
