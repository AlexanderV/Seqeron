# estimate_purity

Median per-variant tumour purity from multiplicity and copy number.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `estimate_purity` |
| **Title** | Oncology — Estimate Purity |
| **Method ID** | `OncologyAnalyzer.EstimatePurity` |
| **Binding** | `OncologyTools.EstimatePurity` |
| **Backing unit** | ONCO-PURITY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Inverts CNAqc's allele-frequency model per mutation — `pi = CN_n x v / [m + v x (CN_n - n)]`, with `v` the VAF, `m` the multiplicity, `n` the tumour total copy number and `CN_n` the germline copy number — and returns the median of the per-variant estimates, which is robust to the few mutations whose multiplicity is mis-assigned. TestSpec 5.5 sources the CNAqc vignette inversion: a VAF of 0.30 on a 1:1 segment gives 0.60.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.EstimatePurity`)
- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.EstimatePurity`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S087 / D087)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | Mutations: VAF in [0, 1], multiplicity >= 1 and <= the total copy number, normal copy number > 0 (default 2). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `purity` | number | Median per-variant tumour purity. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null variant list, null entry or an empty variant list; a VAF outside [0, 1] or not finite; a multiplicity below 1 or above the total copy number; a normal copy number below 1. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Clonal heterozygous mutation on a 1:1 segment (TestSpec 5.5: 0.60)

**User Prompt:**
> What tumour purity does a VAF of 0.30 at copy number 2 imply?

**Expected Tool Call:**

```json
{
  "tool": "estimate_purity",
  "arguments": {
    "variants": [
      {
        "vaf": 0.3,
        "multiplicity": 1,
        "tumorTotalCopyNumber": 2
      }
    ]
  }
}
```

**Response:**

```json
{
  "purity": 0.6
}
```

The CNAqc vignette inversion: one mutant copy of two at a VAF of 0.30 needs a purity of 0.60.

## Performance

- **Time Complexity:** O(n log n) for the median
- **Space Complexity:** O(n)

## References

- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing. *Genome Biology* 25(1):38 (CNAqc).
- Carter, S. L. et al. (2012). Absolute quantification of somatic DNA alterations in human cancer. *Nature Biotechnology* 30(5):413-421 (ABSOLUTE).

## See Also

- [estimate_purity_from_vaf](estimate_purity_from_vaf.md), [estimate_purity_from_vaf_list](estimate_purity_from_vaf_list.md), [derive_mutation_multiplicity](derive_mutation_multiplicity.md), [analyze_purity_peaks](analyze_purity_peaks.md)
