# estimate_purity_from_vaf

Purity of one clonal heterozygous mutation in a diploid region: 2 x VAF.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `estimate_purity_from_vaf` |
| **Title** | Oncology — Estimate Purity from VAF |
| **Method ID** | `OncologyAnalyzer.EstimatePurityFromVaf` |
| **Binding** | `OncologyTools.EstimatePurityFromVaf` |
| **Backing unit** | ONCO-PURITY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The diploid special case of the CNAqc inversion: with one mutant copy of two (`m = 1`, `n = CN_n = 2`) the model collapses to `purity = 2 x VAF`. It holds only for a clonal heterozygous mutation in a copy-neutral diploid region; on any other karyotype use [estimate_purity](estimate_purity.md), which takes the multiplicity and the copy number.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.EstimatePurityFromVaf`)
- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.EstimatePurityFromVaf`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S088 / D088)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `vaf` | number | Yes | Variant allele frequency of the mutation, a fraction in [0, 1]. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `purity` | number | Twice the allele frequency. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | A VAF outside [0, 1] or not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: VAF 0.30 (TestSpec D088)

**User Prompt:**
> A clonal heterozygous mutation sits at VAF 0.30 — what is the purity?

**Expected Tool Call:**

```json
{
  "tool": "estimate_purity_from_vaf",
  "arguments": {
    "vaf": 0.3
  }
}
```

**Response:**

```json
{
  "purity": 0.6
}
```

The CNAqc 60 % / 30 % example (ONCO-PURITY-001 M1).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing. *Genome Biology* 25(1):38 (CNAqc).

## See Also

- [estimate_purity](estimate_purity.md), [estimate_purity_from_vaf_list](estimate_purity_from_vaf_list.md)
