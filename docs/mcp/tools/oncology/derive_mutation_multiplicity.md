# derive_mutation_multiplicity

Mutant copies per tumour cell from VAF, purity and copy number.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `derive_mutation_multiplicity` |
| **Title** | Oncology — Derive Mutation Multiplicity |
| **Method ID** | `OncologyAnalyzer.DeriveMultiplicity` |
| **Binding** | `OncologyTools.DeriveMutationMultiplicity` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Inverts the ASCAT allele-frequency model for `m`: the expected VAF of a mutation on `m` of `n` tumour copies at purity rho is `v = m x rho / [2 x (1 - rho) + n x rho]`, so `m` is recovered by rounding the inversion, clamped to at least 1 and at most the major copy number (a mutation cannot sit on more copies than one allele carries). TestSpec D065 pins VAF 0.40 at purity 0.80 on a 1:1 segment to multiplicity 1.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.DeriveMutationMultiplicity`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.DeriveMultiplicity`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S065 / D065)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `vaf` | number | Yes | Variant allele frequency of the mutation, a fraction in [0, 1]. |
| `purity` | number | Yes | Tumour purity rho in (0, 1]. |
| `totalCopyNumber` | integer | Yes | Total copy number of the segment (>= 1). |
| `majorCopyNumber` | integer | Yes | Major allele copy number of the segment (>= 1 and <= the total copy number). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `multiplicity` | integer | The mutation multiplicity m, at least 1 and at most the major copy number. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | A VAF outside [0, 1] or not finite; a purity outside (0, 1] or not finite; a total or major copy number below 1; a major copy number above the total copy number. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: VAF 0.40 at purity 0.80 on a 1:1 segment (TestSpec D065)

**User Prompt:**
> How many tumour copies carry this mutation?

**Expected Tool Call:**

```json
{
  "tool": "derive_mutation_multiplicity",
  "arguments": {
    "vaf": 0.4,
    "purity": 0.8,
    "totalCopyNumber": 2,
    "majorCopyNumber": 1
  }
}
```

**Response:**

```json
{
  "multiplicity": 1
}
```

At purity 0.80 a single mutant copy of two gives exactly VAF 0.40, so the inversion recovers m = 1 (ONCO-ASCAT-001 M5).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- Carter, S. L. et al. (2012). Absolute quantification of somatic DNA alterations in human cancer. *Nature Biotechnology* 30(5):413-421 (ABSOLUTE).

## See Also

- [estimate_purity](estimate_purity.md), [fit_purity_ploidy](fit_purity_ploidy.md), [analyze_purity_peaks](analyze_purity_peaks.md)
