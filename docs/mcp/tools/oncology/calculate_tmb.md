# calculate_tmb

Tumour mutational burden in mutations per megabase.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `calculate_tmb` |
| **Title** | Oncology — Tumour Mutational Burden |
| **Method ID** | `OncologyAnalyzer.CalculateTMB` |
| **Binding** | `OncologyTools.CalculateTmb` |
| **Backing unit** | ONCO-TMB-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Divides the supplied count of somatic mutations by the size of the sequenced coding region in megabases, the panel-TMB definition of Chalmers et al. 2017. The tool shapes and validates the arguments only; the division itself is `OncologyAnalyzer.CalculateTMB(int, double)`. TMB is undefined at 0 Mb, so a non-positive or non-finite region size is rejected rather than returned as infinity.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.CalculateTmb`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.CalculateTMB`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S023 / D023)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutationCount` | integer | Yes | Number of counted somatic mutations (>= 0). |
| `targetRegionMb` | number | Yes | Size of the sequenced coding region in megabases (finite, > 0); TMB is undefined at 0 Mb. |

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
| 1001 | Negative mutation count; target region size that is zero, negative or not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: 11 mutations on a 1.1 Mb panel (TestSpec D023)

**User Prompt:**
> What is the TMB for 11 somatic mutations on a 1.1 Mb panel?

**Expected Tool Call:**

```json
{
  "tool": "calculate_tmb",
  "arguments": {
    "mutationCount": 11,
    "targetRegionMb": 1.1
  }
}
```

**Response:**

```json
{
  "tmbPerMb": 10.0
}
```

11 / 1.1 = 10.0 mut/Mb, the TestSpec D023 value (ONCO-TMB-001 M1, Chalmers 2017).

### Example 2: No mutations

**Expected Tool Call:**

```json
{
  "tool": "calculate_tmb",
  "arguments": {
    "mutationCount": 0,
    "targetRegionMb": 1.1
  }
}
```

**Response:**

```json
{
  "tmbPerMb": 0.0
}
```

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Chalmers, Z. R. et al. (2017). Analysis of 100,000 human cancer genomes reveals the landscape of tumor mutational burden. *Genome Medicine* 9:34.

## See Also

- [calculate_tmb_from_somatic_calls](calculate_tmb_from_somatic_calls.md), [calculate_tmb_from_variants](calculate_tmb_from_variants.md), [classify_tmb](classify_tmb.md), [classify_tmb_tier](classify_tmb_tier.md)
