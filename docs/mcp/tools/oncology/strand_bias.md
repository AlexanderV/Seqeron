# strand_bias

GATK FisherStrand (FS): the Phred-scaled Fisher exact p of the strand table.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `strand_bias` |
| **Title** | Oncology — Strand Bias (FisherStrand) |
| **Method ID** | `OncologyAnalyzer.CalculateStrandBias` |
| **Binding** | `OncologyTools.StrandBias` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Computes the two-sided Fisher exact p of the 2x2 table [refForward, refReverse; altForward, altReverse] and Phred-scales it: `FS = -10 log10 p`, so 0 means no detectable strand bias and a large value means the alternate allele is seen on one strand only. As in GATK, a table whose total exceeds twice the target size of 200 reads is normalised down before the test, and the two-sided sum follows GATK's tie rule. A value that is not finite reaches the model as `null` (Evidence INV-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.StrandBias`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.CalculateStrandBias`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S179 / D179)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `refForward` | integer | Yes | Reference-supporting reads on the forward strand (>= 0). |
| `refReverse` | integer | Yes | Reference-supporting reads on the reverse strand (>= 0). |
| `altForward` | integer | Yes | Alternate-supporting reads on the forward strand (>= 0). |
| `altReverse` | integer | Yes | Alternate-supporting reads on the reverse strand (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | number \| null | GATK FisherStrand FS in Phred units; null when not finite. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | A negative read count. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Perfectly balanced table

**User Prompt:**
> Is there strand bias with 20/20 reference and 10/10 alternate reads?

**Expected Tool Call:**

```json
{
  "tool": "strand_bias",
  "arguments": {
    "refForward": 20,
    "refReverse": 20,
    "altForward": 10,
    "altReverse": 10
  }
}
```

**Response:**

```json
{
  "score": 0.0
}
```

The observed table is the most probable one under the fixed margins, so the two-sided p is 1 and FS = -10 log10 1 = 0: no strand bias.

### Example 2: Alternate allele on one strand only

**Expected Tool Call:**

```json
{
  "tool": "strand_bias",
  "arguments": {
    "refForward": 20,
    "refReverse": 20,
    "altForward": 20,
    "altReverse": 0
  }
}
```

**Response:**

```json
{
  "score": 44.50671453211897
}
```

Two-sided p = 3.542652438498887e-05 under the same margins, Phred-scaled to FS = 44.5 — above neither the GATK SNP hard-filter threshold of 60 used by `classify_artifact` nor below the SOR threshold, see [strand_odds_ratio](strand_odds_ratio.md).

## Performance

- **Time Complexity:** O(min(rows, columns)) hypergeometric terms
- **Space Complexity:** O(1)

## References

- Broad Institute GATK, `FisherStrand` / `StrandBiasTest` annotation.
- Chen, L. et al. (2017). DNA damage is a pervasive cause of sequencing errors, directly confounding variant identification. *Science* 355(6326):752-756.

## See Also

- [strand_odds_ratio](strand_odds_ratio.md), [classify_artifact](classify_artifact.md), [filter_artifacts](filter_artifacts.md)
