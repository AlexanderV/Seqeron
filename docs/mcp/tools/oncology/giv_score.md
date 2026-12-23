# giv_score

Global imbalance value: alternate read-1 over read-2 observations.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `giv_score` |
| **Title** | Oncology — GIV Score |
| **Method ID** | `OncologyAnalyzer.CalculateGivScore` |
| **Binding** | `OncologyTools.GivScore` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The read-1 over read-2 imbalance of the read-oriented alternate observations (Chen et al. 2017; Ettwiller Damage-estimator). A balanced library scores 1; above the damaged-library threshold of 1.5 the substitution class is treated as damage. With no observation on either side the library reports the undamaged value 1.0; with read-1 support but no read-2 observation the ratio is infinite and reaches the model as an explicit JSON `null` (Evidence INV-7, TestSpec 5.5: "2.0; zero denominator -> null").

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.GivScore`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.CalculateGivScore`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S117 / D117)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `r1Count` | integer | Yes | Alternate-supporting reads in read 1 (>= 0). |
| `r2Count` | integer | Yes | Alternate-supporting reads in read 2 (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | number \| null | Global imbalance value read1 / read2; null when the ratio is not finite (no read-2 observation against a non-empty read 1). |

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

### Example 1: Two-fold read-1 excess (TestSpec 5.5: 2.0)

**User Prompt:**
> What is the GIV score for 20 read-1 and 10 read-2 alternate observations?

**Expected Tool Call:**

```json
{
  "tool": "giv_score",
  "arguments": {
    "r1Count": 20,
    "r2Count": 10
  }
}
```

**Response:**

```json
{
  "score": 2.0
}
```

20 / 10 = 2.0, above the damaged-library threshold of 1.5.

### Example 2: Zero denominator (TestSpec 5.5: null)

**Expected Tool Call:**

```json
{
  "tool": "giv_score",
  "arguments": {
    "r1Count": 10,
    "r2Count": 0
  }
}
```

**Response:**

```json
{
  "score": null
}
```

The ratio is infinite, which JSON cannot carry, so it reaches the model as null (Evidence INV-7).

### Example 3: No observation at all

**Expected Tool Call:**

```json
{
  "tool": "giv_score",
  "arguments": {
    "r1Count": 0,
    "r2Count": 0
  }
}
```

**Response:**

```json
{
  "score": 1.0
}
```

The library reports the undamaged value 1.0 when both counts are 0.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Chen, L. et al. (2017). DNA damage is a pervasive cause of sequencing errors, directly confounding variant identification. *Science* 355(6326):752-756.
- Ettwiller lab, Damage-estimator `estimate_damage.pl` (Chen et al. 2017).

## See Also

- [classify_artifact](classify_artifact.md), [detect_oxog_artifacts](detect_oxog_artifacts.md), [estimate_oxidative_damage](estimate_oxidative_damage.md)
