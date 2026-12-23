# learn_read_orientation_model

GATK read-orientation artifact priors, one per three-base context.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `learn_read_orientation_model` |
| **Title** | Oncology — Learn Read-Orientation Model |
| **Method ID** | `OncologyAnalyzer.LearnReadOrientationModel` |
| **Binding** | `OncologyTools.LearnReadOrientationModel` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Runs GATK's per-context expectation maximisation over the sample's candidate sites and returns the prior of each of the 64 three-base reference contexts. A context is pooled with its reverse complement, as GATK does; a context with no evidence keeps the flat prior, and all 64 contexts are present so the model has a fixed shape. The EM stops when the Euclidean change of the prior falls to `convergenceThreshold` or after `maxIterations` iterations; reference and single-alternate-read sites are capped at `maxDepth`, as GATK does. The result is fed to [read_orientation_artifact_probability](read_orientation_artifact_probability.md).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.LearnReadOrientationModel`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.LearnReadOrientationModel`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S144 / D144)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sites` | object[] | Yes | Read-orientation counts of the sample's candidate sites; the reference context is three bases and the alternate base differs from its middle base. |
| `convergenceThreshold` | number | No | The EM stops when the Euclidean change of the prior is at most this (finite, > 0); library default 1e-4 (GATK). |
| `maxIterations` | integer | No | Maximum EM iterations (>= 1); library default 20 (GATK). |
| `maxDepth` | integer | No | Depth cap of reference and single-alternate-read sites (>= 1); library default 200 (GATK). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `priors` | object (context to prior) | The prior of every three-base reference context, keyed by that context. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null site list or null entry; a reference context that is not three bases; an alternate allele that is not a single nucleotide or equals the middle context base; a negative count; a convergence threshold that is zero, negative or not finite; maxIterations or maxDepth below 1. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: One context with alternate evidence — field layout

**User Prompt:**
> Learn the read-orientation priors from these sites.

**Expected Tool Call:**

```json
{
  "tool": "learn_read_orientation_model",
  "arguments": {
    "sites": [
      {
        "referenceContext": "ACA",
        "alternateAllele": "T",
        "refF1R2": 50,
        "refF2R1": 50,
        "altF1R2": 10,
        "altF2R1": 0,
        "otherCount": 0
      },
      {
        "referenceContext": "ACA",
        "alternateAllele": "T",
        "refF1R2": 60,
        "refF2R1": 60,
        "altF1R2": 0,
        "altF2R1": 0,
        "otherCount": 0
      }
    ]
  }
}
```

**Response:**

```json
{
  "priors": {
    "ACA": {
      "referenceContext": "ACA",
      "probabilities": [
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333,
        0.0833333333333333
      ],
      "numExamples": 2,
      "numAltExamples": 1
    }
  }
}
```

Abridged and illustrative: one of the 64 contexts is shown with the flat 12-state prior to document the field layout; the learned numbers and the sourced oracle (TestSpec 5.5: 7.936507936507937e-4 under GATK 4.6.1.0) are pinned in the TestSpec, not on this page.

## Performance

- **Time Complexity:** O(iterations x sites)
- **Space Complexity:** O(64) contexts

## References

- Broad Institute GATK 4.6.1.0, `LearnReadOrientationModel` / `ReadOrientationFilter`.

## See Also

- [read_orientation_artifact_probability](read_orientation_artifact_probability.md), [classify_artifact](classify_artifact.md)
