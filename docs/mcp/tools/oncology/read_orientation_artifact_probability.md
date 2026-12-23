# read_orientation_artifact_probability

Posterior that an alternate allele is an F1R2 / F2R1 orientation artifact.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `read_orientation_artifact_probability` |
| **Title** | Oncology — Read-Orientation Artifact Probability |
| **Method ID** | `OncologyAnalyzer.CalculateReadOrientationArtifactProbability` |
| **Binding** | `OncologyTools.ReadOrientationArtifactProbability` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

GATK's `ReadOrientationFilter` posterior: the probability that the alternate allele comes from an F1R2 or F2R1 orientation artifact rather than from a real variant, conditional on the site not being homozygous reference. The prior must be the one learned for the site's own reference context ([learn_read_orientation_model](learn_read_orientation_model.md)). A reference context the model cannot represent — one with a base other than A, C, G or T — carries no orientation evidence and scores 0. A value that is not finite reaches the model as `null` (Evidence INV-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.ReadOrientationArtifactProbability`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.CalculateReadOrientationArtifactProbability`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S165 / D165)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `prior` | object | Yes | The learned prior of the site's reference context, from learn_read_orientation_model; its context must be the site's context. |
| `site` | object | Yes | The candidate site's read-orientation counts. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `artifactProbability` | number \| null | Posterior probability in [0, 1] that the alternate allele is a read-orientation artifact; null when not finite. 0 for a reference context that is not modelled (a base other than A, C, G, T). |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null prior, null site or null probability vector; a reference context that is not three bases; an alternate allele that is not a single nucleotide; a negative count; a probability vector that is not the 12 modelled states. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Reference context the model cannot represent

**User Prompt:**
> What is the orientation-artifact probability at a site with an N in its context?

**Expected Tool Call:**

```json
{
  "tool": "read_orientation_artifact_probability",
  "arguments": {
    "prior": {
      "referenceContext": "NCN",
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
      "numExamples": 0,
      "numAltExamples": 0
    },
    "site": {
      "referenceContext": "NCN",
      "alternateAllele": "T",
      "refF1R2": 50,
      "refF2R1": 50,
      "altF1R2": 10,
      "altF2R1": 0
    }
  }
}
```

**Response:**

```json
{
  "artifactProbability": 0.0
}
```

A context with a base other than A, C, G or T is not modelled, so it carries no orientation evidence and the posterior is 0 (result-record contract of `ReadOrientationArtifactProbabilityResult`).

## Performance

- **Time Complexity:** O(1) over the 12 modelled states
- **Space Complexity:** O(1)

## References

- Broad Institute GATK 4.6.1.0, `LearnReadOrientationModel` / `ReadOrientationFilter`.

## See Also

- [learn_read_orientation_model](learn_read_orientation_model.md), [classify_artifact](classify_artifact.md)
