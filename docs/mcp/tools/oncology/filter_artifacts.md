# filter_artifacts

Drop the flagged artifacts from a variant set, keeping input order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `filter_artifacts` |
| **Title** | Oncology — Filter Sequencing Artifacts |
| **Method ID** | `OncologyAnalyzer.FilterArtifacts` |
| **Binding** | `OncologyTools.FilterArtifacts` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Returns the observations the artifact classifier does not flag, in input order, so the result is always a subset of the input (TestSpec D099). As in GATK `FilterMutectCalls`, when no explicit artifact-probability threshold is given the orientation threshold is learned from the whole set; without learned priors only the strand filters apply.

> **Default decision rule.** This tool binds the single-argument library overload, which uses `ArtifactFilterOptions` with `Mode = EvidenceBased`: `type` reports the substitution class, but `isArtifact` is decided by the GATK hard filters FS > 60 or SOR > 3 (and, with learned priors, the read-orientation posterior) — not by the substitution class and not by the GIV threshold of 1.5, which belongs to the opt-in `SubstitutionClassScreen` mode that the MCP surface does not expose.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.FilterArtifacts`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.FilterArtifacts`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S099 / D099)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | The candidate substitutions with their strand-resolved and read-resolved counts. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | object[] | The observations that survive the artifact filter, in input order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null variant list or null entry; a reference or alternate allele that is not a single A, C, G or T; a negative read count. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Strand-biased C>T dropped, balanced A>G kept (TestSpec D099)

**User Prompt:**
> Filter the sequencing artifacts out of these two calls.

**Expected Tool Call:**

```json
{
  "tool": "filter_artifacts",
  "arguments": {
    "variants": [
      {
        "referenceAllele": "C",
        "alternateAllele": "T",
        "refForward": 20,
        "refReverse": 20,
        "altForward": 20,
        "altReverse": 0,
        "altReadsR1": 20,
        "altReadsR2": 10
      },
      {
        "referenceAllele": "A",
        "alternateAllele": "G",
        "refForward": 20,
        "refReverse": 20,
        "altForward": 10,
        "altReverse": 10,
        "altReadsR1": 10,
        "altReadsR2": 10
      }
    ]
  }
}
```

**Response:**

```json
{
  "variants": [
    {
      "referenceAllele": "A",
      "alternateAllele": "G",
      "refForward": 20,
      "refReverse": 20,
      "altForward": 10,
      "altReverse": 10,
      "altReadsR1": 10,
      "altReadsR2": 10
    }
  ]
}
```

The first call fails the SOR filter (6.09 > 3) and is dropped; the balanced A>G call survives. The result is a subset of the input (TestSpec D099).

## Performance

- **Time Complexity:** O(n) classifications
- **Space Complexity:** O(n)

## References

- Do, H. and Dobrovic, A. (2015). Sequence artifacts in DNA from formalin-fixed tissues. *Clinical Chemistry* 61(1):64-71.
- Chen, L. et al. (2017). DNA damage is a pervasive cause of sequencing errors, directly confounding variant identification. *Science* 355(6326):752-756.
- Broad Institute GATK, `StrandOddsRatio.calculateSOR`.

## See Also

- [classify_artifact](classify_artifact.md), [detect_oxog_artifacts](detect_oxog_artifacts.md), [strand_odds_ratio](strand_odds_ratio.md)
