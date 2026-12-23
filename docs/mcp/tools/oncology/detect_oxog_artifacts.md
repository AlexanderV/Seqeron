# detect_oxog_artifacts

The flagged 8-oxoguanine calls of a variant set.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `detect_oxog_artifacts` |
| **Title** | Oncology — Detect OxoG Artifacts |
| **Method ID** | `OncologyAnalyzer.DetectOxoGArtifacts` |
| **Binding** | `OncologyTools.DetectOxogArtifacts` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Classifies every observation of the set and returns the calls that are of the OxoG class *and* flagged, in input order. TestSpec D076 pins a set with one G>T at GIV 2.0 to that variant being reported.

> **Default decision rule.** This tool binds the single-argument library overload, which uses `ArtifactFilterOptions` with `Mode = EvidenceBased`: `type` reports the substitution class, but `isArtifact` is decided by the GATK hard filters FS > 60 or SOR > 3 (and, with learned priors, the read-orientation posterior) — not by the substitution class and not by the GIV threshold of 1.5, which belongs to the opt-in `SubstitutionClassScreen` mode that the MCP surface does not expose.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.DetectOxogArtifacts`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.DetectOxoGArtifacts`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S076 / D076)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | The candidate substitutions with their strand-resolved and read-resolved counts. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | object[] | The flagged OxoG-class calls, in input order (not one per input observation: a candidate that is not flagged is absent). |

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

### Example 1: One flagged G>T among two OxoG-class candidates (TestSpec D076)

**User Prompt:**
> Which of these variants are oxidative-damage artifacts?

**Expected Tool Call:**

```json
{
  "tool": "detect_oxog_artifacts",
  "arguments": {
    "variants": [
      {
        "referenceAllele": "G",
        "alternateAllele": "T",
        "refForward": 20,
        "refReverse": 20,
        "altForward": 20,
        "altReverse": 0,
        "altReadsR1": 20,
        "altReadsR2": 10
      },
      {
        "referenceAllele": "C",
        "alternateAllele": "A",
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
  "calls": [
    {
      "type": "OxoG",
      "givScore": 2.0,
      "strandBiasPhred": 44.50671453211897,
      "isArtifact": true
    }
  ]
}
```

Only the first candidate is flagged (SOR 6.09 above the GATK threshold of 3); the balanced second candidate is OxoG-class but not flagged, so it is not reported. The result therefore holds one call, not one per input.

## Performance

- **Time Complexity:** O(n) classifications
- **Space Complexity:** O(n)

## References

- Chen, L. et al. (2017). DNA damage is a pervasive cause of sequencing errors, directly confounding variant identification. *Science* 355(6326):752-756.
- Broad Institute GATK, `StrandOddsRatio.calculateSOR`.

## See Also

- [classify_artifact](classify_artifact.md), [filter_artifacts](filter_artifacts.md), [giv_score](giv_score.md)
