# classify_artifact

Classify a substitution as FFPE deamination, OxoG or none, with its evidence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_artifact` |
| **Title** | Oncology — Classify Sequencing Artifact |
| **Method ID** | `OncologyAnalyzer.ClassifyArtifact` |
| **Binding** | `OncologyTools.ClassifyArtifact` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Reports the substitution class of the candidate — C>T / G>A is FFPE cytosine deamination (Do and Dobrovic 2015), G>T / C>A is 8-oxoguanine damage (Chen et al. 2017), everything else is `None` — together with the GIV ratio and the FisherStrand score behind it. TestSpec D036 pins C>T to `FfpeDeamination` and G>T to `OxoG`.

> **Default decision rule.** This tool binds the single-argument library overload, which uses `ArtifactFilterOptions` with `Mode = EvidenceBased`: `type` reports the substitution class, but `isArtifact` is decided by the GATK hard filters FS > 60 or SOR > 3 (and, with learned priors, the read-orientation posterior) — not by the substitution class and not by the GIV threshold of 1.5, which belongs to the opt-in `SubstitutionClassScreen` mode that the MCP surface does not expose.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.ClassifyArtifact`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.ClassifyArtifact`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S036 / D036)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `observation` | object | Yes | The candidate substitution with its strand-resolved and read-resolved counts. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `type` | string | Artifact type name: None, FfpeDeamination or OxoG. |
| `givScore` | number \| null | Global imbalance value read1 / read2; null when not finite. |
| `strandBiasPhred` | number \| null | GATK FisherStrand FS in Phred units; null when not finite. |
| `isArtifact` | boolean | Whether the evidence crosses the damage thresholds. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null observation; a reference or alternate allele that is not a single A, C, G or T; a negative read count. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: C>T, the FFPE deamination class (TestSpec D036)

**User Prompt:**
> Is this C>T call an FFPE artifact?

**Expected Tool Call:**

```json
{
  "tool": "classify_artifact",
  "arguments": {
    "observation": {
      "referenceAllele": "C",
      "alternateAllele": "T",
      "refForward": 20,
      "refReverse": 20,
      "altForward": 10,
      "altReverse": 10,
      "altReadsR1": 10,
      "altReadsR2": 10
    }
  }
}
```

**Response:**

```json
{
  "type": "FfpeDeamination",
  "givScore": 1.0,
  "strandBiasPhred": 0.0,
  "isArtifact": false
}
```

The class is FFPE deamination (TestSpec D036), but the strand table is balanced (FS 0, SOR 0.69), so the evidence-based decision rule does not flag the call.

### Example 2: G>T with a read-1 excess and one-sided strand support (TestSpec D036)

**Expected Tool Call:**

```json
{
  "tool": "classify_artifact",
  "arguments": {
    "observation": {
      "referenceAllele": "G",
      "alternateAllele": "T",
      "refForward": 20,
      "refReverse": 20,
      "altForward": 20,
      "altReverse": 0,
      "altReadsR1": 20,
      "altReadsR2": 10
    }
  }
}
```

**Response:**

```json
{
  "type": "OxoG",
  "givScore": 2.0,
  "strandBiasPhred": 44.50671453211897,
  "isArtifact": true
}
```

The class is OxoG and the GIV of 2.0 is above the damaged-library threshold; `isArtifact` is true here because the SOR of 6.09 exceeds the GATK threshold of 3, not because of the GIV.

## Performance

- **Time Complexity:** O(min(rows, columns)) for the Fisher test
- **Space Complexity:** O(1)

## References

- Do, H. and Dobrovic, A. (2015). Sequence artifacts in DNA from formalin-fixed tissues. *Clinical Chemistry* 61(1):64-71.
- Chen, L. et al. (2017). DNA damage is a pervasive cause of sequencing errors, directly confounding variant identification. *Science* 355(6326):752-756.
- Broad Institute GATK, `FisherStrand` / `StrandBiasTest` annotation.
- Broad Institute GATK, `StrandOddsRatio.calculateSOR`.

## See Also

- [giv_score](giv_score.md), [strand_bias](strand_bias.md), [strand_odds_ratio](strand_odds_ratio.md), [detect_oxog_artifacts](detect_oxog_artifacts.md), [filter_artifacts](filter_artifacts.md)
