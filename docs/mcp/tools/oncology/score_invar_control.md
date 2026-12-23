# score_invar_control

INVAR scores of a control sample and its bootstrap resamples.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `score_invar_control` |
| **Title** | Oncology — Score INVAR Control |
| **Method ID** | `OncologyAnalyzer.ScoreInvarControl` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ScoreInvarControl` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Scores a control sample the way INVAR2 builds its null distribution: the sample's own score first, then bootstrap resamples of its molecules up to `iterations` scores in total. The resulting scores are what `calibrate_invar_detection_threshold` consumes.

Resampling is pseudo-random but seeded (`seed`, default 0), so a run is reproducible - the determinism rule of this server (Evidence D-5). `sizeProfile` is optional: omit it for the size-unweighted statistic.

Each score comes with the informative reads behind it and whether the resample carried any mutant read.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.ScoreInvarControl`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.ScoreInvarControl`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S170 / D170 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `molecules` | array | Yes | Per-molecule observations of the tracked loci; at least one must carry a tumour allele fraction above 0. |
| `sizeProfile` | object | No | Optional mutant and wild-type fragment-size profile; omit for the size-unweighted statistic. |
| `onlyWeighMutants` | boolean | No | true weights only mutant molecules by size (INVAR2 --only-weigh-mutants); library default false. |
| `iterations` | integer | No | Number of reported scores, the sample's own included (>= 1); library default 10. |
| `seed` | integer | No | Seed of the bootstrap resampling; library default 0. The same seed gives the same scores. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | array | The sample's own score first, then the bootstrap resamples; `iterations` entries in all. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No molecule carries a tumour allele fraction above 0, or a fragment length lies outside the profile's window. |
| 1001 | The iteration count is below 1. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: The sample's own score, size-weighted

**User Prompt:**
> Score this control sample once with the size-weighted statistic.

**Expected Tool Call:**

```json
{
  "tool": "score_invar_control",
  "arguments": {
    "molecules": [
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": false,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      }
    ],
    "sizeProfile": {
      "minLength": 60,
      "maxLength": 300,
      "mutantProbabilities": {
        "120": 0.8,
        "170": 0.2
      },
      "normalProbabilities": {
        "120": 0.2,
        "170": 0.8
      }
    },
    "iterations": 1,
    "seed": 7
  }
}
```

**Response:**

```json
{
  "scores": [
    {
      "score": 0.19691792427890675,
      "mutantReadsPresent": true,
      "informativeReads": 200
    }
  ]
}
```

TestSpec D170 (ONCO-MRD-001 M39): with one iteration only the sample's own score is reported, and it is the size-weighted likelihood ratio of [estimate_invar_signal_with_size](estimate_invar_signal_with_size.md) over the same 200 molecules. Raising `iterations` appends seeded bootstrap resamples.

## Performance

- **Time Complexity:** O(iterations x molecules)
- **Space Complexity:** O(molecules)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [calibrate_invar_detection_threshold](calibrate_invar_detection_threshold.md)
- [estimate_invar_signal_with_size](estimate_invar_signal_with_size.md)
- [exclude_sample_mutant_molecules](exclude_sample_mutant_molecules.md)
