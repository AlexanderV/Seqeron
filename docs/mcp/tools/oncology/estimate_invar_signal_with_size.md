# estimate_invar_signal_with_size

Size-weighted INVAR2 detection statistic from per-molecule observations.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_invar_signal_with_size` |
| **Title** | Oncology — Estimate INVAR Signal with Fragment Size |
| **Method ID** | `OncologyAnalyzer.EstimateInvarSignalWithSize` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateInvarSignalWithSize` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The per-molecule, size-aware form of `estimate_invar_signal`. Tumour-derived cfDNA is on average shorter than wild-type cfDNA, so the fragment length of each molecule is evidence in itself: the likelihood of every molecule is weighted by the mutant and wild-type probability of its length from the size profile.

`onlyWeighMutants` reproduces the INVAR2 `--only-weigh-mutants` option: wild-type molecules then take the uniform length probability and only mutant molecules are size-weighted.

Every fragment length must lie inside the profile's size window, and at least one molecule must carry a tumour allele fraction above 0.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.EstimateInvarSignalWithSize`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.EstimateInvarSignalWithSize`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S084 / D084 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `molecules` | array | Yes | Per-molecule observations of the tracked loci; at least one must carry a tumour allele fraction above 0, and every fragment length must lie inside the profile's size window. |
| `sizeProfile` | object | Yes | The mutant and wild-type fragment-size profile, e.g. the result of build_fragment_size_profile. |
| `detectionThreshold` | number | No | Minimum likelihood-ratio statistic for a detection (>= 0); library default 0. |
| `onlyWeighMutants` | boolean | No | true weights only mutant molecules by size and gives wild-type molecules the uniform length probability (INVAR2 --only-weigh-mutants); library default false. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `integratedMutantAlleleFractionV2` | number \| null | The IMAFv2 of the molecules, or null when it is undefined. |
| `estimatedTumorFraction` | number | Maximum-likelihood ctDNA fraction p-hat. |
| `likelihoodRatio` | number | Size-weighted generalised likelihood-ratio statistic. |
| `detected` | boolean | Whether the statistic reaches the detection threshold. |
| `locusCount` | integer | Molecules the estimate was computed from. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A fragment length lies outside the profile's size window. |
| 1001 | No molecule carries a tumour allele fraction above 0, or a background error rate is outside [0, 1). |
| 1001 | The detection threshold is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: 200 molecules against a short-mutant size profile

**User Prompt:**
> Score this sample with the size-weighted INVAR statistic.

**Expected Tool Call:**

```json
{
  "tool": "estimate_invar_signal_with_size",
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
    }
  }
}
```

**Response:**

```json
{
  "integratedMutantAlleleFractionV2": 0.145,
  "estimatedTumorFraction": 0.12042621132507245,
  "likelihoodRatio": 0.19691792427890276,
  "detected": true,
  "locusCount": 200
}
```

TestSpec D084 (ONCO-MRD-001 M20): 12 mutant molecules (10 at 120 bp, 2 at 170 bp) among 200, with the mutant class four times as likely as the wild-type class at 120 bp, give p-hat = 0.1204 and a size-weighted likelihood ratio of 0.1969.

## Performance

- **Time Complexity:** O(molecules x EM iterations)
- **Space Complexity:** O(molecules)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_invar_signal](estimate_invar_signal.md)
- [build_fragment_size_profile](build_fragment_size_profile.md)
- [score_invar_control](score_invar_control.md)
