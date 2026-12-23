# build_fragment_size_profile

Smoothed mutant and wild-type cfDNA fragment-length distributions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `build_fragment_size_profile` |
| **Title** | Oncology — Build Fragment-Size Profile |
| **Method ID** | `OncologyAnalyzer.BuildFragmentSizeProfile` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.BuildFragmentSizeProfile` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Builds the two length distributions the size-weighted INVAR statistic needs. The observed counts are smoothed with a Gaussian kernel: by default the bandwidth is `bandwidthAdjust` times R's `bw.nrd0` of the distinct lengths, with `bandwidthAdjust` at the INVAR2 default of 0.03; an explicit `bandwidth` overrides that.

Probabilities are reported for the size window only (default 60 to 300 bp, the INVAR2 window). A length that carries no probability in the profile is read as the uniform 1 / (maxLength - minLength + 1) by the consumers of the profile.

The dictionaries are keyed by fragment length in base pairs; JSON object keys are strings.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.BuildFragmentSizeProfile`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.BuildFragmentSizeProfile`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S018 / D018 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutantCounts` | object | Yes | Molecule counts per fragment length (bp) for tumour-derived (mutant) reads; counts are >= 0. |
| `normalCounts` | object | Yes | Molecule counts per fragment length (bp) for wild-type (normal) reads; counts are >= 0. |
| `bandwidth` | number | No | Explicit Gaussian-kernel bandwidth in bp (> 0), or omit for bandwidthAdjust x bw.nrd0 of the distinct lengths. |
| `bandwidthAdjust` | number | No | Multiplier of the automatic bandwidth (> 0); library default 0.03. |
| `minLength` | integer | No | Minimum fragment length of the size window in bp; library default 60. |
| `maxLength` | integer | No | Maximum fragment length of the size window in bp (>= minLength); library default 300. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `minLength` | integer | Minimum fragment length of the size window. |
| `maxLength` | integer | Maximum fragment length of the size window. |
| `mutantProbabilities` | object | Fragment length to probability for tumour-derived molecules. |
| `normalProbabilities` | object | Fragment length to probability for wild-type molecules. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A fragment-length count is negative, or a length is negative. |
| 1001 | The bandwidth or the bandwidth multiplier is not positive, or the window maximum is below its minimum. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Two observed lengths smoothed over a narrow window

**User Prompt:**
> Build a size profile from one 100 bp and one 200 bp molecule in each class, over 99-101 bp.

**Expected Tool Call:**

```json
{
  "tool": "build_fragment_size_profile",
  "arguments": {
    "mutantCounts": {
      "100": 1,
      "200": 1
    },
    "normalCounts": {
      "100": 1,
      "200": 1
    },
    "bandwidth": 0.5,
    "minLength": 99,
    "maxLength": 101
  }
}
```

**Response:**

```json
{
  "minLength": 99,
  "maxLength": 101,
  "mutantProbabilities": {
    "99": 0.07867102840907997,
    "100": 0.3413051052268021,
    "101": 0.07867102840907987
  },
  "normalProbabilities": {
    "99": 0.07867102840907997,
    "100": 0.3413051052268021,
    "101": 0.07867102840907987
  }
}
```

TestSpec D018 (ONCO-MRD-001 M18): the kernel puts most of the mass of the 100 bp molecule on 100 bp and spreads a little to each neighbour; the 200 bp molecule falls outside the window and contributes almost nothing. The two classes have the same counts here, so the two profiles coincide.

## Performance

- **Time Complexity:** O(distinct lengths x window)
- **Space Complexity:** O(window)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_invar_signal_with_size](estimate_invar_signal_with_size.md)
- [score_invar_control](score_invar_control.md)
