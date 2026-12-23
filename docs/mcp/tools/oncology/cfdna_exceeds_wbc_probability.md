# cfdna_exceeds_wbc_probability

Posterior probability that a variant's plasma allele fraction exceeds the blood's.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `cfdna_exceeds_wbc_probability` |
| **Title** | Oncology — cfDNA Exceeds WBC Probability |
| **Method ID** | `OncologyAnalyzer.CfDnaExceedsWbcProbability` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CfdnaExceedsWbcProbability` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The joint-model statistic of the Razavi origin rule, exposed on its own: given the plasma and blood counts of one locus, the probability that the plasma allele fraction really exceeds the blood's by the preset fold factor.

A high probability means the plasma carries more of the variant than clonal haematopoiesis would explain, i.e. the variant is tumour-derived; a low one means the two samples cannot be separated.

`cfDnaOriginModel` selects the preset: `breast_prostate` (default, fold 1.9) or `lung` (fold 1.7).

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.CfdnaExceedsWbcProbability`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.CfDnaExceedsWbcProbability`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S033 / D033 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `cfDnaAltReads` | integer | Yes | Mutant reads in plasma (>= 0, <= cfDnaDepth). |
| `cfDnaDepth` | integer | Yes | Total covering reads in plasma (>= 0). |
| `wbcAltReads` | integer | Yes | Mutant reads in the matched white-blood-cell sample (>= 0, <= wbcDepth). |
| `wbcDepth` | integer | Yes | Total covering reads in the matched white-blood-cell sample (>= 0). |
| `cfDnaOriginModel` | string | No | Origin-model preset, case-insensitive: breast_prostate (library default, fold 1.9) or lung (fold 1.7). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `probability` | number | Posterior probability that the plasma allele fraction exceeds the blood's by the model's fold factor. |

## Errors

| Code | Message |
|------|---------|
| 1001 | There cannot be more mutant reads than covering reads, or a count is negative. |
| 1001 | Unknown cfDNA origin model; allowed names: breast_prostate, lung. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Plasma 20/4000 against blood 6/4000, lung preset

**User Prompt:**
> How likely is it that this variant is tumour-derived rather than clonal haematopoiesis? Lung cancer.

**Expected Tool Call:**

```json
{
  "tool": "cfdna_exceeds_wbc_probability",
  "arguments": {
    "cfDnaAltReads": 20,
    "cfDnaDepth": 4000,
    "wbcAltReads": 6,
    "wbcDepth": 4000,
    "cfDnaOriginModel": "lung"
  }
}
```

**Response:**

```json
{
  "probability": 0.920591872356
}
```

TestSpec D033 (ONCO-CHIP-001 R2): the lung preset uses a fold of 1.7; the default breast_prostate preset (fold 1.9) gives 0.8728 for the same counts.

### Example 2: A single plasma read

**Expected Tool Call:**

```json
{
  "tool": "cfdna_exceeds_wbc_probability",
  "arguments": {
    "cfDnaAltReads": 1,
    "cfDnaDepth": 300,
    "wbcAltReads": 0,
    "wbcDepth": 0
  }
}
```

**Response:**

```json
{
  "probability": 0.00350877193
}
```

TestSpec D033 (ONCO-CHIP-001 R2): one read in 300 with no blood coverage at all barely supports a plasma excess.

## Performance

- **Time Complexity:** O(cfDnaDepth)
- **Space Complexity:** O(1)

## References

- Razavi, P. et al. (2019). High-intensity sequencing reveals the sources of plasma circulating cell-free DNA variants. *Nature Medicine* 25(12):1928-1937.

## See Also

- [call_cfdna_variant_origin](call_cfdna_variant_origin.md)
- [call_variant_origin](call_variant_origin.md)
