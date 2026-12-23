# passes_both_strands_filter

INVAR both-strands filter: mutant support must appear on both strands.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `passes_both_strands_filter` |
| **Title** | Oncology — Both-Strands Filter |
| **Method ID** | `OncologyAnalyzer.PassesBothStrandsFilter` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.PassesBothStrandsFilter` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Tests the strand balance of the mutant support. Damage- and chemistry-induced artefacts (oxidation, deamination) appear on one strand only, so a locus whose mutant reads are all forward or all reverse is rejected.

A locus with no mutant read at all has nothing to be biased, so it passes - the filter removes artefacts, it does not call signal.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.PassesBothStrandsFilter`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.PassesBothStrandsFilter`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S160 / D160 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `altForwardReads` | integer | Yes | Mutant reads on the forward strand (>= 0). |
| `altReverseReads` | integer | Yes | Mutant reads on the reverse strand (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `passesFilter` | boolean | INVAR BOTH_STRANDS.PASS verdict. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A count cannot be negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Support on both strands

**User Prompt:**
> Does a locus with 3 forward and 2 reverse mutant reads pass the both-strands filter?

**Expected Tool Call:**

```json
{
  "tool": "passes_both_strands_filter",
  "arguments": {
    "altForwardReads": 3,
    "altReverseReads": 2
  }
}
```

**Response:**

```json
{
  "passesFilter": true
}
```

TestSpec D160 (ONCO-MRD-001 M26).

### Example 2: Forward-only support

**Expected Tool Call:**

```json
{
  "tool": "passes_both_strands_filter",
  "arguments": {
    "altForwardReads": 3,
    "altReverseReads": 0
  }
}
```

**Response:**

```json
{
  "passesFilter": false
}
```

TestSpec D160 (ONCO-MRD-001 M27): one-sided support is an artefact signature.

### Example 3: No mutant read at all

**Expected Tool Call:**

```json
{
  "tool": "passes_both_strands_filter",
  "arguments": {
    "altForwardReads": 0,
    "altReverseReads": 0
  }
}
```

**Response:**

```json
{
  "passesFilter": true
}
```

TestSpec D160 (ONCO-MRD-001 B1): nothing to be strand-biased.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_locus_background](estimate_locus_background.md)
- [estimate_context_backgrounds](estimate_context_backgrounds.md)
