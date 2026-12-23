# estimate_tumor_purity_from_estimate_score

Absolute tumour purity from an ESTIMATE score by the published cosine transform (guarded).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_tumor_purity_from_estimate_score` |
| **Tool Title** | Oncology — Tumour Purity from ESTIMATE Score |
| **Method ID** | `ImmuneAnalyzer.EstimateTumorPurity` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateTumorPurityFromEstimateScore` |
| **Backing Unit** | ONCO-IMMUNE-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |
| **Guarded** | Yes - ONCO-IMMUNE-001 (structured limitation error under Strict) |

## Description

`purity = cos(0.6049872018 + 0.0001467884 * estimateScore)`, the transform published with ESTIMATE and used by `tidyestimate`. It maps the unbounded ESTIMATE score onto a purity in `(0, 1]`; once the cosine argument passes `pi/2` the cosine turns negative, which the reference implementation reports as `NA` and this tool reports as JSON `null` (INV-7).

The calibration is the decisive caveat: it was fitted on Affymetrix array data matched to ABSOLUTE purity calls, so applying it to RNA-seq or any other scale is outside its domain. That is why the branch is guarded - see the limitation error below.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [ImmuneAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs) (`ImmuneAnalyzer.EstimateTumorPurity`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.EstimateTumorPurityFromEstimateScore`)
- Algorithm doc: [Immune_Infiltration_Estimation.md](../../../algorithms/Oncology/Immune_Infiltration_Estimation.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-IMMUNE-001-Evidence.md](../../../Evidence/ONCO-IMMUNE-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-IMMUNE-001.md](../../../../tests/TestSpecs/ONCO-IMMUNE-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `estimateScore` | number | Yes | — | The ESTIMATE score, i.e. the sum of the immune and stromal enrichment scores (finite). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `purity` | number \| null | Absolute tumour purity `cos(0.6049872018 + 0.0001467884 * score)`; null when the cosine is negative, which the reference implementation reports as NA. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `estimateScore` is not finite ("A finite value is required"). |
| limitation | Structured limitation error ONCO-IMMUNE-001 under the server's default Strict mode - see below. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Limitation Error (guarded unit ONCO-IMMUNE-001)

This tool stands on a **guarded branch** of ONCO-IMMUNE-001. The server starts in
`LimitationMode.Strict` (`LimitationPolicyBootstrap`), in which the library's `LimitationPolicy.Enforce`
raises `SeqeronLimitationException` instead of returning a number. The server's call-tool filter
(`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`, `LimitationResult`) turns that exception into a **tool
execution error** - `isError: true` - carrying the catalogue of the limitation both as
`structuredContent.error` and, for backwards compatibility, as the same JSON in the text content:

```json
{
  "isError": true,
  "structuredContent": {
    "error": {
      "code": "limitation",
      "limitationId": "ONCO-IMMUNE-001",
      "category": "DataBlocked",
      "branch": "immune-cell deconvolution / ESTIMATE purity (no CIBERSORT-LM22 parity)",
      "minimumMode": "Moderate",
      "effectiveMode": "Strict",
      "summary": "<LimitationCatalog.Get(id).Summary>",
      "relatedTo": "<why the branch is limited>",
      "workaround": "<what to do instead>",
      "reportPath": "docs/Validation/reports/ONCO-IMMUNE-001.md",
      "stop": true,
      "researchGrade": "research-grade, alpha, not for clinical or diagnostic use"
    }
  }
}
```

`minimumMode` is `Moderate`, so the numeric result is available only when a **human operator** launches the
server with `SEQERON_LIMITATION_MODE=moderate` or `=permissive`. No tool parameter can change the mode
(MCP-ONCO-001 TestSpec INV-9 / M14); `stop: true` is the stop signal for the caller.

## Examples

### Example 1: Score 0 -> purity 0.8225

**User Prompt:**
> What tumour purity does an ESTIMATE score of 0 correspond to?

**Expected Tool Call:**

```json
{
  "tool": "estimate_tumor_purity_from_estimate_score",
  "arguments": {
    "estimateScore": 0
  }
}
```

**Response:**

```json
{
  "purity": 0.8225093766958238
}
```

`cos(0.6049872018) = 0.8225093766958238` (MCP-ONCO-001 TestSpec, guarded-tool value table D081; Yoshihara et al. 2013 / tidyestimate). **Under the server's default Strict mode this call returns the limitation error instead of this number**; a human operator must start the server with `SEQERON_LIMITATION_MODE=moderate` for the numeric answer.

### Example 2: Score outside the calibrated domain -> null

**User Prompt:**
> And an ESTIMATE score of 7000?

**Expected Tool Call:**

```json
{
  "tool": "estimate_tumor_purity_from_estimate_score",
  "arguments": {
    "estimateScore": 7000
  }
}
```

**Response:**

```json
{
  "purity": null
}
```

At 7000 the cosine argument passes `pi/2` and the cosine is negative; the reference implementation reports `NA`, so the tool reports JSON `null` (same Evidence row: 2000 -> 0.622734183008311, 4000 -> 0.36967156815819274, 6000 -> 0.08497612331129345, 7000 -> null).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Yoshihara, K. et al. (2013). Inferring tumour purity and stromal and immune cell admixture from expression data. *Nature Communications* 4:2612 (ESTIMATE).
- tidyestimate (R port of ESTIMATE) - the `NA` rule for a negative cosine.

## See Also

[estimate_immune_infiltration](estimate_immune_infiltration.md), [deconvolute_immune_cells](deconvolute_immune_cells.md)
