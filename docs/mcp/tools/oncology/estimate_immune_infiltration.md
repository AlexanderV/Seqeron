# estimate_immune_infiltration

ESTIMATE immune and stromal infiltration of a tumour expression profile, with the ESTIMATE purity transform.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_immune_infiltration` |
| **Tool Title** | Oncology — Estimate Immune Infiltration |
| **Method ID** | `ImmuneAnalyzer.EstimateInfiltration` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateImmuneInfiltration` |
| **Backing Unit** | ONCO-IMMUNE-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Scores the sample against the two ESTIMATE gene signatures by single-sample GSEA: `immuneScore` for the immune signature, `stromalScore` for the stromal one, their sum as `estimateScore`, and `tumorPurity` as the published cosine transform of that sum. The number of signature genes actually present in the profile is reported per signature, so a profile that overlaps the signatures poorly is visible rather than silent; an empty profile overlaps nothing and both scores are 0.

`immuneGenes` and `stromalGenes` replace the bundled signatures when given - pass the gene symbols to score. Omit them for the bundled 141-gene ESTIMATE immune signature and the bundled ESTIMATE stromal signature.

**Scope notice (finding F-1, open question OQ-6).** `tumorPurity` is produced by the very ESTIMATE-to-ABSOLUTE cosine transform that [`estimate_tumor_purity_from_estimate_score`](estimate_tumor_purity_from_estimate_score.md) guards under ONCO-IMMUNE-001, but `EstimateInfiltration` carries no `LimitationPolicy.Enforce` call, so this tool returns the number even in Strict mode. MCP-ONCO-001 Evidence records this as a library-level finding; until it is fixed, treat `tumorPurity` here as carrying the full ONCO-IMMUNE-001 caveat - the transform is calibrated on Affymetrix arrays matched to ABSOLUTE calls and is not transferable to other platforms or scales.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [ImmuneAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs) (`ImmuneAnalyzer.EstimateInfiltration`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.EstimateImmuneInfiltration`)
- Algorithm doc: [Immune_Infiltration_Estimation.md](../../../algorithms/Oncology/Immune_Infiltration_Estimation.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-IMMUNE-001-Evidence.md](../../../Evidence/ONCO-IMMUNE-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-IMMUNE-001.md](../../../../tests/TestSpecs/ONCO-IMMUNE-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `expressionProfile` | object | Yes | — | The sample's expression value per gene, keyed by gene symbol; an empty profile overlaps no signature and scores 0. |
| `immuneGenes` | string[] | No | — | Optional replacement immune signature: the gene symbols to score. Omit for the bundled 141-gene ESTIMATE immune signature. |
| `stromalGenes` | string[] | No | — | Optional replacement stromal signature: the gene symbols to score. Omit for the bundled ESTIMATE stromal signature. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `immuneScore` | number \| null | ssGSEA score of the immune signature; null when not finite. |
| `stromalScore` | number \| null | ssGSEA score of the stromal signature; null when not finite. |
| `estimateScore` | number \| null | Sum of the immune and stromal scores; null when not finite. |
| `tumorPurity` | number \| null | The ESTIMATE cosine transform of the score; null outside the calibrated domain. Carries the ONCO-IMMUNE-001 caveat (finding F-1). |
| `overlappingImmuneGenes` | integer | Immune-signature genes present in the profile. |
| `overlappingStromalGenes` | integer | Stromal-signature genes present in the profile. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `expressionProfile` is null, or a gene key / signature symbol is empty or whitespace ("A non-empty symbol is required."). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Empty profile -> zero scores

**User Prompt:**
> What does ESTIMATE report for an empty expression profile?

**Expected Tool Call:**

```json
{
  "tool": "estimate_immune_infiltration",
  "arguments": {
    "expressionProfile": {}
  }
}
```

**Response:**

```json
{
  "immuneScore": 0.0,
  "stromalScore": 0.0,
  "estimateScore": 0.0,
  "tumorPurity": 0.8225093766958238,
  "overlappingImmuneGenes": 0,
  "overlappingStromalGenes": 0
}
```

No gene overlaps either signature, so both enrichment scores and their sum are 0; the purity transform of a score of 0 is `cos(0.6049872018) = 0.8225093766958238` (TestSpec MCP-ONCO-001 D082 and the guarded-tool value table; tests/TestSpecs/ONCO-IMMUNE-001.md M1). The purity number is exactly the one F-1 notes reaches the model unguarded.

## Performance

- **Time Complexity:** O(g log g) for the single-sample GSEA ranking over g profiled genes
- **Space Complexity:** O(g)

## References

- Yoshihara, K. et al. (2013). Inferring tumour purity and stromal and immune cell admixture from expression data. *Nature Communications* 4:2612 (ESTIMATE).

## See Also

[estimate_tumor_purity_from_estimate_score](estimate_tumor_purity_from_estimate_score.md), [deconvolute_immune_cells](deconvolute_immune_cells.md), [bundled_abis_signature_matrix](bundled_abis_signature_matrix.md)
