# deconvolute_immune_cells

Immune-cell composition of a bulk expression profile against the bundled ABIS-Seq matrix or a caller's (guarded).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `deconvolute_immune_cells` |
| **Tool Title** | Oncology — Deconvolute Immune Cells |
| **Method ID** | `ImmuneAnalyzer.DeconvoluteImmuneCells` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DeconvoluteImmuneCells` |
| **Backing Unit** | ONCO-IMMUNE-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |
| **Guarded** | Yes - ONCO-IMMUNE-001 (structured limitation error under Strict) |

## Description

Solves the linear mixture model `m = B f` (Abbas et al. 2009) for the cell fractions `f` of a bulk profile `m` against a signature matrix `B`: support-vector deconvolution with the negative fractions clipped to zero and the remainder normalised to sum to 1, as in CIBERSORT. The result reports the Pearson correlation and the RMSE of the reconstructed mixture, and the number of signature genes that overlap the profile at all - a profile that overlaps nothing yields all-zero fractions with `overlappingGenes = 0` rather than an error.

`signatureMatrix` replaces the reference (cell type -> gene -> expression). Omitted, the bundled ABIS-Seq matrix is used: 17 immune cell types over 1296 genes, available in full from [`bundled_abis_signature_matrix`](bundled_abis_signature_matrix.md). **It is not CIBERSORT's LM22 matrix**, which Stanford distributes under a no-redistribution licence, so the fractions are not interchangeable with CIBERSORT output. That is the guarded branch - see below.

`maxIterations` caps the solver (library default 1000).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [ImmuneAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs) (`ImmuneAnalyzer.DeconvoluteImmuneCells`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.DeconvoluteImmuneCells`)
- Algorithm doc: [Immune_Infiltration_Estimation.md](../../../algorithms/Oncology/Immune_Infiltration_Estimation.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-IMMUNE-001-Evidence.md](../../../Evidence/ONCO-IMMUNE-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-IMMUNE-001.md](../../../../tests/TestSpecs/ONCO-IMMUNE-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `expressionProfile` | object | Yes | — | The bulk mixture's expression value per gene, keyed by gene symbol; values must be finite. |
| `signatureMatrix` | object | No | — | Optional replacement signature matrix: cell type to gene to expression. Omit for the bundled ABIS-Seq matrix. |
| `maxIterations` | integer | No | 1000 | Maximum solver iterations (>= 1); library default 1000. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `cellFractions` | object | Fraction of every cell type, keyed by cell type, normalised to sum to 1. |
| `correlation` | number \| null | Pearson correlation of the reconstructed mixture; null when not finite. |
| `rmse` | number \| null | Root-mean-square error of the reconstruction; null when not finite. |
| `overlappingGenes` | integer | Signature genes present in the expression profile. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `expressionProfile` is null, or a gene key / cell-type key is empty or whitespace. |
| 1001 | A signature profile is null, a value is not finite, or `maxIterations < 1`. |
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

### Example 1: Pure population against a caller-supplied matrix

**User Prompt:**
> Deconvolute this profile, which is exactly the TypeA column of my signature matrix.

**Expected Tool Call:**

```json
{
  "tool": "deconvolute_immune_cells",
  "arguments": {
    "expressionProfile": {
      "a1": 10,
      "a2": 8,
      "a3": 6
    },
    "signatureMatrix": {
      "TypeA": {
        "a1": 10,
        "a2": 8,
        "a3": 6
      },
      "TypeB": {
        "b1": 9,
        "b2": 7,
        "b3": 5
      }
    }
  }
}
```

**Response:**

```json
{
  "cellFractions": {
    "TypeA": 1.0,
    "TypeB": 0.0
  },
  "correlation": 1.0,
  "rmse": 0.0,
  "overlappingGenes": 3
}
```

The markers `a1`-`a3` appear only in the TypeA column, so the only zero-residual solution of `m = B f` is `f_TypeA = 1` and the rest 0 (ONCO-IMMUNE-001 M5 / Datasets 1-2, Abbas et al. 2009 linear identity; TestSpec MCP-ONCO-001 D161 - "pure population -> 1.0"). **Under the server's default Strict mode this call returns the limitation error instead**; the 50:50 companion row of the same Evidence set gives 0.5 / 0.5.

## Performance

- **Time Complexity:** O(iterations x cellTypes x overlappingGenes)
- **Space Complexity:** O(cellTypes x overlappingGenes)

## References

- Monaco, G. et al. (2019). RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types. *Cell Reports* 26(6):1627-1640 (ABIS-Seq, Table S5).
- Newman, A. M. et al. (2015). Robust enumeration of cell subsets from tissue expression profiles. *Nature Methods* 12(5):453-457 (CIBERSORT, nu-SVR).
- Abbas, A. R. et al. (2009). Deconvolution of blood microarray data identifies cellular activation patterns in systemic lupus erythematosus. *PLoS ONE* 4(7):e6098 (linear mixture model m = B f).

## See Also

[deconvolute_immune_cells_nusvr](deconvolute_immune_cells_nusvr.md), [bundled_abis_signature_matrix](bundled_abis_signature_matrix.md), [estimate_immune_infiltration](estimate_immune_infiltration.md)
