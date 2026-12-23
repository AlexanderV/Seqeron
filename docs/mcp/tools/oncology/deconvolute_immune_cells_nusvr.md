# deconvolute_immune_cells_nusvr

Immune-cell composition by nu-support-vector regression over a grid of nu values (guarded).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `deconvolute_immune_cells_nusvr` |
| **Tool Title** | Oncology — Deconvolute Immune Cells (nu-SVR) |
| **Method ID** | `ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DeconvoluteImmuneCellsNuSvr` |
| **Backing Unit** | ONCO-IMMUNE-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |
| **Guarded** | Yes - ONCO-IMMUNE-001 (structured limitation error under Strict) |

## Description

The CIBERSORT procedure proper: the linear mixture `m = B f` is fitted by nu-support-vector regression (Scholkopf et al. 2000) once per `nu` of a grid, and the fit with the lowest RMSE is kept; `bestNu` reports which one won. As in CIBERSORT the negative coefficients are clipped to zero and the remainder is normalised to sum to 1. A profile that overlaps no signature gene yields all-zero fractions with the sentinel `bestNu = 0` and `overlappingGenes = 0`.

`nuValues` replaces the grid (each value in `(0, 1]`); omitted, the library grid 0.25, 0.5, 0.75 of CIBERSORT is used. `signatureMatrix` replaces the reference; omitted, the bundled ABIS-Seq matrix is used - **not** CIBERSORT's LM22, which is the guarded branch documented below.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [ImmuneAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs) (`ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.DeconvoluteImmuneCellsNuSvr`)
- Algorithm doc: [Immune_Infiltration_Estimation.md](../../../algorithms/Oncology/Immune_Infiltration_Estimation.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-IMMUNE-001-Evidence.md](../../../Evidence/ONCO-IMMUNE-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-IMMUNE-001.md](../../../../tests/TestSpecs/ONCO-IMMUNE-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `expressionProfile` | object | Yes | — | The bulk mixture's expression value per gene, keyed by gene symbol; values must be finite. |
| `signatureMatrix` | object | No | — | Optional replacement signature matrix: cell type to gene to expression. Omit for the bundled ABIS-Seq matrix. |
| `nuValues` | number[] | No | — | Optional replacement nu grid, each value in (0, 1]. Omit for the library grid 0.25, 0.5, 0.75 (CIBERSORT). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `cellFractions` | object | Fraction of every cell type, keyed by cell type, normalised to sum to 1. |
| `bestNu` | number \| null | The nu with the lowest RMSE; the sentinel 0 when no fit was attempted; null when not finite. |
| `correlation` | number \| null | Pearson correlation of the reconstructed mixture; null when not finite. |
| `rmse` | number \| null | Root-mean-square error of the reconstruction; null when not finite. |
| `overlappingGenes` | integer | Signature genes present in the expression profile. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `expressionProfile` is null, or a gene key / cell-type key is empty or whitespace. |
| 1001 | A signature profile is null, a value is not finite, or a `nuValues` entry is outside (0, 1]. |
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

### Example 1: scikit-learn NuSVR reference mixture (nu = 0.75)

**User Prompt:**
> Deconvolute this three-cell-type mixture with nu-SVR.

**Expected Tool Call:**

```json
{
  "tool": "deconvolute_immune_cells_nusvr",
  "arguments": {
    "expressionProfile": {
      "a1": 5.0,
      "a2": 4.0,
      "a3": 3.0,
      "b1": 1.8,
      "b2": 1.4,
      "b3": 1.0,
      "c1": 3.3,
      "c2": 1.2,
      "c3": 2.4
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
      },
      "TypeC": {
        "c1": 11,
        "c2": 4,
        "c3": 8
      }
    }
  }
}
```

**Response:**

```json
{
  "cellFractions": {
    "TypeA": 0.508497,
    "TypeB": 0.179491,
    "TypeC": 0.312012
  },
  "bestNu": 0.75,
  "correlation": 1.0,
  "rmse": 0.0,
  "overlappingGenes": 9
}
```

The mixture is the planted combination 0.5 TypeA + 0.2 TypeB + 0.3 TypeC of the three disjoint marker sets. `bestNu` and the three fractions are the **scikit-learn 1.6.1 `NuSVR(kernel='linear', C=1.0)` reference values** of ONCO-IMMUNE-001 (TestSpec MCP-ONCO-001 D162/D163, agreement < 2e-3); `correlation` and `rmse` are the library's reconstruction diagnostics for that near-exact fit, shown rounded and **not** part of the pinned reference row. **Under the server's default Strict mode this call returns the limitation error instead of these numbers.**

## Performance

- **Time Complexity:** O(|nuValues| x solver cost) - the whole grid is fitted and the best kept
- **Space Complexity:** O(cellTypes x overlappingGenes)

## References

- Newman, A. M. et al. (2015). Robust enumeration of cell subsets from tissue expression profiles. *Nature Methods* 12(5):453-457 (CIBERSORT, nu-SVR).
- Scholkopf, B. et al. (2000). New support vector algorithms. *Neural Computation* 12(5):1207-1245 (nu-SVR).
- Monaco, G. et al. (2019). RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types. *Cell Reports* 26(6):1627-1640 (ABIS-Seq, Table S5).

## See Also

[deconvolute_immune_cells](deconvolute_immune_cells.md), [bundled_abis_signature_matrix](bundled_abis_signature_matrix.md), [estimate_immune_infiltration](estimate_immune_infiltration.md)
