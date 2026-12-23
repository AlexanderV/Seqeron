# bundled_abis_signature_matrix

The ABIS-Seq immune signature matrix bundled with the library: 17 cell types over 1296 genes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `bundled_abis_signature_matrix` |
| **Tool Title** | Oncology — Bundled ABIS Signature Matrix |
| **Method ID** | `ImmuneAnalyzer.LoadBundledAbisSignatureMatrix` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.BundledAbisSignatureMatrix` |
| **Backing Unit** | ONCO-IMMUNE-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Returns the reference matrix that [`deconvolute_immune_cells`](deconvolute_immune_cells.md) and [`deconvolute_immune_cells_nusvr`](deconvolute_immune_cells_nusvr.md) use when no `signatureMatrix` is supplied: the ABIS-Seq matrix of Monaco et al. 2019, Table S5, keyed cell type -> gene -> expression.

**Scope notice.** This is the ABIS reference, **not** CIBERSORT's LM22 matrix, which Stanford distributes under a no-redistribution licence; fractions derived from it are not interchangeable with CIBERSORT output (ONCO-IMMUNE-001). The call itself is **not** guarded - it returns published reference data, not a derived number - so it succeeds in Strict mode.

The payload is large (17 x 1296 entries); fetch it only when the matrix itself is wanted, and pass a trimmed `signatureMatrix` to the deconvolution tools when a subset suffices.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [ImmuneAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs) (`ImmuneAnalyzer.LoadBundledAbisSignatureMatrix`)
- MCP binding: [OncologyTools.ExpressionImmune.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ExpressionImmune.cs) (`OncologyTools.BundledAbisSignatureMatrix`)
- Algorithm doc: [Immune_Infiltration_Estimation.md](../../../algorithms/Oncology/Immune_Infiltration_Estimation.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-IMMUNE-001-Evidence.md](../../../Evidence/ONCO-IMMUNE-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-IMMUNE-001.md](../../../../tests/TestSpecs/ONCO-IMMUNE-001.md)

## Input Schema

This tool takes no parameters.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `matrix` | object | The bundled ABIS-Seq signature matrix: cell type -> gene -> expression (17 x 1296). |

## Errors

| Code | Message |
|------|---------|
| 1001 | None - the tool takes no input. A missing or malformed bundled resource would be a server fault, not a tool execution error. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Fetch the bundled matrix

**User Prompt:**
> Show me the ABIS signature matrix the deconvolution uses.

**Expected Tool Call:**

```json
{
  "tool": "bundled_abis_signature_matrix",
  "arguments": {}
}
```

**Response:**

```json
{
  "matrix": {
    "Monocytes C": {
      "S1PR3": 45.7207350056025
    }
  }
}
```

**Abridged.** The real result carries all 17 cell types and 1296 genes; the single entry shown is the value pinned in TestSpec MCP-ONCO-001 D020 (`S1PR3` / `Monocytes C` = 45.720735005602499, Monaco et al. 2019 Table S5).

## Performance

- **Time Complexity:** O(cellTypes x genes) to materialise the bundled table
- **Space Complexity:** O(cellTypes x genes)

## References

- Monaco, G. et al. (2019). RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types. *Cell Reports* 26(6):1627-1640 (ABIS-Seq, Table S5).
- Newman, A. M. et al. (2015). Robust enumeration of cell subsets from tissue expression profiles. *Nature Methods* 12(5):453-457 (CIBERSORT, nu-SVR).

## See Also

[deconvolute_immune_cells](deconvolute_immune_cells.md), [deconvolute_immune_cells_nusvr](deconvolute_immune_cells_nusvr.md)
