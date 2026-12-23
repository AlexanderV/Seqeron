# mhcflurry_pseudosequence

The 37-residue MHC pseudosequence of an allele from the bundled MHCflurry 2.0 allele-sequence table.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `mhcflurry_pseudosequence` |
| **Tool Title** | Oncology — MHCflurry Pseudosequence |
| **Method ID** | `MhcflurryAffinityPredictor.GetPseudosequence` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.MhcflurryPseudosequence` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Looks the allele up in the bundled MHCflurry 2.0 `allele_sequences.csv` table and returns its 37-residue pseudosequence - the groove-contacting residues that let the pan-allele network generalise across alleles instead of keying on the allele name. It is the value that [`mhcflurry_predict_ic50`](mhcflurry_predict_ic50.md) derives internally when you pass an allele rather than a pseudosequence.

The lookup is by **exact key**: the name must be spelled as the bundled table keys it (`HLA-A*02:01`, not `HLA-A0201` or `A*02:01`). A name the table does not hold is reported as an input error with the library's own message - the binding translates the library's `KeyNotFoundException` into a `FormatException` so that it reaches the model through the server's input-error channel.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [MhcflurryAffinityPredictor.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/MhcflurryAffinityPredictor.cs) (`MhcflurryAffinityPredictor.GetPseudosequence`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.MhcflurryPseudosequence`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `allele` | string | Yes | — | MHCflurry allele name exactly as the bundled table keys it, e.g. HLA-A*02:01. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `pseudosequence` | string | The 37-residue MHCflurry pseudosequence of the allele. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `allele` is null, empty or whitespace ("A non-empty symbol is required."). |
| 1001 | The allele name is not in the bundled table (the library's `KeyNotFoundException` message, surfaced as a format error). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: HLA-A*02:01

**User Prompt:**
> What is the MHCflurry pseudosequence of HLA-A*02:01?

**Expected Tool Call:**

```json
{
  "tool": "mhcflurry_pseudosequence",
  "arguments": {
    "allele": "HLA-A*02:01"
  }
}
```

**Response:**

```json
{
  "pseudosequence": "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA"
}
```

The bundled MHCflurry 2.0 allele-sequence row for HLA-A*02:01, 37 residues (TestSpec MCP-ONCO-001 D154; tests/TestSpecs/ONCO-MHC-001.md MF3).

### Example 2: HLA-B*07:02

**User Prompt:**
> And HLA-B*07:02?

**Expected Tool Call:**

```json
{
  "tool": "mhcflurry_pseudosequence",
  "arguments": {
    "allele": "HLA-B*07:02"
  }
}
```

**Response:**

```json
{
  "pseudosequence": "YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA"
}
```

The second pinned row of the same Evidence set (ONCO-MHC-001 MF3).

## Performance

- **Time Complexity:** O(1) dictionary lookup (the table is materialised once)
- **Space Complexity:** O(1) per call

## References

- O'Donnell, T. J. et al. (2020). MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. *Cell Systems* 11(1):42-48.

## See Also

[mhcflurry_predict_ic50](mhcflurry_predict_ic50.md), [classify_binding_affinity](classify_binding_affinity.md)
