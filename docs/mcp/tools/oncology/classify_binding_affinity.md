# classify_binding_affinity

Classify a predicted peptide-MHC IC50 into the IEDB affinity tiers.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_binding_affinity` |
| **Tool Title** | Oncology — Classify Binding Affinity |
| **Method ID** | `OncologyAnalyzer.ClassifyBindingAffinity` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyBindingAffinity` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

`ic50 < 50 nM` -> `Strong`; `ic50 < 500 nM` -> `Weak`; otherwise `NonBinder`. **Both cut-offs are strict `<`**, so exactly 50 nM is `Weak` and exactly 500 nM is a `NonBinder`.

The IC50 must be a finite concentration greater than 0. Note that NetMHCpan recommends the percentile rank over the raw affinity for cross-allele comparison - see [`classify_binding_rank`](classify_binding_rank.md).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.ClassifyBindingAffinity`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.ClassifyBindingAffinity`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `ic50Nm` | number | Yes | — | Predicted IC50 in nM: a finite concentration greater than 0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `bindingStrength` | string | Binding-strength name: `Strong`, `Weak` or `NonBinder`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `ic50Nm` is not finite or not greater than 0. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: 10 nM -> strong binder

**User Prompt:**
> Is a predicted IC50 of 10 nM a strong binder?

**Expected Tool Call:**

```json
{
  "tool": "classify_binding_affinity",
  "arguments": {
    "ic50Nm": 10
  }
}
```

**Response:**

```json
{
  "bindingStrength": "Strong"
}
```

10 < 50 (TestSpec MCP-ONCO-001 D038; ONCO-MHC-001 M1-M4, IEDB).

### Example 2: 500 nM is already a non-binder

**User Prompt:**
> And exactly 500 nM?

**Expected Tool Call:**

```json
{
  "tool": "classify_binding_affinity",
  "arguments": {
    "ic50Nm": 500
  }
}
```

**Response:**

```json
{
  "bindingStrength": "NonBinder"
}
```

The cut-off is strict, so 500 nM itself is a `NonBinder`; the same Evidence row pins 50 nM -> `Weak` and 200 nM -> `Weak` (ONCO-MHC-001 M1-M4).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Sette, A. et al. (1994). The relationship between class I binding affinity and immunogenicity of potential cytotoxic T cell epitopes. *Journal of Immunology* 153(12):5586-5592; IEDB high / intermediate affinity tiers.
- Reynisson, B. et al. (2020). NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48(W1):W449-W454.

## See Also

[classify_binding_rank](classify_binding_rank.md), [classify_mhc_binding](classify_mhc_binding.md), [predict_and_classify_smm](predict_and_classify_smm.md)
