# classify_mhc_binding

Classify a peptide-MHC pair by length first and affinity second.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_mhc_binding` |
| **Tool Title** | Oncology — Classify MHC Binding |
| **Method ID** | `OncologyAnalyzer.ClassifyMhcBinding` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyMhcBinding` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Combines the two gates in order. First the length: a peptide outside the class's window (class I 8-14, class II 13-25) is a `NonBinder` **however strong its predicted affinity**. Only then is the affinity graded by the IEDB tiers `< 50 nM` strong and `< 500 nM` weak, both strict.

Because the library never reads the affinity of a peptide that cannot bind at all, the tool validates `ic50Nm` **only** when the length gate is passed: an out-of-window length with an absurd or zero IC50 is still answered `NonBinder` rather than rejected.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.ClassifyMhcBinding`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.ClassifyMhcBinding`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `peptideLength` | integer | Yes | — | The peptide length in residues. |
| `ic50Nm` | number | Yes | — | Predicted IC50 in nM: a finite concentration greater than 0; only read when the length can bind. |
| `mhcClass` | string | Yes | — | MHC class name, case-insensitive: ClassI or ClassII. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `strength` | string | Binding-strength name: `Strong`, `Weak` or `NonBinder`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `mhcClass` is not one of `ClassI`, `ClassII` (the message lists the allowed names). |
| 1001 | `ic50Nm` is not finite or not greater than 0 - checked only when `peptideLength` lies in the class's window. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: 9-mer at 10 nM -> strong binder

**User Prompt:**
> Classify a 9-mer with a predicted IC50 of 10 nM against class I.

**Expected Tool Call:**

```json
{
  "tool": "classify_mhc_binding",
  "arguments": {
    "peptideLength": 9,
    "ic50Nm": 10,
    "mhcClass": "ClassI"
  }
}
```

**Response:**

```json
{
  "strength": "Strong"
}
```

9 lies in the class I window and 10 nM is below the 50 nM tier (TestSpec MCP-ONCO-001 D045; Reynisson et al. 2020 / Sette et al. 1994).

### Example 2: Length gate wins over a strong affinity

**User Prompt:**
> And a 20-mer with the same 10 nM against class I?

**Expected Tool Call:**

```json
{
  "tool": "classify_mhc_binding",
  "arguments": {
    "peptideLength": 20,
    "ic50Nm": 10,
    "mhcClass": "ClassI"
  }
}
```

**Response:**

```json
{
  "strength": "NonBinder"
}
```

20 residues cannot sit in the closed class I groove, so the pair is a `NonBinder` whatever the affinity says - the length is evaluated first (ONCO-MHC-001; TestSpec MCP-ONCO-001 "NonBinder above 500 nM" / length-gate rows).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Reynisson, B. et al. (2020). NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48(W1):W449-W454.
- Sette, A. et al. (1994). The relationship between class I binding affinity and immunogenicity of potential cytotoxic T cell epitopes. *Journal of Immunology* 153(12):5586-5592; IEDB high / intermediate affinity tiers.
- IEDB MHC class II binding prediction tool description (13-25 residue window).

## See Also

[is_valid_peptide_length](is_valid_peptide_length.md), [classify_binding_affinity](classify_binding_affinity.md), [classify_binding_rank](classify_binding_rank.md)
