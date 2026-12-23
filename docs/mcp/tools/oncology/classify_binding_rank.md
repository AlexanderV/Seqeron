# classify_binding_rank

Classify a NetMHCpan %Rank into strong, weak or non-binder for the given MHC class.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_binding_rank` |
| **Tool Title** | Oncology — Classify Binding Rank |
| **Method ID** | `OncologyAnalyzer.ClassifyBindingRank` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyBindingRank` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

NetMHCpan's `%Rank` is the peptide's percentile among random peptides scored against the same allele, which removes the allele-specific scale of the raw affinity and is the measure NetMHCpan recommends for selecting candidates.

Class I: `rank < 0.5` -> `Strong`, `rank < 2` -> `Weak`, else `NonBinder`. Class II: `rank < 2` -> `Strong`, `rank < 10` -> `Weak`, else `NonBinder`. **All cut-offs are strict `<`.** The rank must be a finite value in `[0, 100]`.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.ClassifyBindingRank`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.ClassifyBindingRank`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `percentRank` | number | Yes | — | Percentile rank in [0, 100], finite. |
| `mhcClass` | string | Yes | — | MHC class name, case-insensitive: ClassI or ClassII. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `strength` | string | Binding-strength name: `Strong`, `Weak` or `NonBinder`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `mhcClass` is not one of `ClassI`, `ClassII` (the message lists the allowed names). |
| 1001 | `percentRank` is not finite or outside [0, 100]. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Class I rank 0.1 -> strong binder

**User Prompt:**
> Is a class I %Rank of 0.1 a strong binder?

**Expected Tool Call:**

```json
{
  "tool": "classify_binding_rank",
  "arguments": {
    "percentRank": 0.1,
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

0.1 < 0.5, the class I strong-binder cut-off (TestSpec MCP-ONCO-001 D039; Reynisson et al. 2020).

### Example 2: Class I rank 2.0 is already a non-binder

**User Prompt:**
> And a class I rank of exactly 2.0?

**Expected Tool Call:**

```json
{
  "tool": "classify_binding_rank",
  "arguments": {
    "percentRank": 2.0,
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

The weak-binder cut-off is strict, so a rank of exactly 2.0 falls outside it; under class II the same rank would be `Weak`, because the class II cut-offs are 2 and 10 (Reynisson et al. 2020).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Reynisson, B. et al. (2020). NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48(W1):W449-W454.
- IEDB MHC class II binding prediction tool description (13-25 residue window).

## See Also

[classify_binding_affinity](classify_binding_affinity.md), [classify_mhc_binding](classify_mhc_binding.md), [is_valid_peptide_length](is_valid_peptide_length.md)
