# is_valid_peptide_length

Whether a peptide length can bind the given MHC class at all.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_valid_peptide_length` |
| **Tool Title** | Oncology — Is Valid Peptide Length |
| **Method ID** | `OncologyAnalyzer.IsValidPeptideLength` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsValidPeptideLength` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The length gate of the binding classification: class I accepts 8 to 14 residues inclusive, because its groove is closed at both ends; class II accepts 13 to 25, because its groove is open and the peptide may extend beyond it. A length outside the window - including zero or a negative number - is never valid.

This is a necessary, not a sufficient, condition: a peptide of a valid length still has to bind, which [`classify_mhc_binding`](classify_mhc_binding.md) decides by combining this gate with the affinity tiers.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.IsValidPeptideLength`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.IsValidPeptideLength`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `length` | integer | Yes | — | The peptide length in residues. |
| `mhcClass` | string | Yes | — | MHC class name, case-insensitive: ClassI or ClassII. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isValidPeptideLength` | boolean | Whether the length lies in the class's binding window. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `mhcClass` is null, empty, or not one of `ClassI`, `ClassII` (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: A 9-mer binds class I

**User Prompt:**
> Can a 9-mer bind MHC class I?

**Expected Tool Call:**

```json
{
  "tool": "is_valid_peptide_length",
  "arguments": {
    "length": 9,
    "mhcClass": "ClassI"
  }
}
```

**Response:**

```json
{
  "isValidPeptideLength": true
}
```

9 lies in the class I window 8-14 (TestSpec MCP-ONCO-001 D143; Reynisson et al. 2020).

### Example 2: The same 9-mer is too short for class II

**User Prompt:**
> And for class II?

**Expected Tool Call:**

```json
{
  "tool": "is_valid_peptide_length",
  "arguments": {
    "length": 9,
    "mhcClass": "ClassII"
  }
}
```

**Response:**

```json
{
  "isValidPeptideLength": false
}
```

The class II window starts at 13 (IEDB MHC class II tool description), so a 9-mer cannot bind class II.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Reynisson, B. et al. (2020). NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48(W1):W449-W454.
- IEDB MHC class II binding prediction tool description (13-25 residue window).

## See Also

[classify_mhc_binding](classify_mhc_binding.md), [classify_binding_affinity](classify_binding_affinity.md), [generate_neoantigen_peptides](generate_neoantigen_peptides.md)
