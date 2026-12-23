# parse_hla_allele_group

Parse a WHO HLA allele-group code (P after two fields, G after three).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `parse_hla_allele_group` |
| **Tool Title** | Oncology — Parse HLA Allele Group |
| **Method ID** | `OncologyAnalyzer.ParseHlaAlleleGroup` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ParseHlaAlleleGroup` |
| **Backing Unit** | ONCO-HLA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

A **P group** is an upper-case `P` after exactly **two** fields and names the alleles whose antigen-recognition-domain **protein** sequences are identical; a **G group** is an upper-case `G` after exactly **three** fields and names those whose ARD **nucleotide** sequences are identical.

The grammar is strict on purpose: a plain allele name without a letter, an expression suffix (`N`, `L`, `S`, `C`, `A`, `Q`), a lower-case `p` or `g`, a `P` after three fields and a `G` after two are all rejected rather than silently read as a group.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.ParseHlaAlleleGroup`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.ParseHlaAlleleGroup`)
- Algorithm doc: [HLA_Nomenclature_And_Allele_Specific_LOH.md](../../../algorithms/Oncology/HLA_Nomenclature_And_Allele_Specific_LOH.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HLA-001-Evidence.md](../../../Evidence/ONCO-HLA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HLA-001.md](../../../../tests/TestSpecs/ONCO-HLA-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `groupName` | string | Yes | — | The group code, e.g. HLA-A*01:01P or HLA-A*01:01:01G. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `name` | string | The normalised group code, always with the `HLA-` prefix. |
| `gene` | string | The gene, e.g. `A`. |
| `fields` | string[] | The two (P) or three (G) colon-separated fields. |
| `kind` | string | The group kind: `P` or `G`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `groupName` is null, empty or whitespace ("A non-empty symbol is required."). |
| 1001 | The code is not a P or G group - no trailing letter, a lower-case letter, an expression suffix, or the wrong number of fields for the letter (FormatException). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: A P group

**User Prompt:**
> Parse the HLA group code HLA-A*01:01P.

**Expected Tool Call:**

```json
{
  "tool": "parse_hla_allele_group",
  "arguments": {
    "groupName": "HLA-A*01:01P"
  }
}
```

**Response:**

```json
{
  "name": "HLA-A*01:01P",
  "gene": "A",
  "fields": [
    "01",
    "01"
  ],
  "kind": "P"
}
```

`P` after exactly two fields: the alleles with identical ARD protein sequences (hla.alleles.org "P Groups"; MCP-ONCO-001 Evidence, HLA nomenclature rows).

### Example 2: A G group

**User Prompt:**
> And HLA-A*01:01:01G?

**Expected Tool Call:**

```json
{
  "tool": "parse_hla_allele_group",
  "arguments": {
    "groupName": "HLA-A*01:01:01G"
  }
}
```

**Response:**

```json
{
  "name": "HLA-A*01:01:01G",
  "gene": "A",
  "fields": [
    "01",
    "01",
    "01"
  ],
  "kind": "G"
}
```

`G` after exactly three fields: identical ARD nucleotide sequences (hla.alleles.org "G Groups").

## Performance

- **Time Complexity:** O(name length)
- **Space Complexity:** O(fields)

## References

- IPD-IMGT/HLA, "Nomenclature for Factors of the HLA System" - Naming Alleles, P Groups, G Groups (hla.alleles.org).
- Marsh, S. G. E. et al. (2010). Nomenclature for factors of the HLA system, 2010. *Tissue Antigens* 75(4):291-455.

## See Also

[parse_hla_allele](parse_hla_allele.md)
