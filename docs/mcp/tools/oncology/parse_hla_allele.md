# parse_hla_allele

Parse an IPD-IMGT/HLA allele name into gene, fields and expression suffix.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `parse_hla_allele` |
| **Tool Title** | Oncology — Parse HLA Allele |
| **Method ID** | `OncologyAnalyzer.ParseHlaAllele` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ParseHlaAllele` |
| **Backing Unit** | ONCO-HLA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Splits an allele name into its gene, its two to four colon-separated fields (allele group, protein, synonymous coding, non-coding) and its expression-status suffix: `N` null, `L` low, `S` secreted, `C` cytoplasm, `A` aberrant, `Q` questionable; `None` when there is none.

The grammar is the one of the IPD-IMGT/HLA naming rules: every field carries **at least two digits**, and a leading zero only pads the values 1-9 (so `02` is valid and `002` is not). The `HLA-` prefix may be left out for the genes of the database - its release files write `A*02:01` - and the returned `name` always carries it.

**Membership of the name in the database is not checked**: a well-formed name of an allele that does not exist parses without complaint.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.ParseHlaAllele`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.ParseHlaAllele`)
- Algorithm doc: [HLA_Nomenclature_And_Allele_Specific_LOH.md](../../../algorithms/Oncology/HLA_Nomenclature_And_Allele_Specific_LOH.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HLA-001-Evidence.md](../../../Evidence/ONCO-HLA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HLA-001.md](../../../../tests/TestSpecs/ONCO-HLA-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `alleleName` | string | Yes | — | The allele name, e.g. HLA-A*02:01 or HLA-A*24:02:01:02L. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `name` | string | The normalised allele name, always with the `HLA-` prefix. |
| `gene` | string | The gene, e.g. `A`, `B`, `DRB1`. |
| `fields` | string[] | The two to four colon-separated fields, as written. |
| `suffix` | string | Expression-status name: `None`, `Null`, `Low`, `Secreted`, `Cytoplasm`, `Aberrant` or `Questionable`. |
| `alleleGroup` | string | The first field (allele group). |
| `protein` | string | The second field (protein). |

## Errors

| Code | Message |
|------|---------|
| 1001 | `alleleName` is null, empty or whitespace ("A non-empty symbol is required."). |
| 1001 | The name does not follow the IPD-IMGT/HLA grammar - wrong gene, fewer than two or more than four fields, a field of fewer than two digits, an over-padded field, or an unknown suffix (FormatException). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Two-field allele name

**User Prompt:**
> Parse HLA-A*02:01.

**Expected Tool Call:**

```json
{
  "tool": "parse_hla_allele",
  "arguments": {
    "alleleName": "HLA-A*02:01"
  }
}
```

**Response:**

```json
{
  "name": "HLA-A*02:01",
  "gene": "A",
  "fields": [
    "02",
    "01"
  ],
  "suffix": "None",
  "alleleGroup": "02",
  "protein": "01"
}
```

Two fields, no suffix (TestSpec MCP-ONCO-001 D158; hla.alleles.org "Naming Alleles").

### Example 2: Four fields with a low-expression suffix

**User Prompt:**
> And HLA-A*24:02:01:02L?

**Expected Tool Call:**

```json
{
  "tool": "parse_hla_allele",
  "arguments": {
    "alleleName": "HLA-A*24:02:01:02L"
  }
}
```

**Response:**

```json
{
  "name": "HLA-A*24:02:01:02L",
  "gene": "A",
  "fields": [
    "24",
    "02",
    "01",
    "02"
  ],
  "suffix": "Low",
  "alleleGroup": "24",
  "protein": "02"
}
```

The trailing `L` is the low-expression status, not a fifth field; the allele group and protein are still the first two fields (same Evidence row).

## Performance

- **Time Complexity:** O(name length)
- **Space Complexity:** O(fields)

## References

- IPD-IMGT/HLA, "Nomenclature for Factors of the HLA System" - Naming Alleles, P Groups, G Groups (hla.alleles.org).
- Marsh, S. G. E. et al. (2010). Nomenclature for factors of the HLA system, 2010. *Tissue Antigens* 75(4):291-455.

## See Also

[parse_hla_allele_group](parse_hla_allele_group.md), [detect_hla_loh](detect_hla_loh.md), [estimate_hla_allele_loss](estimate_hla_allele_loss.md)
