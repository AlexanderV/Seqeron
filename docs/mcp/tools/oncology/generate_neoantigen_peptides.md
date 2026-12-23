# generate_neoantigen_peptides

Enumerate the neoantigen candidate peptides of a missense substitution, paired with their wild-type counterparts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `generate_neoantigen_peptides` |
| **Tool Title** | Oncology — Generate Neoantigen Peptides |
| **Method ID** | `OncologyAnalyzer.GenerateNeoantigenPeptides` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.GenerateNeoantigenPeptides` |
| **Backing Unit** | ONCO-NEO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

For each length `k` in `[minLength, maxLength]`, returns every window of length `k` that **contains** the substituted residue: the mutant peptide, the wild-type peptide of the same window (identical except at the mutated offset), the 1-based start of the window in the protein and the 0-based offset of the mutation inside the peptide. Shorter lengths come first.

The defaults are the NetMHCpan-4.1 class I window: `minLength = 8` (`MhcClassIMinPeptideLength`), `maxLength = 14` (`MhcClassIMaxPeptideLength`). A mutation close to either terminus simply yields fewer windows - no padding is invented - so `M1V` at `k = 9` produces exactly one peptide.

`mutationPosition` is 1-based and must lie inside the protein; `mutantResidue` must be a single standard amino-acid letter. The tool does not check that the mutant residue differs from the wild-type one.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.GenerateNeoantigenPeptides`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.GenerateNeoantigenPeptides`)
- Algorithm doc: [Neoantigen_Peptide_Generation.md](../../../algorithms/Oncology/Neoantigen_Peptide_Generation.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-NEO-001-Evidence.md](../../../Evidence/ONCO-NEO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-NEO-001.md](../../../../tests/TestSpecs/ONCO-NEO-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `wildTypeProtein` | string | Yes | — | The wild-type protein sequence, one letter per residue; must be non-empty. |
| `mutantResidue` | string | Yes | — | The substituted residue: a single standard amino-acid letter. |
| `mutationPosition` | integer | Yes | — | 1-based position of the substitution in the protein. |
| `minLength` | integer | No | 8 | Shortest peptide length to generate (>= 1; default 8, the NetMHCpan-4.1 class I minimum). |
| `maxLength` | integer | No | 14 | Longest peptide length to generate (>= minLength; default 14, the NetMHCpan-4.1 class I maximum). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `peptides` | object[] | Every window spanning the mutated residue: `length`, `startPosition` (1-based), `mutantPeptide`, `wildTypePeptide`, `mutationOffset` (0-based). |

## Errors

| Code | Message |
|------|---------|
| 1001 | `wildTypeProtein` is null or empty. |
| 1001 | `mutantResidue` is not a single standard amino-acid letter (ACDEFGHIKLMNPQRSTVWY). |
| 1001 | `mutationPosition` outside [1, protein length]. |
| 1001 | `minLength < 1`, `maxLength < minLength`, or a requested length exceeds the protein. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Y5C, 8-mers only

**User Prompt:**
> List the 8-mer neoantigen candidates of Y5C in MKTAYIAKQRSTVWLNDEFGH.

**Expected Tool Call:**

```json
{
  "tool": "generate_neoantigen_peptides",
  "arguments": {
    "wildTypeProtein": "MKTAYIAKQRSTVWLNDEFGH",
    "mutantResidue": "C",
    "mutationPosition": 5,
    "minLength": 8,
    "maxLength": 8
  }
}
```

**Response:**

```json
{
  "peptides": [
    {
      "length": 8,
      "startPosition": 1,
      "mutantPeptide": "MKTACIAK",
      "wildTypePeptide": "MKTAYIAK",
      "mutationOffset": 4
    },
    {
      "length": 8,
      "startPosition": 2,
      "mutantPeptide": "KTACIAKQ",
      "wildTypePeptide": "KTAYIAKQ",
      "mutationOffset": 3
    },
    {
      "length": 8,
      "startPosition": 3,
      "mutantPeptide": "TACIAKQR",
      "wildTypePeptide": "TAYIAKQR",
      "mutationOffset": 2
    },
    {
      "length": 8,
      "startPosition": 4,
      "mutantPeptide": "ACIAKQRS",
      "wildTypePeptide": "AYIAKQRS",
      "mutationOffset": 1
    },
    {
      "length": 8,
      "startPosition": 5,
      "mutantPeptide": "CIAKQRST",
      "wildTypePeptide": "YIAKQRST",
      "mutationOffset": 0
    }
  ]
}
```

The five 8-mer windows of the ONCO-NEO-001 Evidence dataset (wild type `MKTAYIAKQRSTVWLNDEFGH`, missense `Y5C`): starts 1-5, the mutated residue sliding from offset 4 to offset 0. Over the full default range 8-14 the same input yields 35 peptides (TestSpec MCP-ONCO-001 D113; ONCO-NEO-001 M2/M3).

### Example 2: Mutation at the N-terminus truncates the window set

**User Prompt:**
> And the 9-mers for M1V in the same protein?

**Expected Tool Call:**

```json
{
  "tool": "generate_neoantigen_peptides",
  "arguments": {
    "wildTypeProtein": "MKTAYIAKQRSTVWLNDEFGH",
    "mutantResidue": "V",
    "mutationPosition": 1,
    "minLength": 9,
    "maxLength": 9
  }
}
```

**Response:**

```json
{
  "peptides": [
    {
      "length": 9,
      "startPosition": 1,
      "mutantPeptide": "VKTAYIAKQ",
      "wildTypePeptide": "MKTAYIAKQ",
      "mutationOffset": 0
    }
  ]
}
```

Only one 9-mer can contain residue 1, so exactly one window is produced - no padding is invented (ONCO-NEO-001 M6; ProGeo-neo "if possible").

## Performance

- **Time Complexity:** O(sum over k of windows x k) - each peptide is materialised once
- **Space Complexity:** O(total peptide length)

## References

- Li, Y. et al. (2020). Neoantigen prediction and computational perspectives towards clinical benefit: recommendations from the ESMO Precision Medicine Working Group / neoantigen pipeline review. *Briefings in Bioinformatics* 21(3):1016-1029.
- Wells, D. K. et al. (2020). Key Parameters of Tumor Epitope Immunogenicity Revealed Through a Consortium Approach Improve Neoantigen Prediction. *Cell* 183(3):818-834.
- Reynisson, B. et al. (2020). NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48(W1):W449-W454.

## See Also

[is_valid_peptide_length](is_valid_peptide_length.md), [classify_mhc_binding](classify_mhc_binding.md), [mhcflurry_predict_ic50](mhcflurry_predict_ic50.md)
