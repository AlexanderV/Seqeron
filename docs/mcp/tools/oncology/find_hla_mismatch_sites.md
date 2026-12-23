# find_hla_mismatch_sites

The positions at which two aligned HLA allele sequences differ, in both full sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `find_hla_mismatch_sites` |
| **Tool Title** | Oncology — Find HLA Mismatch Sites |
| **Method ID** | `OncologyAnalyzer.FindHlaMismatchSites` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.FindHlaMismatchSites` |
| **Backing Unit** | ONCO-HLA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

LOHHLA step 3: the columns at which the two aligned rows carry different, non-gap residues. Each site is reported as a **pair of 1-based positions, one in each full input sequence**, with a local alignment's start offsets added, so the positions can be used against the original sequences and their read pileups.

A gap column is **not** a mismatch site - an indel is not an allele-distinguishing substitution - and two identical alleles yield no sites at all, which is exactly the homozygous locus LOHHLA cannot assess (see [`estimate_hla_allele_loss`](estimate_hla_allele_loss.md), whose `NoMismatchSites` assessment reports it).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.FindHlaMismatchSites`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.FindHlaMismatchSites`)
- Algorithm doc: [HLA_Nomenclature_And_Allele_Specific_LOH.md](../../../algorithms/Oncology/HLA_Nomenclature_And_Allele_Specific_LOH.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HLA-001-Evidence.md](../../../Evidence/ONCO-HLA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HLA-001.md](../../../../tests/TestSpecs/ONCO-HLA-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `alignment` | object | Yes | — | The pairwise alignment: two equally long aligned rows with the alignment's start and end positions. |

### `alignment` object

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `alignedSequence1` | string | Yes | The first aligned row, gaps included. |
| `alignedSequence2` | string | Yes | The second aligned row, equally long. |
| `score` | integer | Yes | The alignment score; carried for completeness and not read by this tool. |
| `alignmentType` | string | Yes | `Global`, `Local` or `SemiGlobal`, case-insensitive. |
| `startPosition1` | integer | Yes | 0-based start of the alignment in the first full sequence. |
| `startPosition2` | integer | Yes | 0-based start of the alignment in the second full sequence. |
| `endPosition1` | integer | Yes | 0-based end of the alignment in the first full sequence. |
| `endPosition2` | integer | Yes | 0-based end of the alignment in the second full sequence. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sites` | object[] | The mismatch sites, each `{ position1, position2 }`, 1-based in the respective full sequence. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `alignment` is null, or an aligned row is null. |
| 1001 | The two aligned rows are not equally long. |
| 1001 | `alignmentType` is not one of `Global`, `Local`, `SemiGlobal` (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Two substitutions in a gapless global alignment

**User Prompt:**
> Where do these two aligned HLA alleles differ?

**Expected Tool Call:**

```json
{
  "tool": "find_hla_mismatch_sites",
  "arguments": {
    "alignment": {
      "alignedSequence1": "ACGTACGT",
      "alignedSequence2": "ACATACAT",
      "score": 0,
      "alignmentType": "Global",
      "startPosition1": 0,
      "startPosition2": 0,
      "endPosition1": 7,
      "endPosition2": 7
    }
  }
}
```

**Response:**

```json
{
  "sites": [
    {
      "position1": 3,
      "position2": 3
    },
    {
      "position1": 7,
      "position2": 7
    }
  ]
}
```

Columns 3 and 7 (1-based) carry different residues - `G` vs `A` in both cases - and the alignment starts at offset 0 in each sequence, so the sites are `{(3, 3), (7, 7)}` (TestSpec MCP-ONCO-001 D102; LOHHLA `getMisMatchPositionsPairwiseAlignment`). Two identical alleles would yield an empty list.

## Performance

- **Time Complexity:** O(alignment length)
- **Space Complexity:** O(mismatch sites)

## References

- McGranahan, N. et al. (2017). Allele-Specific HLA Loss and Immune Escape in Lung Cancer Evolution. *Cell* 171(6):1259-1271 (LOHHLA).

## See Also

[count_hla_unique_reads](count_hla_unique_reads.md), [estimate_hla_allele_loss](estimate_hla_allele_loss.md), [detect_hla_loh](detect_hla_loh.md)
