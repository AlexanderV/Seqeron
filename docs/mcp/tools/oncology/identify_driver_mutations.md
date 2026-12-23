# identify_driver_mutations

Select the driver mutations of a sample, a subset of the input.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `identify_driver_mutations` |
| **Title** | Oncology — Identify Driver Mutations |
| **Method ID** | `OncologyAnalyzer.IdentifyDriverMutations` |
| **Binding** | `OncologyTools.IdentifyDriverMutations` |
| **Backing unit** | ONCO-DRIVER-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Groups the sample's mutations by gene, classifies each gene with the 20/20 rule and keeps only the mutations that make up that gene's score — a driver gene also carries passengers. A mutation that sits on a supplied hotspot is kept whatever its gene's role. The result is always a subset of the input in input order (TestSpec D130).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.IdentifyDriverMutations`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.IdentifyDriverMutations`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S130 / D130)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutations` | object[] | Yes | All somatic coding mutations of the sample, one entry per observed mutation. |
| `knownHotspots` | object[] | No | Optional hotspot set; a mutation on one of these codons is a driver whatever its gene's role. Omit for none. |
| `minOncogeneRecurrentMutations` | integer | No | Recurrent missense / in-frame mutations an oncogene call needs (>= 0); 0 (library default) applies the fraction rule alone. |
| `minTumorSuppressorInactivatingMutations` | integer | No | Inactivating mutations a tumour-suppressor call needs (>= 0); 0 (library default) applies the fraction rule alone. |
| `recurrentPositionMinCount` | integer | No | Mutations at the same codon before that codon counts as recurrent (>= 2); library default 2. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mutations` | object[] | The subset of the input that falls in a curated driver gene, in input order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null mutation list or null entry; an empty gene symbol; a protein position of zero or less; an unknown consequence name; a negative count threshold or a recurrent-position count below 2. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Driver gene plus a passenger gene (TestSpec D130)

**User Prompt:**
> Which of these mutations are drivers?

**Expected Tool Call:**

```json
{
  "tool": "identify_driver_mutations",
  "arguments": {
    "mutations": [
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "OR4F5",
        "proteinPosition": 50,
        "consequence": "Missense"
      }
    ]
  }
}
```

**Response:**

```json
{
  "mutations": [
    {
      "gene": "IDH1",
      "proteinPosition": 132,
      "consequence": "Missense"
    },
    {
      "gene": "IDH1",
      "proteinPosition": 132,
      "consequence": "Missense"
    },
    {
      "gene": "IDH1",
      "proteinPosition": 132,
      "consequence": "Missense"
    }
  ]
}
```

IDH1 is an oncogene by the 20/20 rule and its three recurrent missense mutations make up its score; the single non-recurrent mutation of the other gene leaves it Ambiguous, so it contributes no driver (TestSpec D130: the result is a subset of the input).

## Performance

- **Time Complexity:** O(n) in the mutations
- **Space Complexity:** O(n)

## References

- Vogelstein, B. et al. (2013). Cancer genome landscapes. *Science* 339(6127):1546-1558 (the 20/20 rule).
- Pereira, B. et al. (2016). The somatic mutation profiles of 2,433 breast cancers. *Nature Communications* 7:11479.
- Chang, M. T. et al. (2016). Identifying recurrent mutations in cancer reveals widespread lineage diversity and mutational specificity. *Nature Biotechnology* 34(2):155-163.

## See Also

- [classify_gene](classify_gene.md), [score_driver_potential](score_driver_potential.md), [match_cancer_hotspots](match_cancer_hotspots.md)
