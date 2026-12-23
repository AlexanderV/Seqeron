# classify_gene

Classify a gene as oncogene, tumour suppressor or ambiguous (20/20 rule).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_gene` |
| **Title** | Oncology — Classify Driver Gene |
| **Method ID** | `OncologyAnalyzer.ClassifyGene` |
| **Binding** | `OncologyTools.ClassifyGene` |
| **Backing unit** | ONCO-DRIVER-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Applies the 20/20 rule of Vogelstein et al. 2013 to all observed mutations of one gene and returns the role beside the two fractions the rule compares, so the call can be audited. A codon counts as recurrent once at least `recurrentPositionMinCount` mutations fall on it (library default 2). The two count thresholds default to 0, which applies the fraction rule alone; set them to 10 and 7 to reproduce the count thresholds of the paper. TestSpec D043 pins ten IDH1 missense mutations at codon 132 to `Oncogene` with a recurrent-missense fraction of 1.0, and a five-nonsense / two-frameshift / one-splice / two-missense gene to `TumorSuppressor` with a truncating fraction of 0.80.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.ClassifyGene`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.ClassifyGene`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S043 / D043)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutations` | object[] | Yes | All observed mutations of the gene, one entry per mutation. |
| `minOncogeneRecurrentMutations` | integer | No | Recurrent missense / in-frame mutations an oncogene call needs (>= 0); 0 (library default) applies the fraction rule alone, 10 reproduces the Vogelstein count thresholds. |
| `minTumorSuppressorInactivatingMutations` | integer | No | Inactivating mutations a tumour-suppressor call needs (>= 0); 0 (library default) applies the fraction rule alone, 7 reproduces the Vogelstein count thresholds. |
| `recurrentPositionMinCount` | integer | No | Mutations at the same codon before that codon counts as recurrent (>= 2); library default 2. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `gene` | string | The gene the mutations belong to. |
| `role` | string | Driver-gene role name: Oncogene, TumorSuppressor or Ambiguous. |
| `truncatingFraction` | number | Fraction of inactivating (truncating) mutations. |
| `recurrentMissenseFraction` | number | Fraction of missense mutations at recurrent positions. |
| `mutationCount` | integer | Number of mutations the fractions were computed over. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null mutation list or null entry; an empty or whitespace gene symbol; a protein position of zero or less (positions are 1-based); an unknown consequence name; mutations of more than one gene; a negative count threshold or a recurrent-position count below 2. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Ten IDH1 missense mutations at codon 132 (TestSpec D043)

**User Prompt:**
> Is IDH1 an oncogene given ten missense mutations at codon 132?

**Expected Tool Call:**

```json
{
  "tool": "classify_gene",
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
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      }
    ]
  }
}
```

**Response:**

```json
{
  "gene": "IDH1",
  "role": "Oncogene",
  "truncatingFraction": 0.0,
  "recurrentMissenseFraction": 1.0,
  "mutationCount": 10
}
```

All ten mutations are missense at one recurrent codon, so the recurrent-missense fraction is 1.0 and the 20 % oncogene rule fires (TestSpec D043).

### Example 2: Eight inactivating of ten mutations (TestSpec D043)

**Expected Tool Call:**

```json
{
  "tool": "classify_gene",
  "arguments": {
    "mutations": [
      {
        "gene": "TP53",
        "proteinPosition": 196,
        "consequence": "Nonsense"
      },
      {
        "gene": "TP53",
        "proteinPosition": 213,
        "consequence": "Nonsense"
      },
      {
        "gene": "TP53",
        "proteinPosition": 237,
        "consequence": "Nonsense"
      },
      {
        "gene": "TP53",
        "proteinPosition": 245,
        "consequence": "Nonsense"
      },
      {
        "gene": "TP53",
        "proteinPosition": 282,
        "consequence": "Nonsense"
      },
      {
        "gene": "TP53",
        "proteinPosition": 110,
        "consequence": "Frameshift"
      },
      {
        "gene": "TP53",
        "proteinPosition": 209,
        "consequence": "Frameshift"
      },
      {
        "gene": "TP53",
        "proteinPosition": 331,
        "consequence": "SpliceSite"
      },
      {
        "gene": "TP53",
        "proteinPosition": 175,
        "consequence": "Missense"
      },
      {
        "gene": "TP53",
        "proteinPosition": 248,
        "consequence": "Missense"
      }
    ]
  }
}
```

**Response:**

```json
{
  "gene": "TP53",
  "role": "TumorSuppressor",
  "truncatingFraction": 0.8,
  "recurrentMissenseFraction": 0.0,
  "mutationCount": 10
}
```

Five nonsense + two frameshift + one splice-site = 8 of 10 inactivating mutations, a truncating fraction of 0.80 (TestSpec D043); the two missense mutations sit at distinct codons, so no codon is recurrent.

## Performance

- **Time Complexity:** O(n) in the mutations
- **Space Complexity:** O(distinct codons)

## References

- Vogelstein, B. et al. (2013). Cancer genome landscapes. *Science* 339(6127):1546-1558 (the 20/20 rule).

## See Also

- [score_driver_potential](score_driver_potential.md), [identify_driver_mutations](identify_driver_mutations.md), [match_cancer_hotspots](match_cancer_hotspots.md)
