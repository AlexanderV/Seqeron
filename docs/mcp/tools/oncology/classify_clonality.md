# classify_clonality

Classify each variant as clonal or subclonal from its cancer cell fraction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_clonality` |
| **Title** | Oncology — Classify Clonality |
| **Method ID** | `OncologyAnalyzer.ClassifyClonality` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyClonality` |
| **Backing unit** | ONCO-CLONAL-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

For every variant the cancer cell fraction is estimated from its mutant and total read counts, the sample purity and the local copy number and multiplicity, and the posterior probability that the CCF is at least the clonal threshold 0.95 is evaluated. A variant whose probability reaches 0.5 is `Clonal`, the rest are `Subclonal`.

`clonalFraction` is the share of the input variants called clonal.

`purity` must be in (0, 1]; `totalReads` at least 1; `multiplicity` between 1 and `localCopyNumber`.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.ClassifyClonality`)
- Library member: [OncologyAnalyzer.Clonality.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Clonality.cs) (`OncologyAnalyzer.ClassifyClonality`)
- Algorithm doc: [Clonal_Subclonal_Classification.md](../../../algorithms/Oncology/Clonal_Subclonal_Classification.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CLONAL-001-Evidence.md](../../../Evidence/ONCO-CLONAL-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S040 / D040 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | The variants, each with mutant reads, total reads, local copy number and mutation multiplicity. |
| `purity` | number | Yes | Tumour purity of the sample, in (0, 1]. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | array | One call per input variant, in input order. |
| `clonalCount` | integer | Variants called clonal. |
| `subclonalCount` | integer | Variants called subclonal. |
| `clonalFraction` | number | Share of the variants called clonal. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The purity is outside (0, 1]. |
| 1001 | A variant has more mutant reads than covering reads, no covering read, or a multiplicity outside 1 to the local copy number. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A fully supported variant in a pure sample is clonal

**User Prompt:**
> Is a variant with 300/300 reads at copy number 2, multiplicity 1, in a sample of purity 1.0 clonal?

**Expected Tool Call:**

```json
{
  "tool": "classify_clonality",
  "arguments": {
    "variants": [
      {
        "altReads": 300,
        "totalReads": 300,
        "localCopyNumber": 2,
        "multiplicity": 1
      }
    ],
    "purity": 1.0
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "variant": {
        "altReads": 300,
        "totalReads": 300,
        "localCopyNumber": 2,
        "multiplicity": 1
      },
      "ccf": 0.9994866529774126,
      "probabilityClonal": 1.0,
      "status": "Clonal"
    }
  ],
  "clonalCount": 1,
  "subclonalCount": 0,
  "clonalFraction": 1.0
}
```

TestSpec D040 (ONCO-CLONAL-001 M1): the point estimate is just under 1 because the posterior mean of the allele fraction is used, and the posterior mass above 0.95 is 1.

### Example 2: A variant at VAF 0.24 in a sample of purity 0.8 is subclonal

**Expected Tool Call:**

```json
{
  "tool": "classify_clonality",
  "arguments": {
    "variants": [
      {
        "altReads": 240,
        "totalReads": 1000,
        "localCopyNumber": 2,
        "multiplicity": 1
      }
    ],
    "purity": 0.8
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "variant": {
        "altReads": 240,
        "totalReads": 1000,
        "localCopyNumber": 2,
        "multiplicity": 1
      },
      "ccf": 0.6012974051896207,
      "probabilityClonal": 0.0,
      "status": "Subclonal"
    }
  ],
  "clonalCount": 0,
  "subclonalCount": 1,
  "clonalFraction": 0.0
}
```

TestSpec D040 (ONCO-CLONAL-001 M3).

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(n)

## References

- Landau, D. A. et al. (2013). Evolution and impact of subclonal mutations in chronic lymphocytic leukemia. *Cell* 152(4):714-726.
- Carter, S. L. et al. (2012). Absolute quantification of somatic DNA alterations in human cancer (ABSOLUTE). *Nature Biotechnology* 30(5):413-421.

## See Also

- [estimate_ccf](estimate_ccf.md)
- [identify_clonal_mutations](identify_clonal_mutations.md)
