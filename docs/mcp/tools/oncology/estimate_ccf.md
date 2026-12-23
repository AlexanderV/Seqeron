# estimate_ccf

Cancer cell fraction of one mutation, capped and raw.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_ccf` |
| **Title** | Oncology — Estimate Cancer Cell Fraction |
| **Method ID** | `OncologyAnalyzer.EstimateCcf` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateCcf` |
| **Backing unit** | ONCO-CCF-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Converts an observed variant allele fraction into the fraction of tumour cells that carry the mutation, correcting for the normal-cell admixture and for the local copy number and multiplicity.

Both the capped value (`ccf`) and the uncapped one (`rawCcf`) are returned: a raw value above 1 is the usual signature of sampling noise, an under-estimated purity or a wrong multiplicity, and keeping it lets the caller see that rather than only the clipped 1.

`purity` must be in (0, 1], `tumorCopyNumber` at least 1 and `multiplicity` between 1 and the copy number.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.EstimateCcf`)
- Library member: [OncologyAnalyzer.Clonality.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Clonality.cs) (`OncologyAnalyzer.EstimateCcf`)
- Algorithm doc: [Cancer_Cell_Fraction_Estimation.md](../../../algorithms/Oncology/Cancer_Cell_Fraction_Estimation.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CCF-001-Evidence.md](../../../Evidence/ONCO-CCF-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S079 / D079 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `vaf` | number | Yes | Variant allele fraction of the mutation, in [0, 1]. |
| `purity` | number | Yes | Tumour purity of the sample, in (0, 1]. |
| `tumorCopyNumber` | integer | Yes | Total tumour copy number at the locus (>= 1). |
| `multiplicity` | integer | Yes | Copies of the chromosome carrying the mutation (1 to tumorCopyNumber). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ccf` | number | Cancer cell fraction, capped at 1. |
| `rawCcf` | number | Uncapped cancer cell fraction; above 1 means noise or a wrong multiplicity. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The VAF is outside [0, 1], or the purity outside (0, 1]. |
| 1001 | The copy number is below 1, or the multiplicity outside 1 to the copy number. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: VAF 0.40 at purity 0.80, diploid, one copy

**User Prompt:**
> What CCF does a VAF of 0.40 correspond to at purity 0.8, copy number 2, multiplicity 1?

**Expected Tool Call:**

```json
{
  "tool": "estimate_ccf",
  "arguments": {
    "vaf": 0.4,
    "purity": 0.8,
    "tumorCopyNumber": 2,
    "multiplicity": 1
  }
}
```

**Response:**

```json
{
  "ccf": 1.0,
  "rawCcf": 1.0
}
```

TestSpec D079 (ONCO-CCF-001 M1): 0.40 x (0.8 x 2 + 2 x 0.2) / (0.8 x 1) = 1.0, a fully clonal mutation.

### Example 2: Half that allele fraction is half the CCF

**Expected Tool Call:**

```json
{
  "tool": "estimate_ccf",
  "arguments": {
    "vaf": 0.2,
    "purity": 0.8,
    "tumorCopyNumber": 2,
    "multiplicity": 1
  }
}
```

**Response:**

```json
{
  "ccf": 0.5,
  "rawCcf": 0.5
}
```

TestSpec D079 (ONCO-CCF-001 M2).

### Example 3: A raw estimate above 1 is reported as well

**Expected Tool Call:**

```json
{
  "tool": "estimate_ccf",
  "arguments": {
    "vaf": 0.6,
    "purity": 0.8,
    "tumorCopyNumber": 2,
    "multiplicity": 1
  }
}
```

**Response:**

```json
{
  "ccf": 1.0,
  "rawCcf": 1.5
}
```

TestSpec D079 (ONCO-CCF-001 M5): the capped value is 1 while the raw 1.5 shows the allele fraction is higher than one clonal copy can explain.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Landau, D. A. et al. (2013). Evolution and impact of subclonal mutations in chronic lymphocytic leukemia. *Cell* 152(4):714-726.
- Carter, S. L. et al. (2012). Absolute quantification of somatic DNA alterations in human cancer (ABSOLUTE). *Nature Biotechnology* 30(5):413-421.

## See Also

- [classify_clonality](classify_clonality.md)
- [cluster_ccf_values](cluster_ccf_values.md)
