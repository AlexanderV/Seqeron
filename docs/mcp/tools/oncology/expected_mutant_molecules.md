# expected_mutant_molecules

Expected number of mutant molecules in a cfDNA library (the Poisson mean).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `expected_mutant_molecules` |
| **Title** | Oncology — Expected Mutant Molecules |
| **Method ID** | `OncologyAnalyzer.ExpectedMutantMolecules` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ExpectedMutantMolecules` |
| **Backing unit** | ONCO-CTDNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The Poisson mean of the CAPP-Seq sampling model, reported on its own so an assay can be sized before any sequencing: how many mutant molecules the library is expected to contain at a given input mass and tumour fraction.

A library with no input (n = 0) or no tumour signal (d = 0) has an expectation of 0.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.ExpectedMutantMolecules`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.ExpectedMutantMolecules`)
- Algorithm doc: [CtDNA_Analysis.md](../../../algorithms/Oncology/CtDNA_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CTDNA-001-Evidence.md](../../../Evidence/ONCO-CTDNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S095 / D095 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomeEquivalents` | integer | Yes | Sequenced haploid genome equivalents n (>= 0). |
| `mutantAlleleFraction` | number | Yes | Mutant allele fraction d in [0, 1] (finite). |
| `reporterCount` | integer | No | Number of independent tumour reporters k (>= 1); library default 1. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `expectedMutantMolecules` | number | lambda = n x d x k. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The genome equivalents are negative, or the reporter count is below 1. |
| 1001 | The mutant allele fraction is not finite, or is outside [0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One reporter at 0.1 % in 15000 genome equivalents

**User Prompt:**
> How many mutant molecules do I expect from 15,000 genome equivalents at 0.1 %?

**Expected Tool Call:**

```json
{
  "tool": "expected_mutant_molecules",
  "arguments": {
    "genomeEquivalents": 15000,
    "mutantAlleleFraction": 0.001,
    "reporterCount": 1
  }
}
```

**Response:**

```json
{
  "expectedMutantMolecules": 15.0
}
```

TestSpec D095 (ONCO-CTDNA-001 M4): 15000 x 0.001 x 1; ten reporters give 150.

### Example 2: An empty library

**Expected Tool Call:**

```json
{
  "tool": "expected_mutant_molecules",
  "arguments": {
    "genomeEquivalents": 0,
    "mutantAlleleFraction": 0.001
  }
}
```

**Response:**

```json
{
  "expectedMutantMolecules": 0.0
}
```

TestSpec D095 (ONCO-CTDNA-001 B1).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- US Patent 11,085,084 B2 (Stanford University / CAPP-Seq): the probability of observing at least one tumour reporter in cfDNA.
- Newman, A. M. et al. (2014). An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage (CAPP-Seq). *Nature Medicine* 20(5):548-554.

## See Also

- [ctdna_detection_probability](ctdna_detection_probability.md)
- [haploid_genome_equivalents](haploid_genome_equivalents.md)
