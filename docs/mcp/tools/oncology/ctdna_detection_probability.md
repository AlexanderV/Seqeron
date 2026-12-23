# ctdna_detection_probability

Poisson probability of seeing at least one mutant molecule in a cfDNA sample.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `ctdna_detection_probability` |
| **Title** | Oncology — ctDNA Detection Probability |
| **Method ID** | `OncologyAnalyzer.CtDnaDetectionProbability` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CtdnaDetectionProbability` |
| **Backing unit** | ONCO-CTDNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The CAPP-Seq sampling model: with n haploid genome equivalents in the library, a mutant allele fraction d and k independent reporters, the expected number of mutant molecules is n x d x k and the chance of sampling at least one of them is 1 - exp(-n x d x k).

This is the sampling limit of the assay only. It says nothing about sequencing error, deduplication or the caller's own detection rule - `is_ctdna_detected` applies a probability threshold to this value.

`genomeEquivalents` must be non-negative, `mutantAlleleFraction` a finite value in [0, 1] and `reporterCount` at least 1.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.CtdnaDetectionProbability`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.CtDnaDetectionProbability`)
- Algorithm doc: [CtDNA_Analysis.md](../../../algorithms/Oncology/CtDNA_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CTDNA-001-Evidence.md](../../../Evidence/ONCO-CTDNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S058 / D058 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomeEquivalents` | integer | Yes | Sequenced haploid genome equivalents n (>= 0). |
| `mutantAlleleFraction` | number | Yes | Mutant allele fraction d in [0, 1] (finite). |
| `reporterCount` | integer | No | Number of independent tumour reporters k (>= 1); library default 1. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `detectionProbability` | number | 1 - exp(-n x d x k), in [0, 1]. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The genome equivalents are negative, or the reporter count is below 1. |
| 1001 | The mutant allele fraction is not finite, or is outside [0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: 15000 genome equivalents at a mutant fraction of 0.1 %

**User Prompt:**
> What is the chance of detecting ctDNA at 0.1 % from 15,000 genome equivalents?

**Expected Tool Call:**

```json
{
  "tool": "ctdna_detection_probability",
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
  "detectionProbability": 0.9999996940976795
}
```

TestSpec D058 (ONCO-CTDNA-001 M1): lambda = 15 expected mutant molecules, so 1 - exp(-15) is essentially certain detection.

### Example 2: A thousand genome equivalents

**Expected Tool Call:**

```json
{
  "tool": "ctdna_detection_probability",
  "arguments": {
    "genomeEquivalents": 1000,
    "mutantAlleleFraction": 0.001,
    "reporterCount": 1
  }
}
```

**Response:**

```json
{
  "detectionProbability": 0.6321205588285577
}
```

TestSpec D058 (ONCO-CTDNA-001 M2): lambda = 1, so 1 - 1/e; ten reporters at the same input raise it to 1 - exp(-10).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- US Patent 11,085,084 B2 (Stanford University / CAPP-Seq): the probability of observing at least one tumour reporter in cfDNA.
- Newman, A. M. et al. (2014). An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage (CAPP-Seq). *Nature Medicine* 20(5):548-554.

## See Also

- [expected_mutant_molecules](expected_mutant_molecules.md)
- [is_ctdna_detected](is_ctdna_detected.md)
- [haploid_genome_equivalents](haploid_genome_equivalents.md)
