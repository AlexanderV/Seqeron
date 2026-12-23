# is_ctdna_detected

Whether the sampling model gives enough confidence to call ctDNA detected.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_ctdna_detected` |
| **Title** | Oncology — Is ctDNA Detected |
| **Method ID** | `OncologyAnalyzer.IsCtDnaDetected` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsCtdnaDetected` |
| **Backing unit** | ONCO-CTDNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Applies a confidence threshold to the CAPP-Seq detection probability: the sample is called detected when 1 - exp(-n x d x k) reaches `minDetectionProbability`.

`requireExpectedMolecule` adds a stricter caller rule - at least one expected mutant molecule (lambda >= 1) - which is **not** part of the published model and is off by default.

This is a power statement about the library, not a variant call: it says whether such a sample could be expected to show the mutation, not whether any mutant read was seen.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.IsCtdnaDetected`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.IsCtDnaDetected`)
- Algorithm doc: [CtDNA_Analysis.md](../../../algorithms/Oncology/CtDNA_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CTDNA-001-Evidence.md](../../../Evidence/ONCO-CTDNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S137 / D137 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomeEquivalents` | integer | Yes | Sequenced haploid genome equivalents n (>= 0). |
| `mutantAlleleFraction` | number | Yes | Mutant allele fraction d in [0, 1] (finite). |
| `reporterCount` | integer | No | Number of independent tumour reporters k (>= 1); library default 1. |
| `minDetectionProbability` | number | No | Minimum detection probability in (0, 1]; library default 0.95. |
| `requireExpectedMolecule` | boolean | No | true also requires at least one expected mutant molecule (lambda >= 1), a stricter caller rule that is not part of the published model; library default false. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isDetected` | boolean | Whether the detection probability reaches the threshold. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The genome equivalents are negative, or the reporter count is below 1. |
| 1001 | The mutant allele fraction is outside [0, 1], or the minimum detection probability is outside (0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A well-powered library

**User Prompt:**
> Can I call ctDNA detected at 0.1 % with 15,000 genome equivalents and 95 % confidence?

**Expected Tool Call:**

```json
{
  "tool": "is_ctdna_detected",
  "arguments": {
    "genomeEquivalents": 15000,
    "mutantAlleleFraction": 0.001,
    "reporterCount": 1,
    "minDetectionProbability": 0.95
  }
}
```

**Response:**

```json
{
  "isDetected": true
}
```

TestSpec D137 (ONCO-CTDNA-001 M7): the detection probability 0.9999997 clears 0.95.

### Example 2: An underpowered library

**Expected Tool Call:**

```json
{
  "tool": "is_ctdna_detected",
  "arguments": {
    "genomeEquivalents": 1000,
    "mutantAlleleFraction": 0.001,
    "reporterCount": 1,
    "minDetectionProbability": 0.95
  }
}
```

**Response:**

```json
{
  "isDetected": false
}
```

TestSpec D137 (ONCO-CTDNA-001 M8): 0.632 is below 0.95, so the sample cannot support a confident call.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- US Patent 11,085,084 B2 (Stanford University / CAPP-Seq): the probability of observing at least one tumour reporter in cfDNA.
- Newman, A. M. et al. (2014). An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage (CAPP-Seq). *Nature Medicine* 20(5):548-554.

## See Also

- [ctdna_detection_probability](ctdna_detection_probability.md)
- [expected_mutant_molecules](expected_mutant_molecules.md)
