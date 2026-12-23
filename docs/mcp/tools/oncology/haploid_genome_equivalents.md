# haploid_genome_equivalents

Convert a cfDNA input mass in nanograms into haploid genome equivalents.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `haploid_genome_equivalents` |
| **Title** | Oncology — Haploid Genome Equivalents |
| **Method ID** | `OncologyAnalyzer.HaploidGenomeEquivalents` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.HaploidGenomeEquivalents` |
| **Backing unit** | ONCO-CTDNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Turns the measured cfDNA input of a library into the sampling parameter n of the CAPP-Seq detection model. One haploid human genome weighs 3.3 picograms, so a nanogram of cfDNA holds about 303 haploid genome equivalents.

This is the molecule count available **before** library preparation; conversion losses and deduplication reduce the number that is actually sequenced.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.HaploidGenomeEquivalents`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.HaploidGenomeEquivalents`)
- Algorithm doc: [CtDNA_Analysis.md](../../../algorithms/Oncology/CtDNA_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CTDNA-001-Evidence.md](../../../Evidence/ONCO-CTDNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S118 / D118 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `cfDnaNanograms` | number | Yes | cfDNA input mass in nanograms (finite, >= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `genomeEquivalents` | number | Haploid genome equivalents of the input mass. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The input mass is not finite, or is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One nanogram of cfDNA

**User Prompt:**
> How many genome equivalents is 1 ng of cfDNA?

**Expected Tool Call:**

```json
{
  "tool": "haploid_genome_equivalents",
  "arguments": {
    "cfDnaNanograms": 1.0
  }
}
```

**Response:**

```json
{
  "genomeEquivalents": 303.03030303030306
}
```

TestSpec D118 (ONCO-CTDNA-001 M11): 1000 pg / 3.3 pg per haploid genome.

### Example 2: No input

**Expected Tool Call:**

```json
{
  "tool": "haploid_genome_equivalents",
  "arguments": {
    "cfDnaNanograms": 0
  }
}
```

**Response:**

```json
{
  "genomeEquivalents": 0.0
}
```

TestSpec D118 (ONCO-CTDNA-001 B2).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Diehl, F. et al. (2008). Circulating mutant DNA to assess tumor dynamics. *Nature Medicine* 14(9):985-990 (cfDNA mass to genome equivalents).
- Newman, A. M. et al. (2014). An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage (CAPP-Seq). *Nature Medicine* 20(5):548-554.

## See Also

- [ctdna_detection_probability](ctdna_detection_probability.md)
- [expected_mutant_molecules](expected_mutant_molecules.md)
