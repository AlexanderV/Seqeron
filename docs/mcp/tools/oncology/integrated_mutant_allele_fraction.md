# integrated_mutant_allele_fraction

INVAR2 background-subtracted, depth-weighted integrated mutant allele fraction (IMAFv2).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `integrated_mutant_allele_fraction` |
| **Title** | Oncology — Integrated Mutant Allele Fraction |
| **Method ID** | `OncologyAnalyzer.IntegratedMutantAlleleFraction` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IntegratedMutantAlleleFraction` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Aggregates the tracked patient-specific loci into one tumour-fraction estimate. Unlike the plain read-pooled fraction of `detect_mrd`, IMAFv2 subtracts each locus's background error rate from its observed signal and normalises by the tumour allele fraction, so loci whose variant is subclonal in the tumour do not drag the estimate down.

Every locus needs a plasma read pair, a tumour allele fraction in [0, 1] and a background error rate in [0, 1).

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.IntegratedMutantAlleleFraction`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.IntegratedMutantAlleleFraction`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S135 / D135 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `loci` | array | Yes | Tracked patient-specific loci with plasma reads, tumour allele fraction and background error rate. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `integratedMutantAlleleFraction` | number | The IMAFv2 estimate of the sample. |

## Errors

| Code | Message |
|------|---------|
| 1001 | There cannot be more mutant reads than covering reads. |
| 1001 | A fraction in [0, 1] is required, or a background error rate must be a finite value in [0, 1). |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Two loci at 5 % and 2 % plasma signal

**User Prompt:**
> What is the IMAF of loci with 50/1000 and 20/1000 reads at tumour AF 0.5 and background 0.01?

**Expected Tool Call:**

```json
{
  "tool": "integrated_mutant_allele_fraction",
  "arguments": {
    "loci": [
      {
        "plasmaAltReads": 50,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.5,
        "backgroundErrorRate": 0.01
      },
      {
        "plasmaAltReads": 20,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.5,
        "backgroundErrorRate": 0.01
      }
    ]
  }
}
```

**Response:**

```json
{
  "integratedMutantAlleleFraction": 0.025
}
```

TestSpec D135 (ONCO-MRD-001 M33): the pooled signal is background-subtracted and divided by the tumour allele fraction, which is why 0.025 is lower than the raw pooled 0.035.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(1)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_invar_signal](estimate_invar_signal.md)
- [detect_mrd](detect_mrd.md)
