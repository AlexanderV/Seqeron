# exclude_sample_mutant_molecules

Remove a sample's own mutant molecules from the pooled size distribution.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `exclude_sample_mutant_molecules` |
| **Title** | Oncology — Exclude Sample Mutant Molecules |
| **Method ID** | `OncologyAnalyzer.ExcludeSampleMutantMolecules` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ExcludeSampleMutantMolecules` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Leave-one-out bookkeeping for the size profile: the pooled mutant length counts include every sample, so scoring a sample against a profile built from them would use its own molecules as their own reference. This tool subtracts the sample's mutant molecules, per fragment length, before the profile is built.

Only mutant molecules are subtracted; wild-type molecules of the sample are left alone. A length whose count drops to 0 stays in the result with the value 0.

A count may not be driven below zero: the pooled distribution must really contain the sample.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.ExcludeSampleMutantMolecules`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.ExcludeSampleMutantMolecules`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S094 / D094 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `pooledMutantCounts` | object | Yes | Mutant molecule counts per fragment length (bp) pooled over all samples, this one included; counts are >= 0. |
| `sampleMolecules` | array | Yes | The (filtered) molecules of the sample under test; only the mutant ones are subtracted. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `counts` | object | The pooled counts with the sample's mutant molecules removed. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A fragment-length count is negative, or the subtraction would drive a count below zero. |
| 1001 | A background error rate is outside [0, 1), or a tumour allele fraction is outside [0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Ten 120 bp and two 170 bp mutant molecules removed

**User Prompt:**
> Take my sample's mutant molecules out of the pooled size distribution.

**Expected Tool Call:**

```json
{
  "tool": "exclude_sample_mutant_molecules",
  "arguments": {
    "pooledMutantCounts": {
      "120": 25,
      "170": 1,
      "180": 7
    },
    "sampleMolecules": [
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 120,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      },
      {
        "isMutant": true,
        "fragmentLength": 170,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.002
      }
    ]
  }
}
```

**Response:**

```json
{
  "counts": {
    "120": 15,
    "170": 0,
    "180": 7
  }
}
```

TestSpec D094 (ONCO-MRD-001 M19): the 120 bp count drops from 25 to 15, the single 170 bp molecule leaves the count at 0 rather than removing the key, and 180 bp is untouched.

## Performance

- **Time Complexity:** O(molecules + lengths)
- **Space Complexity:** O(lengths)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [build_fragment_size_profile](build_fragment_size_profile.md)
- [score_invar_control](score_invar_control.md)
