# estimate_context_backgrounds

Per-trinucleotide-context background error rates from off-target reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_context_backgrounds` |
| **Title** | Oncology — Estimate INVAR Context Backgrounds |
| **Method ID** | `OncologyAnalyzer.EstimateContextBackgrounds` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateContextBackgrounds` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Estimates the sequencing-error background of each mutation class in its trinucleotide context, from reads that fall outside the tracked loci. A context and its reverse complement are the same mutational class, so the records of both are merged (a G>A in CGT counts towards A[C>T]G).

Records that fail the both-strands filter or carry `locusNoisePass` false are dropped, including their depth. A class whose records are all dropped has no estimate at all and is **omitted** from the result rather than reported as 0 - that is INVAR2's `NA` (Evidence INV-7).

The contexts are the keys of the `backgrounds` object, written in the INVAR2 `A[C>T]G` form.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.EstimateContextBackgrounds`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.EstimateContextBackgrounds`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S080 / D080 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `observations` | array | Yes | Off-target observations: reference base, alternate base (omit for a reference-only depth row), trinucleotide context whose middle base is the reference base, strand-wise mutant reads and depth. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `backgrounds` | object | One entry per mutation class and trinucleotide context, keyed by the context (e.g. A[C>T]G), each with its mutationContext, mutantReads, depth and backgroundErrorRate. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A base is not a single A, C, G or T, or the trinucleotide's middle base is not the reference base. |
| 1001 | A mutant-read count exceeds the covering reads, or a count is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A class whose only record is strand-biased

**User Prompt:**
> Estimate the context background from a single forward-only A[C>T]G record.

**Expected Tool Call:**

```json
{
  "tool": "estimate_context_backgrounds",
  "arguments": {
    "observations": [
      {
        "referenceBase": "C",
        "alternateBase": "T",
        "trinucleotide": "ACG",
        "altForwardReads": 4,
        "altReverseReads": 0,
        "totalReads": 1000
      }
    ]
  }
}
```

**Response:**

```json
{
  "backgrounds": {}
}
```

TestSpec D080 (ONCO-MRD-001 M36): the record fails the both-strands filter and nothing is left to estimate, so the class is omitted entirely (INVAR2 NA).

### Example 2: The INVAR2 oracle cohort

**Expected Tool Call:**

```json
{
  "tool": "estimate_context_backgrounds",
  "arguments": {
    "observations": [
      {
        "referenceBase": "C",
        "trinucleotide": "ACG",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 10000
      },
      {
        "referenceBase": "C",
        "alternateBase": "T",
        "trinucleotide": "ACG",
        "altForwardReads": 3,
        "altReverseReads": 2,
        "totalReads": 5000
      },
      {
        "referenceBase": "C",
        "alternateBase": "T",
        "trinucleotide": "ACG",
        "altForwardReads": 4,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "referenceBase": "G",
        "alternateBase": "A",
        "trinucleotide": "CGT",
        "altForwardReads": 1,
        "altReverseReads": 1,
        "totalReads": 3000
      },
      {
        "referenceBase": "G",
        "trinucleotide": "CGT",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 7000
      },
      {
        "referenceBase": "C",
        "alternateBase": "A",
        "trinucleotide": "ACG",
        "altForwardReads": 2,
        "altReverseReads": 2,
        "totalReads": 800,
        "locusNoisePass": false
      },
      {
        "referenceBase": "T",
        "trinucleotide": "ATA",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 900
      },
      {
        "referenceBase": "T",
        "alternateBase": "G",
        "trinucleotide": "ATA",
        "altForwardReads": 1,
        "altReverseReads": 2,
        "totalReads": 100
      },
      {
        "referenceBase": "A",
        "alternateBase": "C",
        "trinucleotide": "TAT",
        "altForwardReads": 5,
        "altReverseReads": 0,
        "totalReads": 50
      },
      {
        "referenceBase": "A",
        "trinucleotide": "TAT",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 450
      }
    ]
  }
}
```

**Response:**

```json
{
  "backgrounds": {
    "A[C>T]G": {
      "mutationContext": "A[C>T]G",
      "mutantReads": 7,
      "depth": 25000,
      "backgroundErrorRate": 0.00028
    },
    "A[T>G]A": {
      "mutationContext": "A[T>G]A",
      "mutantReads": 3,
      "depth": 1450,
      "backgroundErrorRate": 0.0020689655172413794
    }
  }
}
```

TestSpec D080 (ONCO-MRD-001 M36): A[C>T]G pools 5 reads of the ACG record with the 2 reads of the complementary CGT record, over 15,000 + 10,000 reads of depth, while the forward-only ACG record is dropped with its 1000 reads. A[T>G]A keeps the 3 ATA reads over 1000 + 450 reads, the strand-biased complementary TAT record contributing only its reference depth. The result also carries an A[C>A]G entry, whose only mutant record fails the locus-noise filter and whose rate is therefore 0; it is elided here.

## Performance

- **Time Complexity:** O(observations)
- **Space Complexity:** O(contexts)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_locus_background](estimate_locus_background.md)
- [passes_both_strands_filter](passes_both_strands_filter.md)
