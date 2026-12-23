# predict_fusion_protein

Chimeric coding sequence, peptide and frame effect of a fusion junction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `predict_fusion_protein` |
| **Title** | Oncology — Predict Fusion Protein |
| **Method ID** | `OncologyAnalyzer.PredictFusionProtein` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.PredictFusionProtein` |
| **Backing unit** | ONCO-FUSION-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Joins the first `fivePrimeCodingBases` bases of the 5' partner's coding sequence to the 3' partner's coding sequence read from its start phase, then translates the chimeric coding sequence with NCBI translation table 1. The peptide is truncated at the first stop codon, as AGFusion's `protein[0:find('*')]` does, and `hasPrematureStop` records that a stop appeared before the end of the open reading frame.

`effect` is the Arriba `reading_frame` verdict of the junction, which is about the 3' partner's native frame: a junction off the codon boundary is `OutOfFrame` even when the chimeric coding sequence happens to translate cleanly.

Both coding sequences must contain only A, C, G and T; the 5' coding-base count may not exceed the supplied 5' coding sequence; `threePrimeStartPhase` must be 0, 1 or 2.

## Core Documentation Reference

- MCP binding: [OncologyTools.Fusions.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Fusions.cs) (`OncologyTools.PredictFusionProtein`)
- Library member: [OncologyAnalyzer.Fusions.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs) (`OncologyAnalyzer.PredictFusionProtein`)
- Algorithm doc: [Fusion_Breakpoint_Analysis.md](../../../algorithms/Oncology/Fusion_Breakpoint_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-FUSION-003-Evidence.md](../../../Evidence/ONCO-FUSION-003-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S162 / D162 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fusion` | object | Yes | The fusion junction; its 5' coding-base count is the prefix length and its 3' start phase the suffix start. |
| `fivePrimeCds` | string | Yes | Coding sequence of the 5' partner: A, C, G and T only. |
| `threePrimeCds` | string | Yes | Coding sequence of the 3' partner: A, C, G and T only. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `chimericCds` | string | The chimeric coding sequence: the 5' prefix joined to the 3' suffix. |
| `peptide` | string | The translated peptide, truncated at the first stop codon. |
| `effect` | string | Frame-effect name (`BreakpointFrameStatus`): InFrame, OutOfFrame, StopCodon or NotPredicted. |
| `hasPrematureStop` | boolean | Whether a stop codon occurs before the end of the open reading frame. |
| `inFrameWithMutation` | boolean | Whether the junction is in frame but carries a mutated codon. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A coding sequence carries a character other than A, C, G or T. |
| 1001 | The 5' coding-base count exceeds the supplied 5' coding sequence. |
| 1001 | A coding-start phase is a codon offset of 0, 1 or 2, or a breakpoint-site name is unknown. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: ATGAAA | GATGGT translates to MKDG

**User Prompt:**
> What protein does a fusion of ATGAAA (6 coding bases) with GATGGT at phase 0 give?

**Expected Tool Call:**

```json
{
  "tool": "predict_fusion_protein",
  "arguments": {
    "fusion": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "site5Prime": "Cds",
      "site3Prime": "Cds",
      "fivePrimeCodingBases": 6,
      "threePrimeStartPhase": 0
    },
    "fivePrimeCds": "ATGAAA",
    "threePrimeCds": "GATGGT"
  }
}
```

**Response:**

```json
{
  "chimericCds": "ATGAAAGATGGT",
  "peptide": "MKDG",
  "effect": "InFrame",
  "hasPrematureStop": false,
  "inFrameWithMutation": false
}
```

TestSpec D162 (ONCO-FUSION-003 M8): ATG = M, AAA = K, GAT = D, GGT = G (NCBI table 1); (6 - 0) mod 3 == 0.

### Example 2: A stop codon in the 3' partner truncates the peptide

**Expected Tool Call:**

```json
{
  "tool": "predict_fusion_protein",
  "arguments": {
    "fusion": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "site5Prime": "Cds",
      "site3Prime": "Cds",
      "fivePrimeCodingBases": 6,
      "threePrimeStartPhase": 0
    },
    "fivePrimeCds": "ATGAAA",
    "threePrimeCds": "GATTAAGGT"
  }
}
```

**Response:**

```json
{
  "chimericCds": "ATGAAAGATTAAGGT",
  "peptide": "MKD",
  "effect": "InFrame",
  "hasPrematureStop": true,
  "inFrameWithMutation": false
}
```

TestSpec D162 (ONCO-FUSION-003 M9 / S1): TAA is a stop codon, so the peptide ends at MKD and the Arriba stop-codon signal is set.

### Example 3: A mid-codon junction is out of frame

**Expected Tool Call:**

```json
{
  "tool": "predict_fusion_protein",
  "arguments": {
    "fusion": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "site5Prime": "Cds",
      "site3Prime": "Cds",
      "fivePrimeCodingBases": 4,
      "threePrimeStartPhase": 0
    },
    "fivePrimeCds": "ATGA",
    "threePrimeCds": "AAGGT"
  }
}
```

**Response:**

```json
{
  "chimericCds": "ATGAAAGGT",
  "peptide": "MKG",
  "effect": "OutOfFrame",
  "hasPrematureStop": false,
  "inFrameWithMutation": false
}
```

TestSpec D162 (ONCO-FUSION-003 M10): (4 - 0) mod 3 == 1, so the 3' partner is read frameshifted even though the 9-base chimeric CDS translates cleanly to MKG.

## Performance

- **Time Complexity:** O(len(chimeric CDS))
- **Space Complexity:** O(len(chimeric CDS))

## References

- Murphy, C. and Elemento, O. (2016). AGFusion: annotate and visualize gene fusions. *bioRxiv* 080903 (`model.py`).
- Uhrig, S. et al. (2021). Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448-460.
- NCBI. The Genetic Codes, translation table 1 (standard code).

## See Also

- [analyze_fusion_breakpoint](analyze_fusion_breakpoint.md)
- [fusion_is_in_frame](fusion_is_in_frame.md)
