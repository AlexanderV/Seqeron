# deconstruct_ziggurat

GISTIC2 ziggurat deconstruction of a cohort segmentation into amplitude events.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `deconstruct_ziggurat` |
| **Title** | Oncology — Deconstruct Ziggurat |
| **Method ID** | `OncologyAnalyzer.DeconstructZiggurat` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DeconstructZiggurat` |
| **Backing unit** | ONCO-CNA-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Reads a cohort as a marker layout (p-arm and q-arm marker counts per chromosome) plus one marker-indexed segmentation per sample, and decomposes every profile into the nested steps (the 'ziggurat') that make it up. Each event carries its type, amplitude, the levels it steps between, the share of the arm it covers, its GISTIC2 score and the broad arm level it sits on.

`inputIsLog2` says how the segment values are read: as log2 ratios (the default) or as copy-number levels. `cap` bounds the absolute level before the deconstruction, `iterations` is GISTIC2's `niters`, and a sample with more than `maxSegmentsPerSample` segments is dropped and its index reported in `removedSamples`.

`segmentCounts` reports how many segments of each sample were retained, in sample order.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.DeconstructZiggurat`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.DeconstructZiggurat`)
- Algorithm doc: [Focal_Amplification_Detection.md](../../../algorithms/Oncology/Focal_Amplification_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-002-Evidence.md](../../../Evidence/ONCO-CNA-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S066 / D066 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | The marker layout: one entry per chromosome with its p-arm and q-arm marker counts. |
| `samples` | array | Yes | One marker-indexed segmentation per sample; the cohort must hold at least one sample. |
| `inputIsLog2` | boolean | No | true reads the segment values as log2 ratios, false as copy-number levels; library default true. |
| `cap` | number | No | Absolute level cap applied before the deconstruction (> 0); library default 1.5. Raise it to cap higher levels; a cap of 0 would flatten every profile and is rejected. |
| `iterations` | integer | No | GISTIC2 niters, the number of deconstruction passes (>= 1); library default 1. |
| `maxSegmentsPerSample` | integer | No | Segment ceiling above which a sample is dropped (> 0); library default 2500. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `events` | array | Every event of every sample, in the library's order. |
| `segmentCounts` | array | Segments retained per sample, in sample order. |
| `removedSamples` | array | 0-based indices of the samples dropped for exceeding the segment ceiling. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The cohort holds no sample, a marker count is negative, or a segment end marker is below its start marker. |
| 1001 | The cap is not positive, the iteration count is below 1, or the segment ceiling is not positive. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A two-chromosome layout with one sample

**User Prompt:**
> Deconstruct this single-sample segmentation into ziggurat events (values are copy-number levels).

**Expected Tool Call:**

```json
{
  "tool": "deconstruct_ziggurat",
  "arguments": {
    "chromosomes": [
      {
        "chromosome": "1",
        "pArmMarkerCount": 10,
        "qArmMarkerCount": 10
      },
      {
        "chromosome": "2",
        "pArmMarkerCount": 8,
        "qArmMarkerCount": 12
      }
    ],
    "samples": [
      [
        {
          "chromosome": "1",
          "startMarker": 1,
          "endMarker": 3,
          "value": 0.5
        },
        {
          "chromosome": "1",
          "startMarker": 4,
          "endMarker": 6,
          "value": 1.5
        },
        {
          "chromosome": "1",
          "startMarker": 7,
          "endMarker": 10,
          "value": 0.5
        },
        {
          "chromosome": "1",
          "startMarker": 11,
          "endMarker": 20,
          "value": 0.0
        },
        {
          "chromosome": "2",
          "startMarker": 1,
          "endMarker": 20,
          "value": 0.0
        }
      ]
    ],
    "inputIsLog2": false
  }
}
```

**Response:**

```json
{
  "events": [
    {
      "type": "Amplification",
      "sample": 0,
      "chromosome": "1",
      "startMarker": 4,
      "endMarker": 6,
      "amplitude": 1.0,
      "startLevel": 0.5,
      "endLevel": 1.5,
      "armFraction": 0.3,
      "score": -0.9241382834507913,
      "armLevel": 0.0
    },
    {
      "type": "Amplification",
      "sample": 0,
      "chromosome": "1",
      "startMarker": 1,
      "endMarker": 10,
      "amplitude": 0.5,
      "startLevel": 0.0,
      "endLevel": 0.5,
      "armFraction": 1.0,
      "score": -9.441531454869695,
      "armLevel": 0.0
    }
  ],
  "segmentCounts": [
    5
  ],
  "removedSamples": []
}
```

TestSpec D066 (ONCO-CNA-002 R1): the profile is two nested steps - a 3-marker step from 0.5 to 1.5 covering 30 % of the 10-marker p arm, and the 10-marker base step from 0 to 0.5 covering the whole arm.

## Performance

- **Time Complexity:** O(samples x segments log segments)
- **Space Complexity:** O(samples x segments)

## References

- Mermel, C. H. et al. (2011). GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biology* 12(4):R41.
- Beroukhim, R. et al. (2010). The landscape of somatic copy-number alteration across human cancers. *Nature* 463(7283):899-905.

## See Also

- [detect_focal_amplification_events](detect_focal_amplification_events.md)
- [detect_focal_amplifications](detect_focal_amplifications.md)
