# identify_amplified_oncogenes_by_region

Oncogenes whose locus overlaps an amplified region.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_amplified_oncogenes_by_region` |
| **Title** | Oncology — Identify Amplified Oncogenes by Region |
| **Method ID** | `OncologyAnalyzer.IdentifyAmplifiedOncogenes` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyAmplifiedOncogenesByRegion` |
| **Backing unit** | ONCO-CNA-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Intersects the amplified regions with the gene loci of the panel and returns the distinct symbols of the genes they overlap. The bundled panel holds the recurrently amplified oncogenes with their reference coordinates; a caller-supplied `genePanel` **replaces** it rather than extending it, and an empty panel is rejected.

Overlap is inclusive at both ends, so a region that touches the first or last base of a gene counts; a chromosome name may carry a `chr` prefix.

`end` must be at least `start`, so a single-base region is legal.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.IdentifyAmplifiedOncogenesByRegion`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.IdentifyAmplifiedOncogenes`)
- Algorithm doc: [Focal_Amplification_Detection.md](../../../algorithms/Oncology/Focal_Amplification_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-002-Evidence.md](../../../Evidence/ONCO-CNA-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S132 / D132 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `amplifiedRegions` | array | Yes | The amplified regions, each with chromosome, start and end in reference coordinates. |
| `genePanel` | array | No | Optional gene panel that REPLACES the bundled one; omit for the bundled oncogene panel. An empty panel is rejected. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `genes` | array | The symbols of the overlapped oncogenes. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A region end is below its start, or a chromosome name is empty. |
| 1001 | A replacement gene panel was given but holds no gene. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A region covering the ERBB2 locus

**User Prompt:**
> Which oncogenes does an amplification of chr17:39,730,426-39,800,000 hit?

**Expected Tool Call:**

```json
{
  "tool": "identify_amplified_oncogenes_by_region",
  "arguments": {
    "amplifiedRegions": [
      {
        "chromosome": "17",
        "start": 39730426,
        "end": 39800000
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "ERBB2"
  ]
}
```

TestSpec D132 (ONCO-CNA-002 M7): the region starts on the first base of ERBB2 in the bundled panel.

### Example 2: One base past the gene end

**Expected Tool Call:**

```json
{
  "tool": "identify_amplified_oncogenes_by_region",
  "arguments": {
    "amplifiedRegions": [
      {
        "chromosome": "17",
        "start": 39730427,
        "end": 39800000
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": []
}
```

TestSpec D132 (ONCO-CNA-002 B1): the ERBB2 locus of the bundled panel ends at 39,730,426, so a region starting one base later no longer overlaps it.

### Example 3: A wide 12q region hits two oncogenes

**Expected Tool Call:**

```json
{
  "tool": "identify_amplified_oncogenes_by_region",
  "arguments": {
    "amplifiedRegions": [
      {
        "chromosome": "12",
        "start": 57756013,
        "end": 68808172
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "MDM2",
    "CDK4"
  ]
}
```

TestSpec D132 (ONCO-CNA-002 M7).

## Performance

- **Time Complexity:** O(regions x panel)
- **Space Complexity:** O(k)

## References

- Beroukhim, R. et al. (2010). The landscape of somatic copy-number alteration across human cancers. *Nature* 463(7283):899-905.
- Mermel, C. H. et al. (2011). GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biology* 12(4):R41.

## See Also

- [identify_amplified_oncogenes_by_arm](identify_amplified_oncogenes_by_arm.md)
- [identify_deleted_tumor_suppressors_by_region](identify_deleted_tumor_suppressors_by_region.md)
