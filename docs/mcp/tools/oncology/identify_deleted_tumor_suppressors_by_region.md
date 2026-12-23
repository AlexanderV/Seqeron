# identify_deleted_tumor_suppressors_by_region

Tumour suppressors whose locus overlaps a deleted region.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_deleted_tumor_suppressors_by_region` |
| **Title** | Oncology — Identify Deleted Tumour Suppressors by Region |
| **Method ID** | `OncologyAnalyzer.IdentifyDeletedTumorSuppressors` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyDeletedTumorSuppressorsByRegion` |
| **Backing unit** | ONCO-CNA-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Intersects the deleted regions with the gene loci of the panel and returns the distinct symbols. A caller-supplied `genePanel` **replaces** the bundled tumour-suppressor panel rather than extending it, and an empty panel is rejected.

Overlap is inclusive at both ends and `end` may equal `start`, so a single-base region that falls inside a gene still reports it.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.IdentifyDeletedTumorSuppressorsByRegion`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.IdentifyDeletedTumorSuppressors`)
- Algorithm doc: [Homozygous_Deletion_Detection.md](../../../algorithms/Oncology/Homozygous_Deletion_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-003-Evidence.md](../../../Evidence/ONCO-CNA-003-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S135a / D135a (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `deletedRegions` | array | Yes | The deleted regions, each with chromosome, start and end in reference coordinates. |
| `genePanel` | array | No | Optional gene panel that REPLACES the bundled one; omit for the bundled tumour-suppressor panel. An empty panel is rejected. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `genes` | array | The symbols of the overlapped tumour suppressors. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A region end is below its start, or a chromosome name is empty. |
| 1001 | A replacement gene panel was given but holds no gene. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A wide chromosome-17 deletion hits TP53 and BRCA1

**User Prompt:**
> Which tumour suppressors does a deletion of chr17:7,000,000-50,000,000 hit?

**Expected Tool Call:**

```json
{
  "tool": "identify_deleted_tumor_suppressors_by_region",
  "arguments": {
    "deletedRegions": [
      {
        "chromosome": "17",
        "start": 7000000,
        "end": 50000000
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "TP53",
    "BRCA1"
  ]
}
```

TestSpec D135a (ONCO-CNA-003 M5).

### Example 2: A single-base region inside BRCA2

**Expected Tool Call:**

```json
{
  "tool": "identify_deleted_tumor_suppressors_by_region",
  "arguments": {
    "deletedRegions": [
      {
        "chromosome": "13",
        "start": 32315474,
        "end": 32315474
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "BRCA2"
  ]
}
```

TestSpec D135a (ONCO-CNA-003 M5): a region whose end equals its start is legal and still overlaps the gene.

### Example 3: One base short of the CDKN2A locus

**Expected Tool Call:**

```json
{
  "tool": "identify_deleted_tumor_suppressors_by_region",
  "arguments": {
    "deletedRegions": [
      {
        "chromosome": "9",
        "start": 1,
        "end": 21967752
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

TestSpec D135a (ONCO-CNA-003 B1): the bundled CDKN2A locus starts at 21,967,753, so a region ending one base earlier does not overlap it.

## Performance

- **Time Complexity:** O(regions x panel)
- **Space Complexity:** O(k)

## References

- Beroukhim, R. et al. (2010). The landscape of somatic copy-number alteration across human cancers. *Nature* 463(7283):899-905.

## See Also

- [identify_deleted_tumor_suppressors_by_arm](identify_deleted_tumor_suppressors_by_arm.md)
- [identify_amplified_oncogenes_by_region](identify_amplified_oncogenes_by_region.md)
