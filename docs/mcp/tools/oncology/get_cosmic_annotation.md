# get_cosmic_annotation

Look a variant up in a caller-supplied COSMIC catalogue.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `get_cosmic_annotation` |
| **Title** | Oncology — Get COSMIC Annotation |
| **Method ID** | `OncologyAnalyzer.GetCOSMICAnnotation` |
| **Binding** | `OncologyTools.GetCosmicAnnotation` |
| **Backing unit** | ONCO-ANNOT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

A lookup in the caller's own COSMIC catalogue: only the gene and the protein change of the variant are used as the key. This server bundles no COSMIC data — the catalogue is passed in as a map whose keys are the gene and the protein change joined by a vertical bar, e.g. `"BRAF|p.V600E"`. A variant that is not catalogued returns an explicit JSON `null` (TestSpec D114).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.GetCosmicAnnotation`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.GetCOSMICAnnotation`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S114 / D114)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variant` | object | Yes | The variant to look up; only its gene and protein change are used. |
| `cosmicCatalog` | object (gene\|change to id) | Yes | The caller's COSMIC catalogue: each key is the gene and the protein change joined by a vertical bar, e.g. "BRAF|p.V600E", and each value the COSMIC identifier. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `cosmicId` | string \| null | The catalogued COSMIC identifier, or null when the variant is not catalogued. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null variant or catalogue; an empty gene symbol or protein change; a population minor allele frequency outside [0, 1]; a catalogue key that is not a gene and a protein change joined by a vertical bar. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Catalogued variant

**User Prompt:**
> Does my COSMIC table have an identifier for BRAF p.V600E?

**Expected Tool Call:**

```json
{
  "tool": "get_cosmic_annotation",
  "arguments": {
    "variant": {
      "gene": "BRAF",
      "proteinChange": "p.V600E",
      "evidenceLevel": "A",
      "populationMaf": 0.0,
      "hasCancerAssociation": true
    },
    "cosmicCatalog": {
      "BRAF|p.V600E": "COSM476"
    }
  }
}
```

**Response:**

```json
{
  "cosmicId": "COSM476"
}
```

The identifier is whatever the caller's own catalogue holds for that key; the tool adds no data of its own.

### Example 2: Variant absent from the catalogue (TestSpec D114)

**Expected Tool Call:**

```json
{
  "tool": "get_cosmic_annotation",
  "arguments": {
    "variant": {
      "gene": "ERBB2",
      "proteinChange": "p.L755S",
      "evidenceLevel": "C",
      "populationMaf": 0.0,
      "hasCancerAssociation": true
    },
    "cosmicCatalog": {
      "BRAF|p.V600E": "COSM476"
    }
  }
}
```

**Response:**

```json
{
  "cosmicId": null
}
```

## Performance

- **Time Complexity:** O(k) to build the map, O(1) to look up
- **Space Complexity:** O(k)

## References

- Tate, J. G. et al. (2019). COSMIC: the Catalogue Of Somatic Mutations In Cancer. *Nucleic Acids Research* 47(D1):D941-D947.
- Li, M. M. et al. (2017). Standards and guidelines for the interpretation and reporting of sequence variants in cancer (AMP/ASCO/CAP). *Journal of Molecular Diagnostics* 19(1):4-23.

## See Also

- [classify_variant_tier](classify_variant_tier.md), [annotate_cancer_variants](annotate_cancer_variants.md)
