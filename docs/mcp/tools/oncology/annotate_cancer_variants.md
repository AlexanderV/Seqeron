# annotate_cancer_variants

AMP/ASCO/CAP tier of every variant of a batch, in input order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `annotate_cancer_variants` |
| **Title** | Oncology — Annotate Cancer Variants |
| **Method ID** | `OncologyAnalyzer.AnnotateCancerVariants` |
| **Binding** | `OncologyTools.AnnotateCancerVariants` |
| **Backing unit** | ONCO-ANNOT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The batch form of [classify_variant_tier](classify_variant_tier.md): one annotation per input variant, in input order, each echoing the variant it describes beside its tier. TestSpec D007 pins a mixed batch of a level-A, a level-C, a common population SNP and a rare variant of unknown significance to the tiers I, II, IV, III in that order.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.AnnotateCancerVariants`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.AnnotateCancerVariants`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S007 / D007)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | The variants with their gene, protein change, clinical evidence level, population MAF and cancer / benign evidence flags. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `annotations` | object[] | One annotation per input variant, in input order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null variant list or null entry; an empty gene symbol or protein change; a population minor allele frequency outside [0, 1] or not finite; an unknown evidence-level name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Mixed batch of four variants (TestSpec D007)

**User Prompt:**
> Assign AMP/ASCO/CAP tiers to these four variants.

**Expected Tool Call:**

```json
{
  "tool": "annotate_cancer_variants",
  "arguments": {
    "variants": [
      {
        "gene": "BRAF",
        "proteinChange": "p.V600E",
        "evidenceLevel": "A",
        "populationMaf": 0.0,
        "hasCancerAssociation": true
      },
      {
        "gene": "ERBB2",
        "proteinChange": "p.L755S",
        "evidenceLevel": "C",
        "populationMaf": 0.0,
        "hasCancerAssociation": true
      },
      {
        "gene": "OR4F5",
        "proteinChange": "p.A10T",
        "evidenceLevel": "None",
        "populationMaf": 0.1,
        "hasCancerAssociation": false
      },
      {
        "gene": "ZNF492",
        "proteinChange": "p.R50Q",
        "evidenceLevel": "None",
        "populationMaf": 0.0001,
        "hasCancerAssociation": false
      }
    ]
  }
}
```

**Response:**

```json
{
  "annotations": [
    {
      "variant": {
        "gene": "BRAF",
        "proteinChange": "p.V600E",
        "evidenceLevel": "A",
        "populationMaf": 0.0,
        "hasCancerAssociation": true,
        "hasBenignEvidence": false
      },
      "tier": "TierI_StrongClinicalSignificance"
    },
    {
      "variant": {
        "gene": "ERBB2",
        "proteinChange": "p.L755S",
        "evidenceLevel": "C",
        "populationMaf": 0.0,
        "hasCancerAssociation": true,
        "hasBenignEvidence": false
      },
      "tier": "TierII_PotentialClinicalSignificance"
    },
    {
      "variant": {
        "gene": "OR4F5",
        "proteinChange": "p.A10T",
        "evidenceLevel": "None",
        "populationMaf": 0.1,
        "hasCancerAssociation": false,
        "hasBenignEvidence": false
      },
      "tier": "TierIV_BenignOrLikelyBenign"
    },
    {
      "variant": {
        "gene": "ZNF492",
        "proteinChange": "p.R50Q",
        "evidenceLevel": "None",
        "populationMaf": 0.0001,
        "hasCancerAssociation": false,
        "hasBenignEvidence": false
      },
      "tier": "TierIII_UnknownClinicalSignificance"
    }
  ]
}
```

Tiers [I, II, IV, III] in the input order, count 4 (TestSpec D007, ONCO-ANNOT-001 M11).

## Performance

- **Time Complexity:** O(n) in the variants
- **Space Complexity:** O(n)

## References

- Li, M. M. et al. (2017). Standards and guidelines for the interpretation and reporting of sequence variants in cancer (AMP/ASCO/CAP). *Journal of Molecular Diagnostics* 19(1):4-23.

## See Also

- [classify_variant_tier](classify_variant_tier.md), [get_cosmic_annotation](get_cosmic_annotation.md)
