# classify_variant_tier

Assign the AMP/ASCO/CAP tier of a somatic cancer variant.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_variant_tier` |
| **Title** | Oncology — Classify Variant Tier |
| **Method ID** | `OncologyAnalyzer.ClassifyVariantTier` |
| **Binding** | `OncologyTools.ClassifyVariantTier` |
| **Backing unit** | ONCO-ANNOT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The four-tier system of the AMP/ASCO/CAP 2017 guideline: clinical evidence level A or B gives Tier I (strong clinical significance), level C or D gives Tier II (potential clinical significance), a common population variant gives Tier IV (benign or likely benign), and anything else is Tier III (unknown clinical significance). TestSpec D051 pins level A to Tier I and level C to Tier II.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.ClassifyVariantTier`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.ClassifyVariantTier`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S051 / D051)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variant` | object | Yes | The variant with its gene, protein change, clinical evidence level, population MAF and cancer / benign evidence flags. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tier` | string | Variant tier name: TierI_StrongClinicalSignificance, TierII_PotentialClinicalSignificance, TierIII_UnknownClinicalSignificance or TierIV_BenignOrLikelyBenign. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null variant; an empty gene symbol or protein change; a population minor allele frequency outside [0, 1] or not finite; an unknown evidence-level name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Level A evidence (TestSpec D051)

**User Prompt:**
> Which AMP/ASCO/CAP tier is a BRAF V600E with level A evidence?

**Expected Tool Call:**

```json
{
  "tool": "classify_variant_tier",
  "arguments": {
    "variant": {
      "gene": "BRAF",
      "proteinChange": "p.V600E",
      "evidenceLevel": "A",
      "populationMaf": 0.0,
      "hasCancerAssociation": true
    }
  }
}
```

**Response:**

```json
{
  "tier": "TierI_StrongClinicalSignificance"
}
```

### Example 2: Level C evidence (TestSpec D051)

**Expected Tool Call:**

```json
{
  "tool": "classify_variant_tier",
  "arguments": {
    "variant": {
      "gene": "ERBB2",
      "proteinChange": "p.L755S",
      "evidenceLevel": "C",
      "populationMaf": 0.0,
      "hasCancerAssociation": true
    }
  }
}
```

**Response:**

```json
{
  "tier": "TierII_PotentialClinicalSignificance"
}
```

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Li, M. M. et al. (2017). Standards and guidelines for the interpretation and reporting of sequence variants in cancer (AMP/ASCO/CAP). *Journal of Molecular Diagnostics* 19(1):4-23.

## See Also

- [annotate_cancer_variants](annotate_cancer_variants.md), [get_cosmic_annotation](get_cosmic_annotation.md)
