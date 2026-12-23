# predict_pathogenicity

ACMG/AMP 2015 classification with the Tavtigian 2020 point system from annotation, frequency, GERP++ conservation, ClinVar and functional evidence. ConfidenceScore is the posterior probability of pathogenicity.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_pathogenicity` |
| **Method ID** | `VariantAnnotator.PredictPathogenicity` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Points: supporting 1, moderate 2, strong 4, very strong 8. Pathogenic >= 10, Likely pathogenic 6-9, VUS 0-5,
Likely benign -1 to -6, Benign <= -7; BA1 (AF > 5%) is stand-alone. PVS1 only for null variants when loss of function
is a known mechanism; PM2_Supporting only for AF = 0; BS1 only above `maxCredibleAlleleFrequency`; PP3/BP4 need at
least two agreeing computational lines; PP5/BP6 are supporting; BP7 for synonymous variants without a splice term
at a position not known to be conserved.

## Core Documentation Reference

- Source: [VariantAnnotator.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantAnnotator.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `annotation` | object | Yes | Variant annotation (one transcript) |
| `populationFrequency` | number | No | Population allele frequency (0..1) |
| `conservationScore` | number | No | GERP++ rejected-substitution score (conserved > 2) |
| `inClinvar` | boolean | No | Whether variant is present in ClinVar |
| `clinvarSignificance` | string | No | ClinVar clinical significance string |
| `functionalEvidence` | array | No | Functional evidence labels (e.g. 'LOF confirmed') |
| `lossOfFunctionIsKnownMechanism` | boolean | No | Required for PVS1 (default false) |
| `maxCredibleAlleleFrequency` | number | No | Enables BS1 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `prediction` | object | `{ classification, confidenceScore, evidenceCriteria, clinicalSignificance, isActionable }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Annotation cannot be null |

## Examples

### Example 1: Null variant absent from controls

`StopGained`, AF 0, `lossOfFunctionIsKnownMechanism` true: PVS1 + PM2_Supporting = 9 points.

```json
{ "prediction": { "classification": "LikelyPathogenic", "isActionable": true } }
```

### Example 2: Common synonymous variant

`SynonymousVariant` at 10% AF: BA1 stand-alone.

```json
{ "prediction": { "classification": "Benign", "isActionable": false } }
```

## Performance

- **Time Complexity:** O(functional evidence count)
- **Space Complexity:** O(evidence)

## See Also

- [impact_level](impact_level.md) - Consequence → impact mapping
- [annotate_variant_on_transcripts](annotate_variant_on_transcripts.md) - Produce the annotation
