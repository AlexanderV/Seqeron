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
is a known mechanism, at the strength of the ClinGen SVI decision tree (Abou Tayoun 2018: NMD prediction,
critical region, >10 % of the protein, splicing outcome, initiation codon), which needs `transcript` and
`referenceSequence` (transcript ablation excepted); PM2_Supporting only for AF = 0; BS1 only above `maxCredibleAlleleFrequency`; PP3/BP4 need at
least two agreeing computational lines; PS3/BS3 come from `functionalStudyResult` (Damaging / NoDamagingEffect) at `functionalStudyStrength`
(default Strong; Richards 2015, Brnich 2019); PP5/BP6 (supporting) only with `useReputableSourceCriteria`, because
ClinGen SVI recommends not using them (Biesecker & Harrison 2018); BP7 for synonymous variants without a splice term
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
| `clinvarSignificance` | string | No | ClinVar germline classification, exact term or CLNSIG spelling |
| `functionalEvidence` | array | No | Removed: a non-empty list is rejected |
| `lossOfFunctionIsKnownMechanism` | boolean | No | Required for PVS1 (default false) |
| `maxCredibleAlleleFrequency` | number | No | Enables BS1 |
| `functionalStudyResult` | string | No | Damaging (PS3), NoDamagingEffect (BS3) or Inconclusive |
| `functionalStudyStrength` | string | No | Supporting, Moderate, Strong (default), VeryStrong |
| `useReputableSourceCriteria` | boolean | No | Apply PP5/BP6 (default false) |
| `transcript` | object | For PVS1 | Transcript model of the annotation |
| `referenceSequence` | string | For PVS1 | Forward-strand reference covering every exon |
| `sequenceStart` | integer | No | Genomic position of its first base (default 1) |
| `criticalProteinRegions` | array | No | `{ start, end }` protein intervals critical to function |
| `lofVariantsFrequentInExon` | boolean | No | PVS1 evidence |
| `exonAbsentFromRelevantTranscripts` | boolean | No | PVS1 evidence |
| `alternativeStartTranscript` | boolean | No | PVS1 initiation codon |
| `pathogenicProteinPositions` | array | No | PVS1 initiation codon |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `prediction` | object | `{ classification, confidenceScore, evidenceCriteria, clinicalSignificance, isActionable }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Annotation cannot be null |
| 1002 | Free-text functional evidence, unknown study result or strength |

## Examples

### Example 1: Null variant absent from controls

`StopGained` predicted to undergo NMD (transcript and reference supplied), AF 0,
`lossOfFunctionIsKnownMechanism` true: PVS1 + PM2_Supporting = 9 points.

```json
{ "prediction": { "classification": "LikelyPathogenic", "isActionable": true } }
```

### Example 2: Common synonymous variant

`SynonymousVariant` at 10% AF: BA1 stand-alone.

```json
{ "prediction": { "classification": "Benign", "isActionable": false } }
```

## Performance

- **Time Complexity:** O(consequence terms)
- **Space Complexity:** O(evidence)

## See Also

- [impact_level](impact_level.md) - Consequence → impact mapping
- [annotate_variant_on_transcripts](annotate_variant_on_transcripts.md) - Produce the annotation
