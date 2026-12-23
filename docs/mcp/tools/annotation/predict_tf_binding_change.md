# predict_tf_binding_change

Predict transcription-factor binding score changes induced by a single-nucleotide variant.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_tf_binding_change` |
| **Method ID** | `VariantAnnotator.PredictTfBindingChange` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Compare the best position-weight-matrix site (log-odds, bits) of each factor on the reference and alternate allele of
a SNV, over all windows of both strands that cover the variant. This is motifbreakR's `method="log"` (Coetzee et al.
2015): matrix = log2 of ((count + background) / (sites + 1)) / background, identical to Biopython
`counts.normalize(pseudocounts=background).log_odds(background)`. A motif is reported when the two scores differ and
the higher one is at least its `threshold`.

## Core Documentation Reference

- Source: [VariantAnnotator.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantAnnotator.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variant` | object | Yes | Variant to evaluate; `type` must be `SNV` |
| `motifs` | array | Yes | TF motifs: `tfName`, `threshold` (bits) and either `sites` (aligned binding sites) or `counts` (4 rows A, C, G, T); at least one |
| `referenceContext` | string | Yes | Reference sequence context centred near the variant |
| `contextOffset` | integer | No | 0-based offset of the variant within the context (default 20) |
| `background` | array | No | Frequencies of A, C, G, T (default 0.25 each); also the per-base pseudocounts |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `changes` | array | One entry per affected TF |
| `changes[].tfName` | string | Transcription-factor name |
| `changes[].refScore` | number | Best log-odds score (bits) on the reference context |
| `changes[].altScore` | number | Best log-odds score (bits) on the mutated context |
| `changes[].scoreDifference` | number | `refScore - altScore` (positive ⇒ binding weakened) |

## Errors

| Code | Message |
|------|---------|
| 1001 | variant cannot be null |
| 1001 | Reference context cannot be null or empty |
| 1001 | Motifs cannot be null or empty |
| 1002 | Variant must be of type SNV |

## Examples

### Example 1: SNV weakens an AP-1 site

**Expected Tool Call:**
```json
{
  "tool": "predict_tf_binding_change",
  "arguments": {
    "variant": { "chromosome": "chr1", "position": 100, "reference": "T", "alternate": "A", "type": "SNV" },
    "motifs": [ { "tfName": "AP-1", "threshold": 5.0,
                  "sites": ["TGACTCA", "TGAGTCA", "TGACTCA", "TGAGTCA", "TGACTAA"] } ],
    "referenceContext": "CCGGAAGCTTACGGATCCATTGACTCAGGCCTTAAGGCCAT",
    "contextOffset": 20
  }
}
```

**Response:**
```json
{
  "changes": [
    { "tfName": "AP-1", "refScore": 11.65475216823714, "altScore": 7.26243474545838, "scoreDifference": 4.39231742277876 }
  ]
}
```

### Example 2: No change is filtered

With `reference == alternate` both scores are equal and nothing is returned:

```json
{ "changes": [] }
```

## Performance

- **Time Complexity:** O(m · w · L) for m motifs, window count w, motif length L
- **Space Complexity:** O(context length)

## See Also

- [annotate_regulatory_elements](annotate_regulatory_elements.md) — regulatory regions overlapping a variant
- [predict_variant_effect](predict_variant_effect.md) — coding consequence of a variant
