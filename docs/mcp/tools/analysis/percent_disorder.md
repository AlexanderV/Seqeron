# percent_disorder

metapredict percent_disorder.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `percent_disorder` |
| **Method ID** | `DisorderPredictor.PercentDisorder` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metapredict percent_disorder: the percentage of residues that are disordered (0-100, rounded to 3 decimals), either the fraction with a (4-decimal rounded) score at or above the threshold (mode 'threshold', default) or the fraction inside the IDRs of the domain decomposition (mode 'disorder_domains'). Default threshold: the network's own (V1 0.42, V2/V3 0.5). Needs the caller's network file (the weights are not bundled).

Equals the unmodified `metapredict.meta.percent_disorder` on the synthetic seeded networks (`metapredict_synth_percent_oracle.tsv`, 108 cases: 8 sequences x V1-V3 x both modes x default / 0.3 / 0.7). The rounding is Python's round(., 3) (exact decimal value, ties to even).

## Core Documentation Reference

- Source: [DisorderPredictor.Metapredict.Batch.cs#L97](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Metapredict.Batch.cs#L97)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of the 20 standard amino acids (case-insensitive). |
| `version` | string | No | Network generation: V1, V2 or V3 (default). |
| `networkPath` | string or null | No | Server-side path to the network file or directory; default: environment variable SEQERON_METAPREDICT_DATA. |
| `disorderThreshold` | number or null | No | Disorder threshold in [0,1]; default: the network's own. |
| `mode` | string | No | 'threshold' (default) or 'disorder_domains'. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `percent` | number | Percentage of disordered residues (0-100, 3 decimals) |
| `threshold` | number | Threshold used |
| `mode` | string | threshold or disorder_domains |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Unknown metapredict version: use V1, V2 or V3 |
| 1001 | Unknown mode: use 'threshold' or 'disorder_domains' |
| 1001 | The disorder threshold must lie in [0, 1] |
| 1001 | metapredict network is third-party licensed and not bundled: give networkPath or set SEQERON_METAPREDICT_DATA |
| 1001 | Invalid amino acid detected |

## Examples

### Example 1: Four residues (synthetic V1 network), threshold 0.3

**Request:**
```json
{"sequence": "GSAK", "version": "V1", "networkPath": "/opt/metapredict/networks", "disorderThreshold": 0.3}
```

**Response:**
```json
{"percent": 25, "threshold": 0.3, "mode": "threshold"}
```

## Performance

- **Time Complexity:** O(n) (plus the domain decomposition in disorder_domains mode)

## See Also

- [predict_disorder_metapredict](predict_disorder_metapredict.md)
- [predict_disorder_domains](predict_disorder_domains.md)
- [predict_metapredict_all](predict_metapredict_all.md)
